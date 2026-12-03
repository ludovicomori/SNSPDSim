#!/usr/bin/env python3
"""
phonon_arrival_time.py
──────────────────────
Indirect-channel summary: how many phonons reach the microwire, carrying how
much energy, and *when*.

Reads the two files a collection run produces side by side:

  RISQTutorial_hits.txt   one row per phonon absorbed at the wire electrode,
                          written by RISQTutorialSensitivity (15-column CSV)
  phonon_steps.root       every step, written by RISQTutorialSteppingAction;
                          used only for the DENOMINATOR (phonons created)

Outputs `<prefix>_arrival.png` (per-mode arrival histogram + cumulative
collection curve) and prints the efficiency table to stdout.

Both efficiencies are reported because they answer different questions:
  raw    = hits / phonons created            -- a counting efficiency
  energy = KE absorbed / KE created          -- the physically meaningful one

Usage:
    python phonon_arrival_time.py --run outputs/<run_dir>
    python phonon_arrival_time.py --hits RISQTutorial_hits.txt \\
                                  --input phonon_steps.root --output arrival

Notes:
  * Hits are weighted. G4CMP downsampling gives each surviving phonon a weight
    1/f (f = /g4cmp/producePhonons), so counts must be weight-summed to mean
    anything. `--unweighted` disables that if you want raw track counts.
  * A run with `filmAbsorption 0` produces a header-only hits file; the script
    says so and exits rather than drawing an empty plot.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import matplotlib
import matplotlib.pyplot as plt

import mplhep as hep
plt.style.use(hep.style.CMS)

# ── Phonon modes, matching SteppingAction's ptype encoding ───────────────────
PHONON_PTYPE = {1: "phononL", 2: "phononTF", 3: "phononTS"}
MODE_COLOR = {"phononL": "#4488FF", "phononTF": "#00CC44", "phononTS": "#FF4444"}

# One substrate crossing: 525 um at the transverse sound speed 5.4 um/ns.
# Marked on the plot because it separates oxide-born (prompt) from
# substrate-born (delayed) arrivals -- see docs/phonon-boundary-physics.md.
SUBSTRATE_CROSSING_NS = 525.0 / 5.4


def load_hits(path, weighted=True):
    """Read the sensitivity CSV. Returns a dict of arrays, or None if empty.

    Uses pandas, not csv.DictReader. The old row-at-a-time DictReader built a
    list of dicts and then a Python list-comprehension per column, which took
    over two minutes on the 222 MB hits file run A_slab10mm produced -- and that
    file only grows as collection improves. pandas parses the same file in a
    couple of seconds. Only the columns actually used are read.
    """
    import pandas as pd

    cols = ["Event ID", "Particle Name", "Start Energy [eV]", "Start Time [ns]",
            "Energy Deposited [eV]", "Track Weight", "End Z [mm]",
            "Final Time [ns]"]
    df = pd.read_csv(path, usecols=cols)
    if df.empty:
        return None

    n = len(df)
    return {
        "mode": df["Particle Name"].to_numpy(),
        "edep": df["Energy Deposited [eV]"].to_numpy(dtype=float),
        "e_start": df["Start Energy [eV]"].to_numpy(dtype=float),
        "t_final": df["Final Time [ns]"].to_numpy(dtype=float),
        "t_start": df["Start Time [ns]"].to_numpy(dtype=float),
        "z_final": df["End Z [mm]"].to_numpy(dtype=float),
        "weight": (df["Track Weight"].to_numpy(dtype=float) if weighted
                   else np.ones(n)),
        "event": df["Event ID"].to_numpy(dtype=int),
    }


def load_created(path):
    """Per-track phonon creation tally from the step tree (the denominator).

    A track's creation is its earliest step; preKE_eV there is the birth
    kinetic energy and volID says which layer it was born in.

    The denominator that matters is the energy handed to the phonon system,
    which means PRIMARY phonons only -- those whose parent is not itself a
    phonon. Summing birth energy over every track instead would double-count,
    because a downconversion daughter's energy came out of its parent's.
    Needs the `parentID` and `weight` branches; older files lack them.
    """
    import uproot

    t = uproot.open(path)["Steps"]
    want = ["ptype", "trackID", "event", "preT_ns", "preKE_eV", "volID"]
    have_prov = {"parentID", "weight"} <= set(t.keys())
    if have_prov:
        want += ["parentID", "weight"]
    d = t.arrays(want, library="np")

    is_ph = np.isin(d["ptype"], list(PHONON_PTYPE))
    if not is_ph.any():
        return None

    # (event, trackID) identifies a track; take its earliest step.
    key = d["event"][is_ph].astype(np.int64) * (1 << 32) + d["trackID"][is_ph]
    order = np.lexsort((d["preT_ns"][is_ph], key))
    key_s = key[order]
    first = np.ones(len(key_s), dtype=bool)
    first[1:] = key_s[1:] != key_s[:-1]
    sel = order[first]

    out = {
        "ke": d["preKE_eV"][is_ph][sel],
        "vol": d["volID"][is_ph][sel],
        "event": d["event"][is_ph][sel],
        "has_prov": have_prov,
    }
    if have_prov:
        tid = d["trackID"][is_ph][sel]
        par = d["parentID"][is_ph][sel]
        ev  = d["event"][is_ph][sel]
        # A track is PRIMARY if its parent is not itself a phonon -- and the
        # parent must be looked up IN THE SAME EVENT. Geant4 restarts trackID
        # at 1 every event, so matching parentID against a global pool of
        # phonon trackIDs (as this did until 2026-09-08) misclassifies real
        # primaries as daughters as soon as /run/beamOn > 1: measured 20,772
        # of 27,149 primaries lost on a 5-event run, shrinking the efficiency
        # denominator by 30% and pushing derived fractions above 100%.
        key_ph  = ev.astype(np.int64) * (1 << 32) + tid
        key_par = ev.astype(np.int64) * (1 << 32) + par
        out["primary"] = ~np.isin(key_par, key_ph)
        out["weight"] = d["weight"][is_ph][sel]
    return out


def wpercentile(values, weights, q):
    """Weighted percentile (q in 0..100)."""
    order = np.argsort(values)
    v, w = values[order], weights[order]
    cw = np.cumsum(w)
    if cw[-1] <= 0:
        return np.nan
    return np.interp(q / 100.0 * cw[-1], cw, v)


def load_losses(path):
    """Energy the time cut threw away, and the bounce headroom actually used.

    procID 9 marks a track killed by the stepping-action time cut; its edep_eV
    carries the remaining kinetic energy (see RISQTutorialSteppingAction).
    Older files predate procID 9 and report zero.

    Bounces are counted as phonon steps whose pre- and post-step volume differ,
    NOT by process name: reflections are attributed to Transportation, so
    procID 3 is empty in practice (see the schema note in RISQTutorialRunAction).
    """
    import uproot

    t = uproot.open(path)["Steps"]
    keys = set(t.keys())
    want = ["ptype", "procID", "edep_eV", "trackID", "event", "preZ_mm", "postZ_mm"]
    want = [k for k in want if k in keys]
    if "weight" in keys:
        want.append("weight")
    if "nBounces" in keys:
        want.append("nBounces")
    d = t.arrays(want, library="np")

    is_ph = np.isin(d["ptype"], list(PHONON_PTYPE))
    w = d["weight"] if "weight" in d else np.ones_like(d["edep_eV"])

    cut = is_ph & (d["procID"] == 9)
    out = {
        "timecut_tracks": int(cut.sum()),
        "timecut_energy_eV": float((d["edep_eV"][cut] * w[cut]).sum()),
    }

    # Max boundary crossings on any single phonon track = bounce headroom used.
    #
    # Prefer the nBounces column, written by the stepping action on fGeomBoundary.
    # It is the only option in reduced-ntuple mode (the intermediate rows are not
    # written), and it is more correct even in full mode: the pre/post-Z fallback
    # below counts Transportation steps that changed Z, which lumps transmissions
    # in with reflections and misses crossings that do not change Z.
    if not is_ph.any():
        out["max_boundary_steps"] = 0
    elif "nBounces" in d:
        out["max_boundary_steps"] = int(d["nBounces"][is_ph].max())
    else:
        cross = is_ph & (d["preZ_mm"] != d["postZ_mm"]) & (d["procID"] == 4)
        key = (d["event"][cross].astype(np.int64) << 32) + d["trackID"][cross]
        out["max_boundary_steps"] = int(np.bincount(
            np.unique(key, return_inverse=True)[1]).max()) if key.size else 0
    return out


def summarize(run=None, hits=None, root=None, weighted=True):
    """Compute every number the prose report prints, and return them as a dict.

    This is the single implementation of the physics. main() formats it for a
    human; scan notebooks import it and tabulate it across runs. Keep new
    quantities here rather than inline in main(), so the two never diverge.

    Returns None if the run collected nothing (header-only hits file).
    """
    if run is not None:
        run = Path(run)
        hits = hits or run / "RISQTutorial_hits.txt"
        root = root or run / "phonon_steps.root"
        if not Path(root).exists():
            root = None

    h = load_hits(hits, weighted=weighted)
    if h is None:
        return None

    w, tt = h["weight"], h["t_final"]
    ke_abs = float((h["edep"] * w).sum())

    s = {
        "run": str(run) if run is not None else str(hits),
        "hits": len(h["mode"]),
        "ke_absorbed_eV": ke_abs,
        "ke_absorbed_raw_eV": float(h["edep"].sum()),
        "z_planes": np.unique(np.round(h["z_final"], 6)).tolist(),
        "efficiency_pct": None,
        "primary_energy_eV": None,
        "n_primary": None,
        "n_daughter": None,
        "n_tracks": None,
        "prompt_pct": float(w[tt < 1.0].sum() / w.sum() * 100),
        "delayed_pct": float(w[tt > 10.0].sum() / w.sum() * 100),
        "mode_hits": {m: int((h["mode"] == m).sum())
                      for m in ("phononTS", "phononTF", "phononL")},
        "per_event_efficiency_pct": {},
        "efficiency_err_pct": None,   # None => single event, no spread to quote
        "n_events": None,
    }
    for q in (25, 50, 75, 90, 99):
        s[f"t_p{q}_ns"] = float(wpercentile(tt, w, q))
        # Energy-weighted: same percentile, weighting each hit by the energy it
        # actually deposited rather than counting it once. The two differ when
        # early and late arrivals carry different energy per phonon.
        s[f"t_p{q}_energy_ns"] = float(wpercentile(tt, w * h["edep"], q))

    # Effective sample size: with weights, this is the N that sets the error
    # bar, not len(hits). A point where it collapses is not measuring anything.
    s["n_eff"] = float(w.sum() ** 2 / (w ** 2).sum()) if w.sum() > 0 else 0.0

    if root:
        c = load_created(root)
        if c is not None:
            s["n_tracks"] = len(c["ke"])
            if c["has_prov"]:
                prim = c["primary"]
                kw = c["ke"] * c["weight"]
                denom = float(kw[prim].sum())
                s["n_primary"] = int(prim.sum())
                s["n_daughter"] = int((~prim).sum())
                s["primary_energy_eV"] = denom
                if denom > 0:
                    s["efficiency_pct"] = 100.0 * ke_abs / denom
            # Per-event efficiency. This is what an error bar is made of: with
            # /run/beamOn N, the spread across events is the uncertainty on the
            # point, at one process startup instead of N seeded runs.
            if c["has_prov"] and s["efficiency_pct"] is not None:
                num = {}
                for ev, e, ww in zip(h["event"], h["edep"], w):
                    num[int(ev)] = num.get(int(ev), 0.0) + e * ww
                den = {}
                for ev, kk in zip(c["event"][prim], kw[prim]):
                    den[int(ev)] = den.get(int(ev), 0.0) + kk
                per = {ev: 100.0 * num.get(ev, 0.0) / d_
                       for ev, d_ in den.items() if d_ > 0}
                s["per_event_efficiency_pct"] = per
                if len(per) > 1:
                    v = np.fromiter(per.values(), float)
                    s["efficiency_err_pct"] = float(v.std(ddof=1) / np.sqrt(v.size))
                s["n_events"] = len(den)

        try:
            s.update(load_losses(root))
        except Exception as e:            # older file, missing branch
            s["timecut_energy_eV"] = None
            s["max_boundary_steps"] = None
            print(f"  (loss accounting unavailable: {e})", file=sys.stderr)
    return s


def main():
    matplotlib.use("Agg", force=True)   # batch: no display
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", help="run directory containing both input files")
    ap.add_argument("--hits", help="RISQTutorial_hits.txt")
    ap.add_argument("--input", help="phonon_steps.root (denominator; optional)")
    ap.add_argument("--output", default="arrival", help="output prefix")
    ap.add_argument("--unweighted", action="store_true",
                    help="ignore G4CMP track weights")
    ap.add_argument("--tmin", type=float, default=1e-3, help="log-axis floor, ns")
    args = ap.parse_args()

    if args.run:
        run = Path(args.run)
        hits_path = args.hits or run / "RISQTutorial_hits.txt"
        root_path = args.input or run / "phonon_steps.root"
        if not Path(root_path).exists():
            root_path = None
    else:
        if not args.hits:
            ap.error("give either --run or --hits")
        hits_path, root_path = args.hits, args.input

    s = summarize(hits=hits_path, root=root_path, weighted=not args.unweighted)
    if s is None:
        print(f"{hits_path}: no hits recorded.\n"
              "  Most likely filmAbsorption = 0 (the sensor absorbs nothing) or\n"
              "  RISQ_SIO2_LATTICE was unset, leaving the oxide phonon-opaque.\n"
              "  See docs/phonon-boundary-physics.md §4.", file=sys.stderr)
        return 1

    # Re-read for the plot below; summarize() intentionally returns numbers only.
    hits = load_hits(hits_path, weighted=not args.unweighted)
    w, t = hits["weight"], hits["t_final"]

    print(f"\n=== Indirect channel: {hits_path} ===")
    print(f"hits at wire               : {s['hits']}")
    print(f"phonon KE absorbed (raw)   : {s['ke_absorbed_raw_eV']:.4f} eV")
    print(f"phonon KE absorbed (weighted): {s['ke_absorbed_eV']:.6g} eV")
    print(f"effective sample size      : {s['n_eff']:.1f}"
          "   (weights, not hit count, set the error bar)")

    zs = s["z_planes"]
    print(f"absorption Z [mm]          : {', '.join(f'{z:.6f}' for z in zs)}"
          + ("   (single plane = the wire face)" if len(zs) == 1 else ""))

    if s["n_tracks"] is not None:
        print(f"\nphonon tracks in file      : {s['n_tracks']}")
        if s["n_primary"] is None:
            print("  NOTE: this file predates the parentID/weight branches, so the\n"
                  "  energy efficiency cannot be computed. Re-run to get them.")
        else:
            print(f"  primary phonons          : {s['n_primary']}"
                  f"   (energy into the phonon system: {s['primary_energy_eV']:.6g} eV)")
            print(f"  downconversion daughters : {s['n_daughter']}")
            if s["efficiency_pct"] is not None:
                err = (f" +- {s['efficiency_err_pct']:.3f}"
                       if s["efficiency_err_pct"] is not None else "")
                print(f"\nENERGY COLLECTION EFFICIENCY : "
                      f"{s['efficiency_pct']:.3f}{err} %"
                      + (f"   ({s['n_events']} events)" if s["n_events"] else ""))
                print("  = weighted KE absorbed at the wire / weighted KE of\n"
                      "    primary phonons. Counting 'efficiency' is not reported:\n"
                      "    daughters outnumber primaries, so hits/primaries exceeds\n"
                      "    100% and means nothing.")

    if s.get("timecut_energy_eV") is not None:
        print(f"\nlost to the time cut       : {s['timecut_energy_eV']:.6g} eV"
              f"  ({s['timecut_tracks']} tracks, procID 9)")
        if s["primary_energy_eV"]:
            print(f"  = {100.0*s['timecut_energy_eV']/s['primary_energy_eV']:.2f} %"
                  " of the energy into the phonon system")
        print(f"max boundary steps on one track: {s['max_boundary_steps']}"
              "   (counts EVERY boundary step, transmissions included; G4CMP's\n"
              "   $G4CMP_PHON_BOUNCES cap counts reflections only, so exceeding it here\n"
              "   does not mean the cap bit — G4CMPBoundaryUtils.cc:829)")

    print("\narrival time at the wire (weighted):")
    print(f"  {'':4s} {'by count':>12s} {'by energy':>12s}")
    for q in (25, 50, 75, 90, 99):
        print(f"  p{q:<3d} {s[f't_p{q}_ns']:12.2f} {s[f't_p{q}_energy_ns']:12.2f}  ns")
    print(f"  prompt  (<1 ns)  : {s['prompt_pct']:.1f} %")
    print(f"  delayed (>10 ns) : {s['delayed_pct']:.1f} %")
    print("\nmode split:")
    for m in ("phononTS", "phononTF", "phononL"):
        if s["mode_hits"][m]:
            print(f"  {m:<9s} {s['mode_hits'][m]:5d} hits")

    # ── Plot ────────────────────────────────────────────────────────────────
    tsafe = np.maximum(t, args.tmin)
    bins = np.logspace(np.log10(args.tmin), np.log10(max(tsafe.max(), 10.0) * 1.5), 60)

    # constrained_layout, not tight_layout: the mplhep CMS style uses large
    # fonts and tight_layout clips the y-axis labels on a 3-panel stack.
    fig, (ax1, ax2, ax3) = plt.subplots(3, 1, figsize=(11, 13), sharex=True,
                                        gridspec_kw={"height_ratios": [2, 1, 1.6]},
                                        constrained_layout=True)

    # Top panel: RATE, not counts per bin. The bins are log-spaced, so a raw
    # histogram's height scales with bin width and the apparent slope is partly
    # an artifact of the binning. Dividing by the bin width gives phonons/ns and
    # eV/ns -- bin-width independent, physically meaningful, and directly
    # comparable to the beam rate when asking about pile-up.
    bw = np.diff(bins)
    nev = max(s["n_events"], 1)

    for m in ("phononL", "phononTF", "phononTS"):
        k = hits["mode"] == m
        if not k.any():
            continue
        cnt, _ = np.histogram(tsafe[k], bins=bins, weights=w[k])
        ax1.stairs(cnt / bw / nev, bins, color=MODE_COLOR[m], lw=1.8,
                   label=f"{m}  ({k.sum()} hits)")

    # Energy flux on a twin axis: same shape question, but weighted by the energy
    # each phonon carries, so the two curves separating means the late arrivals
    # carry a different energy per phonon than the early ones.
    eflux, _ = np.histogram(tsafe, bins=bins, weights=w * hits["edep"])
    ax1b = ax1.twinx()
    ax1b.stairs(eflux / bw / nev, bins, color="#E07B00", lw=2.0, ls="--",
                label="energy flux")
    ax1b.set_yscale("log")
    ax1b.set_ylabel("eV / ns / proton", color="#E07B00")
    ax1b.tick_params(axis="y", colors="#E07B00")
    ax1b.legend(frameon=False, fontsize=9, loc="lower right")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_ylabel("phonons / ns / proton")
    ax1.set_title("Phonon arrival at the WSi microwire")
    ax1.legend(frameon=False, fontsize=9, loc="upper left")
    ax1.grid(alpha=0.25, which="both")

    # Cumulative arrival, two ways. Each curve is normalised to ITS OWN total,
    # so both end at 100% and the gap between them is the message: where the
    # energy curve lags the count curve, the later arrivals are carrying more
    # energy per phonon than the early ones (and vice versa).
    order = np.argsort(t)
    torder = np.maximum(t[order], args.tmin)
    we = w[order] * hits["edep"][order]

    cum_n = np.cumsum(w[order]) / w.sum() * 100
    cum_e = np.cumsum(we) / we.sum() * 100 if we.sum() > 0 else np.zeros_like(cum_n)

    ax2.plot(torder, cum_n, color="#222222", lw=1.8, label="by phonon count")
    ax2.plot(torder, cum_e, color="#E07B00", lw=1.8, ls="--", label="by energy")
    ax2.set_xscale("log")
    ax2.set_ylabel("collected [%]")
    ax2.set_ylim(0, 100)
    ax2.grid(alpha=0.25, which="both")
    ax2.legend(frameon=False, fontsize=9, loc="upper left")

    # Cumulative energy in ABSOLUTE units, log-log. Panel 2 normalises each
    # curve to its own total and so only shows shape; this one keeps the eV, so
    # two runs can be laid on top of each other and compared directly -- the
    # vertical offset is a real difference in collected energy, and the plateau
    # height is the total. Cumulative rather than per-bin on purpose: with
    # log-spaced bins a histogram's height depends on the bin width, so its
    # apparent slope is partly a binning artifact. This is binning-free.
    cum_e_abs = np.cumsum(we)
    ax3.plot(torder, cum_e_abs, color="#222222", lw=2.0, label="all modes")
    for m in ("phononL", "phononTF", "phononTS"):
        k = hits["mode"][order] == m
        if not k.any():
            continue
        ax3.plot(torder[k], np.cumsum(we[k]), color=MODE_COLOR[m], lw=1.4,
                 alpha=0.9, label=m)

    ax3.set_xscale("log")
    ax3.set_yscale("log")
    ax3.set_xlabel("arrival time [ns]")
    ax3.set_ylabel("cumulative E [eV]")
    ax3.grid(alpha=0.25, which="both")
    ax3.legend(frameon=False, fontsize=9, loc="upper left")
    ax3.annotate(f"total {cum_e_abs[-1]:.4g} eV over {s['n_events']} event(s)",
                 xy=(0.99, 0.04), xycoords="axes fraction", ha="right",
                 va="bottom", fontsize=8, color="#666666")

    for ax in (ax1, ax2, ax3):
        ax.axvline(SUBSTRATE_CROSSING_NS, color="#888888", ls="--", lw=1.2)
    ax2.annotate(f"one substrate crossing\n({SUBSTRATE_CROSSING_NS:.0f} ns)",
                 xy=(SUBSTRATE_CROSSING_NS, 50), xytext=(6, 0),
                 textcoords="offset points", fontsize=8, color="#666666",
                 va="center")

    out = f"{args.output}_arrival.png"
    fig.savefig(out, dpi=140)
    print(f"\nwrote {out}")

    # ── Energy spectrum at the wire ──────────────────────────────────────────
    # Why this plot exists: lowering gapEnergy 3.7x (1.6 -> 0.426 meV) moved the
    # collection efficiency by less than a point, which was not expected. The
    # reason is visible here and nowhere else -- the deposit distribution piles
    # up AT 2*Delta, because a phonon breaking a Cooper pair deposits that much
    # as its minimum. So lowering the gap admits more phonons but each one
    # deposits proportionally less, and the two effects very nearly cancel.
    #
    # 2*Delta is read off the data rather than hard-coded: the smallest possible
    # deposit IS 2*Delta, so min(edep) measures the gap the run actually used.
    gap2 = float(hits["edep"].min())
    OLD_NB_GATE = 3.2e-3      # eV -- the inherited Niobium 2*Delta, for reference

    figE, axE = plt.subplots(figsize=(11, 6), constrained_layout=True)
    ebins = np.logspace(np.log10(gap2 * 0.8),
                        np.log10(max(hits["e_start"].max(), gap2 * 10)), 70)

    axE.hist(hits["e_start"], bins=ebins, weights=w, histtype="step", lw=2.0,
             color="#4488FF", label="phonon energy at birth")
    axE.hist(hits["edep"], bins=ebins, weights=w, histtype="step", lw=2.2,
             color="#222222", label="energy deposited in the film")

    axE.axvline(gap2, color="#CC0000", ls="-", lw=1.6)
    axE.annotate(f"2$\\Delta$ = {gap2*1e3:.3f} meV\n(this run)", xy=(gap2, 0.97),
                 xycoords=("data", "axes fraction"), xytext=(7, 0),
                 textcoords="offset points", va="top", fontsize=9,
                 color="#CC0000")
    axE.axvline(OLD_NB_GATE, color="#888888", ls="--", lw=1.4)
    axE.annotate("old Nb gate\n3.2 meV", xy=(OLD_NB_GATE, 0.97),
                 xycoords=("data", "axes fraction"), xytext=(7, 0),
                 textcoords="offset points", va="top", fontsize=9,
                 color="#666666")

    axE.set_xscale("log")
    axE.set_yscale("log")
    axE.set_xlabel("energy [eV]")
    axE.set_ylabel("weighted phonons / bin")
    axE.set_title("Phonon energy at the WSi film")
    axE.legend(frameon=False, fontsize=10, loc="upper right")
    axE.grid(alpha=0.25, which="both")

    outE = f"{args.output}_energy_spectrum.png"
    figE.savefig(outE, dpi=140)
    print(f"wrote {outE}")

    # The number that explains the gap result, printed so it lands in
    # efficiency.txt as well as on the plot.
    frac_at_gap = float((hits["edep"] <= gap2 * 1.001).sum()) / len(hits["edep"])
    print(f"\n2*Delta (from min deposit) : {gap2*1e3:.4f} meV")
    print(f"  deposits exactly at 2*Delta: {100*frac_at_gap:.1f} % of hits")
    print(f"  mean deposit               : {hits['edep'].mean()*1e3:.4f} meV")
    return 0


if __name__ == "__main__":
    sys.exit(main())
