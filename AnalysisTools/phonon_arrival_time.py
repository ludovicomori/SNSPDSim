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
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ── Phonon modes, matching SteppingAction's ptype encoding ───────────────────
PHONON_PTYPE = {1: "phononL", 2: "phononTF", 3: "phononTS"}
MODE_COLOR = {"phononL": "#4488FF", "phononTF": "#00CC44", "phononTS": "#FF4444"}

# One substrate crossing: 525 um at the transverse sound speed 5.4 um/ns.
# Marked on the plot because it separates oxide-born (prompt) from
# substrate-born (delayed) arrivals -- see docs/phonon-boundary-physics.md.
SUBSTRATE_CROSSING_NS = 525.0 / 5.4


def load_hits(path, weighted=True):
    """Read the sensitivity CSV. Returns a dict of arrays, or None if empty."""
    import csv

    rows = []
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            rows.append(row)
    if not rows:
        return None

    def col(name, cast=float):
        return np.array([cast(r[name]) for r in rows])

    w = col("Track Weight") if weighted else np.ones(len(rows))
    return {
        "mode": np.array([r["Particle Name"] for r in rows]),
        "edep": col("Energy Deposited [eV]"),
        "t_final": col("Final Time [ns]"),
        "t_start": col("Start Time [ns]"),
        "z_final": col("End Z [mm]"),
        "weight": w,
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
        "has_prov": have_prov,
    }
    if have_prov:
        tid = d["trackID"][is_ph][sel]
        par = d["parentID"][is_ph][sel]
        phonon_tids = set(tid.tolist())
        out["primary"] = ~np.isin(par, list(phonon_tids))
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


def main():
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

    hits = load_hits(hits_path, weighted=not args.unweighted)
    if hits is None:
        print(f"{hits_path}: no hits recorded.\n"
              "  Most likely filmAbsorption = 0 (the sensor absorbs nothing) or\n"
              "  RISQ_SIO2_LATTICE was unset, leaving the oxide phonon-opaque.\n"
              "  See docs/phonon-boundary-physics.md §4.", file=sys.stderr)
        return 1

    n_hits = len(hits["mode"])
    w = hits["weight"]
    t = hits["t_final"]

    ke_absorbed_w = (hits["edep"] * w).sum()

    print(f"\n=== Indirect channel: {hits_path} ===")
    print(f"hits at wire               : {n_hits}")
    print(f"phonon KE absorbed (raw)   : {hits['edep'].sum():.4f} eV")
    print(f"phonon KE absorbed (weighted): {ke_absorbed_w:.6g} eV")

    zs = np.unique(np.round(hits["z_final"], 6))
    print(f"absorption Z [mm]          : {', '.join(f'{z:.6f}' for z in zs)}"
          + ("   (single plane = the wire face)" if len(zs) == 1 else ""))

    if root_path:
        created = load_created(root_path)
        if created is not None:
            n_created = len(created["ke"])
            n_si = int((created["vol"] == 1).sum())
            n_ox = int((created["vol"] == 2).sum())
            print(f"\nphonon tracks in file      : {n_created}"
                  f"  ({n_si} Si, {n_ox} SiO2)")

            if not created["has_prov"]:
                print("  NOTE: this file predates the parentID/weight branches, so the\n"
                      "  energy efficiency cannot be computed. Re-run to get them.")
            else:
                prim = created["primary"]
                kw = created["ke"] * created["weight"]
                denom = kw[prim].sum()
                print(f"  primary phonons          : {int(prim.sum())}"
                      f"   (energy into the phonon system: {denom:.6g} eV)")
                print(f"  downconversion daughters : {int((~prim).sum())}")
                for v, name in ((1, "Si"), (2, "SiO2")):
                    m = prim & (created["vol"] == v)
                    if m.sum():
                        print(f"    primaries born in {name:<5s}: {int(m.sum()):5d}"
                              f"  ({kw[m].sum():.6g} eV)")
                if denom > 0:
                    print(f"\nENERGY COLLECTION EFFICIENCY : "
                          f"{100.0 * ke_absorbed_w / denom:.3f} %")
                    print("  = weighted KE absorbed at the wire / weighted KE of\n"
                          "    primary phonons. Counting 'efficiency' is not reported:\n"
                          "    daughters outnumber primaries, so hits/primaries exceeds\n"
                          "    100% and means nothing.")

    print("\narrival time at the wire (weighted):")
    for q in (25, 50, 75, 90, 99):
        print(f"  p{q:<3d} {wpercentile(t, w, q):10.2f} ns")
    prompt = w[t < 1.0].sum() / w.sum() * 100
    delayed = w[t > 10.0].sum() / w.sum() * 100
    print(f"  prompt  (<1 ns)  : {prompt:.1f} %")
    print(f"  delayed (>10 ns) : {delayed:.1f} %")
    print("\nmode split:")
    for m in ("phononTS", "phononTF", "phononL"):
        k = hits["mode"] == m
        if k.any():
            print(f"  {m:<9s} {k.sum():5d} hits")

    # ── Plot ────────────────────────────────────────────────────────────────
    tsafe = np.maximum(t, args.tmin)
    bins = np.logspace(np.log10(args.tmin), np.log10(max(tsafe.max(), 10.0) * 1.5), 60)

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9, 7.5), sharex=True,
                                   gridspec_kw={"height_ratios": [2, 1]})

    for m in ("phononL", "phononTF", "phononTS"):
        k = hits["mode"] == m
        if not k.any():
            continue
        ax1.hist(tsafe[k], bins=bins, weights=w[k], histtype="step", lw=1.8,
                 color=MODE_COLOR[m], label=f"{m}  ({k.sum()} hits)")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_ylabel("weighted phonons / bin")
    ax1.set_title("Phonon arrival at the WSi microwire")
    ax1.legend(frameon=False, fontsize=9)
    ax1.grid(alpha=0.25, which="both")

    order = np.argsort(t)
    cum = np.cumsum(w[order]) / w.sum() * 100
    ax2.plot(np.maximum(t[order], args.tmin), cum, color="#222222", lw=1.8)
    ax2.set_xscale("log")
    ax2.set_xlabel("arrival time [ns]")
    ax2.set_ylabel("collected [%]")
    ax2.set_ylim(0, 100)
    ax2.grid(alpha=0.25, which="both")

    for ax in (ax1, ax2):
        ax.axvline(SUBSTRATE_CROSSING_NS, color="#888888", ls="--", lw=1.2)
    ax2.annotate(f"one substrate crossing\n({SUBSTRATE_CROSSING_NS:.0f} ns)",
                 xy=(SUBSTRATE_CROSSING_NS, 50), xytext=(6, 0),
                 textcoords="offset points", fontsize=8, color="#666666",
                 va="center")

    fig.tight_layout()
    out = f"{args.output}_arrival.png"
    fig.savefig(out, dpi=140)
    print(f"\nwrote {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
