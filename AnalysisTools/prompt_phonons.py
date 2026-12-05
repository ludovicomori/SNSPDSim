#!/usr/bin/env python3
"""Where do the PROMPT phonons collected at the wire come from?

For a short time cut (50 ns is the reference), every phonon collected at the
wire is followed back through its ancestry and described by:

    class       how the phonon itself was made --
                  partition      straight off the ionising track
                  Luke           a drifting carrier shed it (Luke emission)
                  recombination  a carrier stopped and gave back 0.5*Eg
                  downconversion its parent phonon decayed anharmonically
                  film re-emission  the wire absorbed its parent and gave part
                                    of the energy back (KaplanQP)
    lineage     the same thing at one level of detail less -- partition /
                from carrier (Luke + recombination) / from phonon
                (downconversion + film re-emission). This is what the scatter
                colours by; see "COLOUR" below.
    generation  how many PHONON ancestors it has (0 = born off a non-phonon)
    via_carrier whether the chain passes through an e/h carrier at all, and
                which ("e-drift", "h-drift", "both", "no")
    origin      the charged particle at the root of the chain (proton, e-, ...),
                looking THROUGH any carriers in between
    birth z, t  where and when the phonon itself was created
    hit t       when it reached the wire, and the weighted energy it deposited

Nothing here needs output beyond what the simulation already writes:

    RISQTutorial_hits.txt   one row per collected phonon, WITH its creation
                            position, creation time and creation energy
    phonon_steps.root       reduced ntuple: birth + death row per track, which
                            carries parentID and the process each track died by

The join is on (event, track). A phonon's parent is a phonon that died by
procID 2 (downconversion) or procID 4 (a boundary step, i.e. the electrode);
anything else at the root of the chain is the charged shower.

SEPARATING Luke FROM recombination
----------------------------------
Both are born off a carrier, and the reduced ntuple cannot tell them apart by
process: RISQTutorialSteppingAction's procID map (:159-170) enumerates the
PHONON processes only, so G4CMPLukeScattering and G4CMPDriftRecombinationProcess
both fall through to procID 0. The discriminator used here is timing, and it is
exact rather than approximate:

  G4CMPDriftRecombinationProcess::PostStepDoIt partitions 0.5*Eg + KE into
  phonons and then proposes fStopAndKill on the SAME step
  (G4CMPDriftRecombinationProcess.cc:71-85, g4cmp-V10-03-00). So a
  recombination phonon's creation time is bit-for-bit the parent carrier's
  death time. Luke phonons are shed while the carrier drifts on, strictly
  earlier.

Measured on run 20260923-183055_..._s005: of 49,875 phonons with a carrier
parent, 49,163 have birth_t == parent death_t EXACTLY (not merely within a
tolerance) and 712 are strictly earlier, with no third population. The two
groups are independently distinguishable: the equal-time group peaks at
58.5 meV with a hard ceiling at 62 meV (the Si Debye energy), which is the
recombination signature, and every one of its parents died at a boundary; the
earlier group is a soft continuum (median 13.9 meV) whose parents died mostly
to the time cut. Both times come from the SAME ROOT file, so the comparison is
not exposed to the hits-file text rounding.

CAVEATS
-------
* The creation z of a collected phonon is where its PARENT decayed, not where
  the proton deposited the energy. Only a partition phonon's birth position is
  the deposit position, and those are essentially never collected: they start
  at the Debye energy (~62 meV in Si) and downconvert within picoseconds.
  The ntuple carries no birth position, so the deposit position of a
  non-partition phonon's ancestor is NOT recoverable from the current output.
* `origin` looks THROUGH carriers. With charges on, the first non-phonon
  ancestor is almost always a carrier, so the pre-2026-09-23 version of this
  script collapsed origin to "e-drift"/"h-drift" for ~99.9% of hits and lost
  the shower particle entirely. The carrier is still reported, as via_carrier.
* The time cut kills tracks at the END of a step, so a phonon in flight when
  the cut fires is still collected if it lands on the wire. Hits later than
  the cut are kept here and reported; at 50 ns that is ~0.1% of hits.
* Energy is weighted (deposit x track weight), as everywhere else.

Usage:
    prompt_phonons.py <tag-or-dir> [--out-prefix prompt] [--max-time 50]
"""
import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import uproot

sys.path.insert(0, str(Path(__file__).resolve().parent))
from threshold_time import resolve, SURFACE, INK, INK_SECONDARY, GRID, AXIS

# COLOUR. Two tiers, because the two chart forms have different series budgets.
#
# The old three-hue set (#a0561f / #2a78d6 / #52514e) does not survive the
# check: the neutral sits at OKLCH chroma 0.005, and the brown/neutral pair is
# at normal-vision OKLab dE 14.9, under the 15 floor. It was already failing
# before the two carrier classes were added, so both tiers below are re-stepped
# onto the validated categorical order (slots 1-5) rather than extended.
#
# CLASS_COLORS (5) is used by the HISTOGRAMS, which are read as adjacent series:
#   worst adjacent CVD dE 9.1, worst adjacent normal-vision dE 19.6.
# In the SCATTER every pair is adjacent to every other, and no five-hue set
# clears the floors on the all-pairs list, so the scatter uses CLASS_COLORS
# together with one marker per class (CLASS_MARKERS): shape, not hue, is what
# keeps the classes apart there. LINEAGE_COLORS (3: worst all-pairs CVD dE 9.2,
# normal-vision dE 24.0) is no longer used by any plot. Several hues sit
# under 3:1 against white, so identity is never left to colour alone: the
# legends carry the share of hits and the CLI prints the same split as a table.
CLASS_COLORS = {
    "partition": "#2a78d6",
    "Luke": "#eb6834",
    "recombination": "#1baf7a",
    "downconversion": "#eda100",
    "film re-emission": "#e87ba4",
}
CLASS_ORDER = list(CLASS_COLORS)
# Marker per class for the scatter, so identity never rests on colour alone.
CLASS_MARKERS = {
    "partition": "s",
    "Luke": "^",
    "recombination": "D",
    "downconversion": "o",
    "film re-emission": "v",
}

LINEAGE_COLORS = {
    "partition": "#2a78d6",
    "from carrier": "#eb6834",
    "from phonon": "#1baf7a",
}
LINEAGE_ORDER = list(LINEAGE_COLORS)
# Which lineage bucket each class folds into.
CLASS_LINEAGE = {
    "partition": "partition",
    "Luke": "from carrier",
    "recombination": "from carrier",
    "downconversion": "from phonon",
    "film re-emission": "from phonon",
}

# postT_ns is needed for the carrier death time that separates Luke from
# recombination; see "SEPARATING Luke FROM recombination" above.
NTUPLE_COLUMNS = ["event", "trackID", "ptype", "preKE_eV", "preT_ns", "postT_ns",
                  "procID", "volID", "parentID", "weight"]
PHONON_TYPES = {1: "phononL", 2: "phononTF", 3: "phononTS"}
# G4CMPDriftElectron / G4CMPDriftHole, per RISQTutorialSteppingAction.cc:89-90.
CARRIER_TYPES = {4: "e-drift", 5: "h-drift"}
# Must match RISQTutorialSteppingAction's ptype map. 99 is its catch-all, which
# in practice means the hadrons and ions of a nuclear interaction's shower.
PARTICLE_NAMES = {1: "phononL", 2: "phononTF", 3: "phononTS", 4: "e-drift",
                  5: "h-drift", 6: "e-", 7: "e+", 8: "gamma", 9: "proton",
                  10: "neutron", 11: "pi+", 12: "pi-", 13: "pi0", 14: "kaon+",
                  15: "kaon-", 16: "mu+", 17: "mu-", 99: "other (hadron/ion)"}
VOLUME_NAMES = {0: "world", 1: "Si", 2: "SiO2", 3: "WSi wire", 4: "SiO2 cap"}

# Geometry landmarks, mm. The wire's underside sits on the oxide's top face.
Z_WIRE_BOTTOM = 0.262740
Z_WIRE_TOP = 0.2627447          # 4.7 nm film (cosmetic; only Z_WIRE_BOTTOM is used)
Z_SI_TOP = 0.262500


# ── Ancestry ──────────────────────────────────────────────────────────────────

def _track_table(run):
    """Birth and death row of every track in one run, indexed by track code."""
    d = uproot.open(f"{run}/phonon_steps.root")["Steps"].arrays(
        NTUPLE_COLUMNS, library="pd")
    grouped = d.groupby(["event", "trackID"], sort=False)
    birth = grouped.head(1)
    death = grouped.tail(1)

    # One integer code per (event, track), so ancestry can be walked with
    # array indexing instead of a dictionary lookup per phonon.
    #
    # NB head(1) and tail(1) both return rows in FILE order, not group order, so
    # birth.iloc[i] and death.iloc[i] are different tracks. Every death quantity
    # is therefore aligned onto the birth keys by label, never by position.
    keys = pd.MultiIndex.from_arrays([birth.event, birth.trackID])
    code = pd.Series(np.arange(len(birth)), index=keys)
    parent_keys = pd.MultiIndex.from_arrays([birth.event, birth.parentID])
    parent = code.reindex(parent_keys).to_numpy()      # nan where no parent

    death_keys = pd.MultiIndex.from_arrays([death.event, death.trackID])
    align = lambda col: pd.Series(col.to_numpy(), index=death_keys) \
                          .reindex(keys).to_numpy()

    return {
        "code": code,
        "parent": parent,                              # code of the parent
        "ptype": birth.ptype.to_numpy(),
        "birth_t": birth.preT_ns.to_numpy(),
        "birth_KE": birth.preKE_eV.to_numpy(),
        "birth_vol": birth.volID.to_numpy(),
        "death_proc": align(death.procID),
        # Post-step time of the track's LAST step. For a carrier this is the
        # instant it was stopped, which is also the creation time of its
        # recombination phonons.
        "death_t": align(death.postT_ns),
        "death_z_mm": np.full(len(birth), np.nan),     # not in the ntuple
        "weight": birth.weight.to_numpy(),
    }


def _walk_ancestry(tracks, start_codes, max_depth=500):
    """Follow each track up to its first ancestor that is neither phonon nor carrier.

    Returns (generation, root_code, via_carrier):
      generation   how many PHONON ancestors the track has (carriers excluded,
                   so the meaning is unchanged from before charges were on)
      root_code    the code of the charged shower track that started the chain
      via_carrier  "no" / "e-drift" / "h-drift" / "both" -- which carrier
                   species, if any, the chain passed through

    Carriers are STEPPED THROUGH, not stopped at. With charges on, the first
    non-phonon ancestor is nearly always a carrier, so stopping there reported
    `origin` as "e-drift"/"h-drift" for essentially every hit and threw away
    the shower particle that actually deposited the energy. The carrier is not
    lost -- it comes back as via_carrier.

    A chain with no charged root (its parent row is missing) keeps the last
    phonon or carrier found.
    """
    ptype, parent = tracks["ptype"], tracks["parent"]
    current = start_codes.astype(float)
    generation = np.zeros(len(current), dtype=int)
    saw_e = np.zeros(len(current), dtype=bool)
    saw_h = np.zeros(len(current), dtype=bool)

    for _ in range(max_depth):
        p = np.where(np.isfinite(current), parent[np.nan_to_num(current).astype(int)], np.nan)
        p_type = np.where(np.isfinite(p), ptype[np.nan_to_num(p).astype(int)], -1)
        parent_is_phonon = np.isfinite(p) & np.isin(p_type, list(PHONON_TYPES))
        parent_is_carrier = np.isfinite(p) & np.isin(p_type, list(CARRIER_TYPES))
        stepped = parent_is_phonon | parent_is_carrier
        if not stepped.any():
            break
        saw_e |= parent_is_carrier & (p_type == 4)
        saw_h |= parent_is_carrier & (p_type == 5)
        current = np.where(stepped, p, current)
        generation += parent_is_phonon
    else:
        print(f"prompt_phonons: ancestry deeper than {max_depth}, truncated",
              file=sys.stderr)

    # One more step off the last phonon/carrier lands on the charged track.
    root = np.where(np.isfinite(current),
                    parent[np.nan_to_num(current).astype(int)], np.nan)
    via_carrier = np.where(saw_e & saw_h, "both",
                    np.where(saw_e, "e-drift",
                      np.where(saw_h, "h-drift", "no")))
    return generation, root, via_carrier


def load_run(run):
    """One row per collected phonon of one run, with its ancestry."""
    run = Path(run)
    hits = pd.read_csv(run / "RISQTutorial_hits.txt")
    if hits.empty:
        return pd.DataFrame()
    tracks = _track_table(run)

    keys = pd.MultiIndex.from_arrays([hits["Event ID"], hits["Track ID"]])
    codes = tracks["code"].reindex(keys).to_numpy()
    missing = ~np.isfinite(codes)
    if missing.any():
        print(f"prompt_phonons: {missing.sum()} hits have no ntuple row in "
              f"{run.name}; dropped", file=sys.stderr)
        hits, codes = hits[~missing], codes[~missing]
    codes = codes.astype(int)

    parent = tracks["parent"][codes]
    has_parent = np.isfinite(parent)
    parent_i = np.nan_to_num(parent).astype(int)
    parent_ptype = np.where(has_parent, tracks["ptype"][parent_i], -1)
    parent_is_phonon = has_parent & np.isin(parent_ptype, list(PHONON_TYPES))
    parent_is_carrier = has_parent & np.isin(parent_ptype, list(CARRIER_TYPES))
    parent_death = np.where(has_parent, tracks["death_proc"][parent_i], -1)

    # How this phonon was made.
    #
    # PHONON PARENT. A parent that downconverted dies by procID 2; a parent the
    # film absorbed dies at a boundary step, procID 4. procID 9 is ambiguous --
    # the stepping action OVERWRITES the process on any track the time cut kills
    # -- so those are settled by where the child was born: the film re-emits at
    # the wire surface (G4CMP nudges it ~2 nm clear), while a downconversion can
    # happen anywhere.
    #
    # CARRIER PARENT. Recombination phonons are created on the carrier's final
    # step, so their creation time equals the carrier's death time exactly;
    # Luke phonons are shed earlier, while it still drifts. Both times are read
    # from the ntuple (never from the hits text file) so the equality is not
    # exposed to rounding. See the module docstring for the measured split.
    #
    # NEITHER. Straight off the ionising track: a partition phonon.
    born_at_wire = np.abs(hits["Start Z [mm]"].to_numpy() - Z_WIRE_BOTTOM) < 1e-5
    birth_t = tracks["birth_t"][codes]
    parent_death_t = np.where(has_parent, tracks["death_t"][parent_i], np.nan)
    at_parent_death = parent_is_carrier & np.isclose(
        birth_t, parent_death_t, rtol=0, atol=1e-9, equal_nan=False)

    klass = np.where(parent_is_phonon,
               np.where(parent_death == 4, "film re-emission",
                np.where(parent_death == 2, "downconversion",
                 np.where(born_at_wire, "film re-emission", "downconversion"))),
             np.where(parent_is_carrier,
               np.where(at_parent_death, "recombination", "Luke"),
               "partition"))
    lineage = pd.Series(klass).map(CLASS_LINEAGE).to_numpy()

    generation, root, via_carrier = _walk_ancestry(tracks, codes)
    root_i = np.nan_to_num(root).astype(int)
    origin = np.where(np.isfinite(root),
                      pd.Series(tracks["ptype"][root_i]).map(PARTICLE_NAMES)
                        .fillna("?").to_numpy(), "?")

    return pd.DataFrame({
        "run": run.name,
        "event": hits["Event ID"].to_numpy(),
        "track": hits["Track ID"].to_numpy(),
        "mode": hits["Particle Name"].to_numpy(),
        "class": klass,
        "lineage": lineage,
        "generation": generation,
        "via_carrier": via_carrier,
        "origin": origin,
        "birth_z_mm": hits["Start Z [mm]"].to_numpy(),
        "birth_x_mm": hits["Start X [mm]"].to_numpy(),
        "birth_y_mm": hits["Start Y [mm]"].to_numpy(),
        "birth_t_ns": hits["Start Time [ns]"].to_numpy(),
        "birth_E_meV": hits["Start Energy [eV]"].to_numpy() * 1e3,
        "hit_t_ns": hits["Final Time [ns]"].to_numpy(),
        # Where the phonon was absorbed on the wire (End Z 0.262740 = the
        # wire's underside, larger = its edges / top face).
        "hit_x_mm": hits["End X [mm]"].to_numpy(),
        "hit_y_mm": hits["End Y [mm]"].to_numpy(),
        "hit_z_mm": hits["End Z [mm]"].to_numpy(),
        "weight": hits["Track Weight"].to_numpy(),
        "eV": (hits["Energy Deposited [eV]"] * hits["Track Weight"]).to_numpy(),
        # Depth below the oxide's top face, nm: positive downwards, so the
        # oxide is 0-240 nm and the substrate is everything beyond.
        "depth_nm": (Z_WIRE_BOTTOM - hits["Start Z [mm]"].to_numpy()) * 1e6,
    })


def load(tag_or_path, max_time_ns=None, max_runs=None):
    """Every collected phonon of a run or a whole scan."""
    # A run directory given explicitly is used as is (resolve() needs config/efficiency.txt,
    # which only run_sim.sh --plots writes).
    p = Path(tag_or_path)
    runs = [p] if (p / "config").is_dir() and (p / "RISQTutorial_hits.txt").is_file() else resolve(tag_or_path)
    if max_runs: runs=runs[:max_runs]
    if not runs:
        raise ValueError(f"no complete runs behind {tag_or_path!r}")
    df = pd.concat([load_run(r) for r in runs], ignore_index=True)
    df.attrs["n_runs"] = len(runs)
    df.attrs["tag"] = str(tag_or_path)
    if max_time_ns is not None:
        late = df.hit_t_ns > max_time_ns
        if late.any():
            print(f"prompt_phonons: {late.sum()} hits ({100*late.mean():.2f}%) "
                  f"arrived after {max_time_ns:g} ns and were dropped")
        df = df[~late].reset_index(drop=True)
    return df


# ── Tables ───────────────────────────────────────────────────────────────────

def by(df, column):
    """Share of collected energy and of hits, grouped by one column.

    eff_N is Kish's effective sample size, (sum w)^2 / sum w^2. Read it before
    reading pct_of_energy: the tracked phonons are DOWNSAMPLED, and the classes
    do not share a sampling factor. At the reference charges-on setting
    (produceCharges 1, sampleLuke 1e-4) every Luke phonon carries weight 1e4,
    so a class can hold a large share of the energy on a handful of tracks --
    measured on the 10-seed ivEnergy scan, Luke is 28% of the collected energy
    with eff_N = 50, and its five heaviest hits alone are 6% of the total.
    `hits` counts tracked phonons and flatters such a class; eff_N does not.
    """
    total_eV, total_n = df.eV.sum(), len(df)
    table = df.groupby(column).agg(
        hits=("eV", "size"), eV=("eV", "sum"),
        median_birth_t_ns=("birth_t_ns", "median"),
        median_hit_t_ns=("hit_t_ns", "median"),
        median_depth_nm=("depth_nm", "median"),
    )
    w = df.groupby(column).weight
    table["eff_N"] = w.sum() ** 2 / w.apply(lambda s: (s ** 2).sum())
    table["pct_of_hits"] = 100 * table.hits / total_n
    table["pct_of_energy"] = 100 * table.eV / total_eV
    return table.sort_values("eV", ascending=False)


def per_proton(df):
    """One row per proton: collected energy, hit count, median arrival."""
    return df.groupby(["run", "event"]).agg(
        hits=("eV", "size"), eV=("eV", "sum"),
        median_hit_t_ns=("hit_t_ns", "median"),
        median_depth_nm=("depth_nm", "median"),
    )


# ── Plots ────────────────────────────────────────────────────────────────────

def _legend_above(ax, handles=None, ncol=3):
    """One row of labels above the frame, so nothing sits on the data."""
    kw = dict(loc="lower left", bbox_to_anchor=(0., 1.01, 1., 0.1), mode="expand",
              ncol=ncol,  fontsize=9,
              handletextpad=0.4, columnspacing=1.2)
    return ax.legend(handles=handles, **kw) if handles else ax.legend(**kw)


def plot_birth_zt(df, ax=None, sample=60000, seed=0, time="birth"):
    """Creation depth against creation time, one dot per collected phonon.

    Depth runs downwards from the wire, so the panel is the device in
    cross-section: negative is the cap above the wire, 0-240 nm the thermal
    oxide, beyond that the substrate. The depth axis is linear within +-10 nm
    of the wire (where the film's own re-emission sits) and logarithmic outside
    it, which is the only way nanometres and half a millimetre share one panel.

    time="birth" puts the phonon's creation time on x; time="hit" puts the time
    it reached the wire instead (depth is still where it was created).
    """
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D


    def _legend_above(ax, handles=None, ncol=3):
        """One row of labels above the frame, so nothing sits on the data."""
        kw = dict(loc="lower left", bbox_to_anchor=(0., 0.01, 1., 0.1), mode="expand",
                ncol=ncol,  fontsize=9,
                handletextpad=0.4, columnspacing=1.2)
        return ax.legend(handles=handles, **kw) if handles else ax.legend(**kw)

    tcol = {"birth": "birth_t_ns", "hit": "hit_t_ns"}[time]
    if ax is None:
        _, ax = plt.subplots(figsize=(9, 6))

    d = df
    if sample and len(df) > sample:
        d = df.sample(sample, random_state=seed)

    # Colour by CLASS, and give each class its own marker. No five-hue set
    # clears the CVD floors on the all-pairs list (see CLASS_COLORS), so shape
    # carries identity as well as colour. Frequent classes are drawn small and
    # light underneath; rare ones (< 5 % of hits) large, opaque and on top.
    shares = {n: 100 * (df["class"] == n).mean() for n in CLASS_ORDER}
    for name in sorted(CLASS_ORDER, key=lambda n: -shares[n]):
        sel = d[d["class"] == name]
        if sel.empty:
            continue
        rare = shares[name] < 5
        ax.plot(sel[tcol].clip(lower=2e-4), sel.depth_nm, CLASS_MARKERS[name],
                ms=(4.2 if rare else 1.6), alpha=0.9 if rare else 0.18,
                color=CLASS_COLORS[name], ls="none", mec="none",
                zorder=3 if rare else 2)

    ax.set_xscale("log")
    # Data-driven upper limit. This used to be hardcoded at 70 ns, which suits
    # the 50 ns prompt configuration and silently truncates a 4 us run: every
    # creation time past 70 ns piled into the right-hand edge and the panel
    # looked like a solid bar. The 70 ns floor keeps the prompt runs framed
    # exactly as before.
    ax.set_xlim(4e-4, max(70, df[tcol].max() * 1.4))
    # Linear only in the last 10 nm before the wire; log elsewhere. With the
    # old 240 nm threshold most of the panel was empty space above the film.
    ax.set_yscale("symlog", linthresh=10, linscale=0.6)
    ax.set_ylim(-60, 6e5)
    ax.invert_yaxis()
    ax.set_xlabel("Time of creation [ns]" if time == "birth" else "Time of hit at the wire [ns]")
    ax.set_ylabel("Depth below wire [nm]")

    ax.axhline(0, lw=1.0, zorder=1)
    ax.axhline(240,lw=0.8, ls="--", zorder=1)
    # Right edge: the left of the panel carries the primary stripes.
    for y, text in ((0, "wire"), (240, "oxide / Si")):
        ax.text(0.988, y, text, transform=ax.get_yaxis_transform(), va="bottom",
                ha="right", fontsize=8)

    _legend_above(ax, [Line2D([], [], marker=CLASS_MARKERS[n], ls="none", ms=6,
                              color=CLASS_COLORS[n], mec="none",
                              label=f"{n} ({shares[n]:.1f}%)")
                       for n in CLASS_ORDER if shares[n] > 0], ncol=1)
    return ax


def plot_depth_energy(df, ax=None, bins=40):
    """Collected energy against the depth at which the phonon was created.

    Phonons created in the cap (above the wire) are excluded rather than piled
    into the first bin, and counted in the axis label instead.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(9, 7))

    below = df[df.depth_nm > 0]
    above_eV = df.eV.sum() - below.eV.sum()
    edges = np.logspace(np.log10(max(below.depth_nm.min(), 0.5)),
                        np.log10(below.depth_nm.max()), bins)
    # One series, so it takes categorical slot 1 rather than a class hue --
    # the class yellow is the weakest of the five against white and this line
    # carries no legend to lean on.
    ax.hist(below.depth_nm, bins=edges, weights=below.eV, histtype="step",
            lw=1.4, color="#2a78d6")

    ax.set_xscale("log")
    ax.set_xlabel("depth below the wire at creation [nm]")
    ax.set_ylabel("collected energy [eV]")
    ax.axvline(240, lw=0.8, ls="--")
    # Mid-height: the histogram is low at this depth, and the summary text
    # below occupies the top-left corner.
    ax.text(240, 0.55, " oxide / Si", transform=ax.get_xaxis_transform(),
            va="center", ha="left", fontsize=8)
    oxide = 100 * below.eV[below.depth_nm <= 240].sum() / df.eV.sum()
    # Upper LEFT: the right half carries the substrate peak, and the dashed
    # line already has its own label.
    ax.text(0.02, 0.94, f"{oxide:.1f}% of the collected energy is created in "
                        f"the oxide,\n{100*above_eV/df.eV.sum():.1f}% in the cap",
            transform=ax.transAxes, va="top", ha="left", fontsize=8)
    return ax


def plot_arrival(df, ax=None, bins=25):
    """When the collected energy arrives, split by how the phonon was made."""
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(9, 7))

    # Two passes. The first, over the full arrival range, finds where the
    # collected energy actually stops; the second bins over THAT range. Binning
    # once over the full range put every real bin into the first tenth of the
    # panel and left ~3 usable bins, because a single sub-eV hit can arrive
    # ~10x later than the bulk.
    close = lambda h: np.append(h, h[-1])    # so the last bin is drawn too
    coarse = np.linspace(0, df.hit_t_ns.max(), bins + 1)
    scout, _ = np.histogram(df.hit_t_ns, bins=coarse, weights=df.eV)
    visible = np.nonzero(scout >= max(1.0, scout.max() / 1e4))[0]
    hi = coarse[visible[-1] + 1] if len(visible) else coarse[-1]
    beyond = df.eV[df.hit_t_ns > hi].sum()

    edges = np.linspace(0, hi, bins + 1)
    # A RATE, eV / ns / proton -- the same units as phonon_arrival_time.py.
    # Plain eV-per-bin made bar height depend on the bin width and on how many
    # protons were pooled: narrowing the bins above cut the 50 ns scan's peak
    # bar to 0.68x and the 10 ns scan's to 0.16x with the physics unchanged.
    norm = np.diff(edges)[0] * df.groupby(["run", "event"]).ngroups
    total, _ = np.histogram(df.hit_t_ns, bins=edges, weights=df.eV)
    total = total / norm
    ax.step(edges, close(total), where="post", lw=1.4, color=INK, label="all")
    for name in CLASS_ORDER:                      # per class, not stacked
        sel = df[df["class"] == name]
        if sel.empty:
            continue
        h, _ = np.histogram(sel.hit_t_ns, bins=edges, weights=sel.eV)
        ax.step(edges, close(h / norm), where="post", color=CLASS_COLORS[name],
                lw=1.2, label=name)

    ax.set_yscale("log")
    ax.set_ylim(bottom=total.max() / 1e4)
    ax.set_xlim(0, edges[-1])
    # Whatever the range cut leaves out is stated on the panel, not dropped
    # silently.
    if beyond > 0:
        # Below the frame, not inside it: at this y-scale the bottom-right
        # corner of the panel is where the two rare classes live.
        ax.text(1.0, -0.26,
                f"+{beyond:.3g} eV ({100 * beyond / df.eV.sum():.2g}% of the "
                f"total) arrives after {hi:.0f} ns, beyond the axis",
                transform=ax.transAxes, va="top", ha="right", fontsize=8,
                color=INK_SECONDARY)
    ax.set_xlabel("arrival time at the wire [ns]")
    ax.set_ylabel("collected energy [eV / ns / proton]")
    # Five series: a legend is not optional, and several of these hues are
    # below 3:1 against white, so colour alone must not carry identity.
    _legend_above(ax, ncol=3)
    return ax


# ── CLI ──────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", help="tag or path of a run or scan directory")
    ap.add_argument("--max-time", type=float, default=None,
                    help="drop hits later than this (ns); default keeps all")
    ap.add_argument("--out-prefix", default=None,
                    help="write <prefix>_birth_zt.png etc.")
    args = ap.parse_args()

    df = load(args.config, args.max_time)
    protons = df.groupby(["run", "event"]).ngroups
    print(f"{len(df)} collected phonons from {protons} protons "
          f"({df.attrs['n_runs']} runs), {df.eV.sum():.0f} eV weighted\n")
    with pd.option_context("display.float_format", "{:.4g}".format,
                           "display.width", 140):
        for column in ("class", "lineage", "generation", "via_carrier",
                       "origin", "mode"):
            print(f"--- by {column} ---")
            print(by(df, column).to_string(), "\n")

    if args.out_prefix:
        import matplotlib
        matplotlib.use("Agg")
        for name, fn in (("birth_zt", plot_birth_zt),
                         ("depth_energy", plot_depth_energy),
                         ("arrival", plot_arrival)):
            ax = fn(df)
            path = f"{args.out_prefix}_{name}.png"
            ax.figure.savefig(path, dpi=150, bbox_inches="tight",
                        )
            print(f"wrote {path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
