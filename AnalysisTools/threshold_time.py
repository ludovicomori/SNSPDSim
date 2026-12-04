#!/usr/bin/env python3
"""How long until the phonon energy collected at the wire reaches a threshold?

For every proton, the hits at the wire are put in time order and their weighted
energy is summed as it arrives. The THRESHOLD TIME of that proton is the arrival
time of the hit that first takes the running sum to E_threshold (default 10 eV).
A configuration (a single run, or a scan of runs) becomes one point:

    central value = mean of the threshold times over its protons
    error bar     = standard deviation over its protons (spread, not s.e.m.)

Command line — each item is LABEL=TAG, or just TAG (then the label is the tag):

    threshold_time.py A=A_slab10mm B=B_slab1mm C1=C1_meander_offwire \\
        C2=C2_meander_onwire D1=D1_cap40_offwire D2=D2_cap40_onwire \\
        D3=D3_cap40_offwire_t6000_mgp3 --E-threshold 10 --out threshold_10eV.png

A TAG is resolved against outputs/ and the /ceph output root (OUTPUT_ROOTS): it matches `*_<TAG>` (a single run) or
`*_<TAG>_scan` (a scan directory, whose job directories are all used), and must
match exactly one directory. A path to a run or scan directory also works.

Things to know before reading the plot
--------------------------------------
* The unit of statistics is the PROTON. A single run with /run/beamOn 5 gives
  five protons; a scan of eight single-event jobs gives eight. Both are handled
  the same way. A point built from one proton has no error bar.
* Protons are listed from RISQTutorial_primary.txt, not from the hits file — a
  proton that deposits nothing at the wire has no hits at all, and would
  otherwise vanish instead of counting as "never reached the threshold".
  Protons that never reach it are excluded from the mean and REPORTED
  (column n_reached), because a mean that quietly drops them is biased early.
* Energy is weighted (Energy Deposited x Track Weight), as for the efficiency.
  One hit therefore adds weight x ~0.56 meV (2 Delta, T_c 1.85 K) at a time, so the crossing time is
  resolved only to the arrival spacing of hits of that size. The table reports
  eV_per_hit; runs with a smaller G4CMP_MIN_GENPARTICLES carry heavier weights
  and so cross the threshold in coarser steps.
* The threshold is absolute, in eV, not a fraction of the energy deposited. The
  energy put into the phonon system itself varies ~12% r.m.s. between protons
  (docs/TODO.md A10), and that variation is part of the spread shown here.
"""
import getpass
import argparse
import glob
import os
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parent.parent
OUTPUTS = REPO / "outputs"
# Runs also live on /ceph while the home share is full (docs/state.md §7).
# A bare tag is looked up in every root here, in this order.
CEPH_OUTPUTS = Path(os.environ.get("RISQ_SCAN_OUTPUT_ROOT",
                                   f"/ceph/cms/store/user/{getpass.getuser()}/RISQTutorial_outputs"))
OUTPUT_ROOTS = (OUTPUTS, CEPH_OUTPUTS)

HIT_COLUMNS = ["Event ID", "Energy Deposited [eV]", "Track Weight", "Final Time [ns]"]

# Chart styling: one series, so one hue (blue slot 1 of the reference palette)
# on neutral chrome. Text stays in ink colors, never the series color.
SERIES = "#2a78d6"
SERIES_LIGHT = "#9ec5f4"     # same hue, lighter step: per-proton dots, recessive
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"


# ── Finding the runs behind a tag ─────────────────────────────────────────────

def is_run_dir(path):
    return (Path(path) / "config").is_dir()


def resolve(tag_or_path, outputs=None):
    """Return the list of completed run directories behind a tag or a path.

    A bare tag is searched in `outputs` if given (one directory or a list),
    otherwise in every OUTPUT_ROOTS entry (repo outputs/ and /ceph); it must
    match exactly one directory across all of them.
    """
    p = Path(tag_or_path)
    if p.is_dir():
        candidates = [p]
    else:
        roots = OUTPUT_ROOTS if outputs is None else (
            [outputs] if isinstance(outputs, (str, Path)) else outputs)
        candidates = sorted({c for root in map(Path, roots)
                             for pat in (f"*_{tag_or_path}", f"*_{tag_or_path}_scan")
                             for c in glob.glob(str(root / pat))})
        candidates = [Path(c) for c in candidates if Path(c).is_dir()]
        if len(candidates) != 1:
            found = "\n  ".join(map(str, candidates)) or "(none)"
            where = ", ".join(map(str, roots))
            raise ValueError(f"tag {tag_or_path!r} must match exactly one directory "
                             f"in {where}, found:\n  {found}")

    root = candidates[0]
    runs = [root] if is_run_dir(root) else sorted(d for d in root.iterdir() if is_run_dir(d))
    return [r for r in runs if run_is_complete(r)]


def run_is_complete(run):
    """A finished run has a non-empty efficiency.txt and both output text files."""
    eff = run / "config" / "efficiency.txt"
    return (eff.is_file() and eff.stat().st_size > 0
            and (run / "RISQTutorial_hits.txt").is_file()
            and (run / "RISQTutorial_primary.txt").is_file())


# ── Loading: one cumulative-energy curve per proton ──────────────────────────

@lru_cache(maxsize=None)
def load_protons(run):
    """All protons of one run, as a list of (times, cumulative_eV) arrays.

    Cached per run directory, so changing the threshold never re-reads a file.
    """
    run = Path(run)
    primaries = pd.read_csv(run / "RISQTutorial_primary.txt", sep=r"[\s,]+",
                            engine="python", skiprows=1, header=None)
    event_ids = sorted(primaries[1].astype(int).unique())    # column 1 = Event ID

    hits = pd.read_csv(run / "RISQTutorial_hits.txt", usecols=HIT_COLUMNS)
    hits["eV"] = hits["Energy Deposited [eV]"] * hits["Track Weight"]
    hits = hits.sort_values("Final Time [ns]")
    by_event = dict(tuple(hits.groupby("Event ID")))

    protons = []
    for ev in event_ids:
        h = by_event.get(ev)
        if h is None:                                  # nothing reached the wire
            protons.append((np.empty(0), np.empty(0), np.nan))
            continue
        protons.append((h["Final Time [ns]"].to_numpy(),
                        h["eV"].cumsum().to_numpy(),
                        float(h["eV"].median())))
    return tuple(protons)


def threshold_time(times, cumulative_eV, E_threshold):
    """Arrival time at which the running sum first reaches E_threshold (nan if never)."""
    i = np.searchsorted(cumulative_eV, E_threshold)      # first index with cum >= E
    return float(times[i]) if i < len(times) else float("nan")


# ── One row per configuration ─────────────────────────────────────────────────

def summarize(configs, E_threshold=10.0, outputs=None):
    """configs: dict label -> tag (or path). Returns one row per label."""
    rows = []
    for label, tag in configs.items():
        runs = resolve(tag, outputs)
        protons = [p for run in runs for p in load_protons(str(run))]
        t = np.array([threshold_time(tt, cum, E_threshold) for tt, cum, _ in protons])
        reached = t[np.isfinite(t)]
        rows.append({
            "label": label,
            "tag": tag,
            "runs": len(runs),
            "n_protons": len(t),
            "n_reached": len(reached),
            "mean_ns": reached.mean() if len(reached) else np.nan,
            "std_ns": reached.std(ddof=1) if len(reached) > 1 else np.nan,
            "min_ns": reached.min() if len(reached) else np.nan,
            "max_ns": reached.max() if len(reached) else np.nan,
            "eV_per_hit": np.nanmedian([w for *_, w in protons]) if protons else np.nan,
            "times_ns": t,
        })
    return pd.DataFrame(rows)


# ── Plot ─────────────────────────────────────────────────────────────────────

def legend_text(show_protons=True):
    text = "mean ± standard deviation over protons; hollow = one proton"
    return text + ("; light dots = individual protons" if show_protons else "")


def plot(table, E_threshold, ax=None, log_y=True, show_protons=True, subtitle=True):
    """Dot + error-bar chart, one point per configuration, categorical x.

    show_protons overlays every proton's own threshold time as a faint dot, so a
    configuration whose protons fall into two groups (e.g. beam on a strip:
    some reach the threshold in picoseconds, some in nanoseconds) is not hidden
    behind a mean and a standard deviation that describe neither group.
    """
    import matplotlib.pyplot as plt

    if ax is None:
        _, ax = plt.subplots(figsize=(max(5.0, 1.0 + 0.9 * len(table)), 4.4),
                             facecolor=SURFACE)
    ax.set_facecolor(SURFACE)
    x = np.arange(len(table))
    mean = table["mean_ns"].to_numpy(float)
    std = np.nan_to_num(table["std_ns"].to_numpy(float))

    if show_protons:
        rng = np.random.default_rng(0)                   # fixed jitter, stable plots
        for xi, times in zip(x, table["times_ns"]):
            t = times[np.isfinite(times)]
            ax.plot(xi + 0.22 + rng.uniform(-0.06, 0.06, len(t)), t, "o", ms=5,
                    color=SERIES_LIGHT, mec=SURFACE, mew=1, zorder=2, ls="none")

    # On a log axis a bar reaching mean - std <= 0 cannot be drawn; it is run to
    # the bottom edge instead, which reads correctly as "consistent with ~0".
    all_t = np.concatenate([t[np.isfinite(t)] for t in table["times_ns"]] or [np.empty(0)])
    positive_lows = [v for v in list(mean - std) + (list(all_t) if show_protons else [])
                     if np.isfinite(v) and v > 0]
    bottom = min(positive_lows) / 3.0 if log_y and positive_lows else None
    lower = np.minimum(std, mean - bottom) if bottom else std

    single = table["n_reached"].to_numpy() < 2
    for filled in (True, False):                      # hollow marker = no error bar
        sel = (~single) if filled else single
        if not sel.any():
            continue
        ax.errorbar(x[sel], mean[sel], yerr=[lower[sel], std[sel]], fmt="o",
                    ms=8, color=SERIES, mfc=SERIES if filled else SURFACE,
                    mec=SERIES, mew=2, elinewidth=2, capsize=4, capthick=2, zorder=3)

    ticks = []
    for _, r in table.iterrows():
        n = f"n={r.n_protons}" if r.n_reached == r.n_protons else f"{r.n_reached}/{r.n_protons} reached"
        ticks.append(f"{r.label}\n{n}")
    ax.set_xticks(x, ticks)
    ax.set_xlim(-0.6, len(table) - 0.4)

    if log_y:
        ax.set_yscale("log")
        if bottom:
            ax.set_ylim(bottom=bottom)
    ax.set_ylabel("time [ns]")
    
    # ax.set_title(f"Time for the phonon energy at the wire to reach {E_threshold:g} eV",
    #              color=INK, loc="left", fontsize=12, pad=24)
    # if subtitle:
    #     ax.text(0.0, 1.02, legend_text(show_protons), transform=ax.transAxes,
    #             color=INK_SECONDARY, fontsize=9, va="bottom")

    # ax.grid(axis="y", which="major", color=GRID, lw=0.8)
    # ax.set_axisbelow(True)
    # for side in ("top", "right"):
    #     ax.spines[side].set_visible(False)
    # for side in ("left", "bottom"):
    #     ax.spines[side].set_color(AXIS)
    # ax.tick_params(colors=INK_SECONDARY, which="both")
    return ax


# ── CLI ──────────────────────────────────────────────────────────────────────

def parse_configs(items):
    configs = {}
    for item in items:
        label, _, tag = item.partition("=")
        configs[label if tag else item] = tag or item
    return configs


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("configs", nargs="+", help="LABEL=TAG or TAG (or a directory)")
    ap.add_argument("--E-threshold", type=float, default=10.0, dest="E",
                    help="cumulative weighted energy at the wire, in eV (default 10)")
    ap.add_argument("--linear", action="store_true", help="linear instead of log y axis")
    ap.add_argument("--no-protons", action="store_true",
                    help="hide the per-proton dots, leaving only mean and std")
    ap.add_argument("--out", help="write the plot here (png/pdf)")
    args = ap.parse_args()

    table = summarize(parse_configs(args.configs), args.E)
    cols = ["label", "runs", "n_protons", "n_reached", "mean_ns", "std_ns",
            "min_ns", "max_ns", "eV_per_hit"]
    with pd.option_context("display.float_format", "{:.4g}".format, "display.width", 120):
        print(f"threshold = {args.E:g} eV")
        print(table[cols].to_string(index=False))

    if args.out:
        import matplotlib
        matplotlib.use("Agg")
        ax = plot(table, args.E, log_y=not args.linear, show_protons=not args.no_protons)
        ax.figure.savefig(args.out, dpi=150, bbox_inches="tight", facecolor=SURFACE)
        print(f"wrote {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
