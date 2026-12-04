#!/usr/bin/env python3
"""
plot_geometry.py
────────────────
Draw the simulated geometry: the WSi meander in plan view, and the layer stack
in cross-section. Written because the stack spans five orders of magnitude in Z
(525 um substrate -> 3 nm film), so no single linear axis can show it, and the
Geant4 OGL viewer needs a display this cluster does not have.

Three panels:
  left    XY plan view of the whole 10x10 mm substrate, meander to scale
  middle  XY zoom on a few strips, so pitch and gap are visible
  right   Z cross-section with a BROKEN axis: substrate compressed, top few
          microns at true scale

Geometry is read from a run's config/geometry.txt when given, so the figure
always matches the run it documents; otherwise the compiled defaults are used.

Usage:
    python plot_geometry.py --out geometry.png
    python plot_geometry.py --run outputs/<run_dir> --out geometry.png
"""

import argparse
import re
import sys

import numpy as np
# NB matplotlib backend: do NOT call matplotlib.use() at import time. This
# module is imported by AnalysisTools/scans.ipynb, and forcing "Agg" here
# switches the whole Jupyter kernel to a non-interactive backend, so inline
# plots silently stop rendering. main() sets it instead, and run_sim.sh already
# exports MPLBACKEND=Agg for the batch path.
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# Compiled defaults, from RISQTutorialDetectorConstruction.cc.
DEFAULTS = dict(
    half_xy_mm=0.500,        # 1 x 1 mm die
    si_um=525.0,
    sio2_nm=240.0,
    n_strips=31,             # one pixel of the 4.7 nm device
    strip_len_mm=0.990,      # along X
    strip_width_nm=1000.0,   # along Y
    strip_gap_nm=3000.0,
    film_nm=4.7,
)

C_SI, C_SIO2, C_WSI, C_AIR = "#7fb2d9", "#e0b050", "#d94f4f", "#f2f2f2"


def parse_geometry(path, g):
    """Override defaults from the '### ' lines run_sim.sh saves."""
    txt = open(path).read()
    m = re.search(r"Si\((\d+(?:\.\d+)?)\s*um\)\s*\+\s*SiO2\((\d+(?:\.\d+)?)\s*nm\)", txt)
    if m:
        g["si_um"], g["sio2_nm"] = float(m.group(1)), float(m.group(2))
    m = re.search(r"Wire:\s*(\d+)\s*strips,\s*([\d.]+)\s*x\s*([\d.]+)\s*nm\s*x\s*"
                  r"([\d.]+)\s*nm,\s*pitch\s*([\d.]+)\s*nm", txt)
    if m:
        g["n_strips"] = int(m.group(1))
        g["strip_len_mm"] = float(m.group(2))
        g["strip_width_nm"] = float(m.group(3))
        g["film_nm"] = float(m.group(4))
        g["strip_gap_nm"] = float(m.group(5)) - g["strip_width_nm"]
    return g


def meander_path(g):
    """Centre-line of the serpentine, in mm — the same construction the
    detector code uses (strips along X, half-annulus turns alternating end)."""
    pitch = (g["strip_width_nm"] + g["strip_gap_nm"]) * 1e-6   # nm -> mm
    n = g["n_strips"]
    span = n * pitch
    half_len = g["strip_len_mm"] / 2.0
    xs, ys = [], []
    for i in range(n):
        y = -span / 2.0 + (i + 0.5) * pitch
        if i % 2 == 0:
            xs += [-half_len, half_len]
        else:
            xs += [half_len, -half_len]
        ys += [y, y]
        if i + 1 < n:                     # turn to the next strip
            turn_x = half_len if i % 2 == 0 else -half_len
            y2 = y + pitch
            th = np.linspace(-np.pi / 2, np.pi / 2, 12)
            sign = 1.0 if i % 2 == 0 else -1.0
            xs += list(turn_x + sign * (pitch / 2.0) * np.cos(th))
            ys += list((y + y2) / 2.0 + (pitch / 2.0) * np.sin(th))
    return np.array(xs), np.array(ys), span


def panel_plan(ax, g, span):
    h = g["half_xy_mm"]
    ax.add_patch(mpatches.Rectangle((-h, -h), 2 * h, 2 * h,
                                    facecolor=C_SI, edgecolor="#40607f", lw=1.0))
    x, y, _ = meander_path(g)
    ax.plot(x, y, color=C_WSI, lw=0.35, solid_joinstyle="round")
    ax.add_patch(mpatches.Rectangle(
        (-g["strip_len_mm"] / 2 * 1.15, -span / 2 * 1.15),
        g["strip_len_mm"] * 1.15, span * 1.15,
        fill=False, edgecolor="#333333", lw=0.8, ls="--"))
    ax.set_xlim(-h * 1.04, h * 1.04)
    ax.set_ylim(-h * 1.04, h * 1.04)
    ax.set_aspect("equal")
    ax.set_xlabel("X [mm]")
    ax.set_ylabel("Y [mm]")
    ax.set_title(f"Plan view — {g['n_strips']}-strip meander\n"
                 f"on a {2*h:.0f} × {2*h:.0f} mm substrate", fontsize=9)


def panel_meander(ax, g, span):
    """The device alone. On the 10 mm substrate it is a 0.9 mm speck, so the
    serpentine is only legible at this intermediate zoom."""
    x, y, _ = meander_path(g)
    ax.plot(x, y, color=C_WSI, lw=0.5, solid_joinstyle="round")
    pad = span * 0.08
    ax.set_xlim(-g["strip_len_mm"] / 2 - pad, g["strip_len_mm"] / 2 + pad)
    ax.set_ylim(-span / 2 - pad, span / 2 + pad)
    ax.set_aspect("equal")
    ax.set_xlabel("X [mm]")
    ax.set_ylabel("Y [mm]")
    ax.set_title(f"The meander alone\n{g['strip_len_mm']} × {span:.2f} mm active area",
                 fontsize=9)


def panel_zoom(ax, g):
    pitch_um = (g["strip_width_nm"] + g["strip_gap_nm"]) * 1e-3
    w_um = g["strip_width_nm"] * 1e-3
    n_show = 5
    for i in range(n_show):
        y = (i - n_show / 2.0) * pitch_um
        ax.add_patch(mpatches.Rectangle((-40, y - w_um / 2), 80, w_um,
                                        facecolor=C_WSI, edgecolor="none"))
    ax.annotate("", xy=(25, -n_show / 2 * pitch_um + pitch_um * 0.5 - w_um / 2),
                xytext=(25, -n_show / 2 * pitch_um + pitch_um * 0.5 + w_um / 2),
                arrowprops=dict(arrowstyle="<->", color="#222222", lw=1.0))
    ax.text(27, -n_show / 2 * pitch_um + pitch_um * 0.5,
            f"{g['strip_width_nm']:.0f} nm wide", fontsize=8, va="center")
    ax.annotate("", xy=(-25, -n_show / 2 * pitch_um + pitch_um * 0.5),
                xytext=(-25, -n_show / 2 * pitch_um + pitch_um * 1.5),
                arrowprops=dict(arrowstyle="<->", color="#222222", lw=1.0))
    ax.text(-27, -n_show / 2 * pitch_um + pitch_um,
            f"pitch\n{pitch_um*1e3:.0f} nm", fontsize=8, va="center", ha="right")
    ax.set_xlim(-40, 40)
    ax.set_ylim(-n_show / 2 * pitch_um - pitch_um * 0.3,
                n_show / 2 * pitch_um + pitch_um * 0.3)
    ax.set_xlabel("X [µm]")
    ax.set_ylabel("Y [µm]")
    ax.set_title("Zoom — strip pitch and width", fontsize=9)


def panel_stack(ax, g):
    """Cross-section with a broken Z axis: the substrate would otherwise make
    the 280 nm oxide and 3 nm film invisible (a 175 000:1 ratio)."""
    sio2_um = g["sio2_nm"] * 1e-3
    film_um = g["film_nm"] * 1e-3
    top_window = 0.6                      # um shown at true scale above the Si
    ax.add_patch(mpatches.Rectangle((0, -1.0), 1, 1.0, facecolor=C_SI))
    ax.text(0.5, -0.5, f"Si substrate\n{g['si_um']:.0f} µm\n(axis compressed)",
            ha="center", va="center", fontsize=8)
    ax.add_patch(mpatches.Rectangle((0, 0), 1, sio2_um, facecolor=C_SIO2))
    ax.text(1.04, sio2_um / 2, f"SiO₂  {g['sio2_nm']:.0f} nm",
            fontsize=8, va="center")
    ax.add_patch(mpatches.Rectangle((0, sio2_um), 1, film_um, facecolor=C_WSI))
    ax.text(1.04, sio2_um + film_um, f"WSi film  {g['film_nm']:.0f} nm",
            fontsize=8, va="bottom", color=C_WSI)
    ax.add_patch(mpatches.Rectangle((0, sio2_um + film_um), 1,
                                    top_window - sio2_um - film_um,
                                    facecolor=C_AIR))
    ax.text(0.5, (sio2_um + film_um + top_window) / 2,
            "world volume = G4_AIR", ha="center", va="center",
            fontsize=8, color="#666666")
    for yb in (-0.06, -0.03):             # axis-break marks
        ax.plot([-0.03, 0.12], [yb, yb + 0.02], color="k", lw=1.0,
                clip_on=False, zorder=5)
    ax.set_xlim(0, 1)
    ax.set_ylim(-1.0, top_window)
    ax.set_xticks([])
    ax.set_ylabel("Z above the Si/SiO₂ interface [µm]")
    ax.set_title("Layer stack (Z broken;\ntop of stack at true scale)", fontsize=9)


def main():
    matplotlib.use("Agg", force=True)   # batch: no display
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--run", help="run dir; reads config/geometry.txt from it")
    ap.add_argument("--geometry", help="path to a geometry.txt directly")
    ap.add_argument("--out", default="geometry.png")
    args = ap.parse_args()

    g = dict(DEFAULTS)
    src = args.geometry or (f"{args.run}/config/geometry.txt" if args.run else None)
    if src:
        try:
            g = parse_geometry(src, g)
            print(f"geometry from {src}")
        except OSError as e:
            print(f"warning: {e}; using compiled defaults", file=sys.stderr)
    else:
        print("using compiled defaults from RISQTutorialDetectorConstruction.cc")

    _, _, span = meander_path(g)
    print(f"  meander spans {span:.4f} mm in Y, {g['strip_len_mm']} mm in X")

    fig, axes = plt.subplots(1, 4, figsize=(18, 5))
    panel_plan(axes[0], g, span)
    panel_meander(axes[1], g, span)
    panel_zoom(axes[2], g)
    panel_stack(axes[3], g)
    fig.suptitle("RISQTutorial geometry as simulated — "
                 "substrate, oxide, WSi meander. No shielding, holder or "
                 "readout is modelled.", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(args.out, dpi=150)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
