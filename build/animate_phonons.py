#!/usr/bin/env python3
"""
animate_phonons.py
Reads phonon_steps.root produced by RISQTutorialSteppingAction and renders
a time-lapse animation of phonon propagation through the Si + SiO2 bilayer.

Usage:
    python animate_phonons.py [phonon_steps.root] [--event 0] [--fps 15] [--out phonons.gif]

Requirements:
    pip install uproot awkward matplotlib numpy imageio
"""

import argparse
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.collections import LineCollection
import uproot
import imageio.v2 as imageio
from pathlib import Path

# ── Particle type encoding (matches RISQTutorialSteppingAction) ───────────────
PTYPE = {
    1: ("phononL",            "#4488FF", 0.7),
    2: ("phononTF",           "#00CC44", 0.7),
    3: ("phononTS",           "#FF4444", 0.7),
    4: ("G4CMPDriftElectron", "#CC44FF", 0.9),
    5: ("G4CMPDriftHole",     "#FF8800", 0.9),
    6: ("e-",                 "#FFFF00", 0.6),
    9: ("proton",             "#FFFFFF", 1.0),
   99: ("other",              "#888888", 0.3),
}

# ── Geometry constants (must match DetectorConstruction) ─────────────────────
SI_HALF_Z   =  0.2625    # mm
SIO2_THICK  =  0.000280  # mm  (280 nm)
SIO2_BOT_Z  =  SI_HALF_Z
SIO2_TOP_Z  =  SI_HALF_Z + SIO2_THICK

def load_event(path, event_id):
    with uproot.open(path) as f:
        tree = f["Steps"]
        arrays = tree.arrays(
            ["event","trackID","ptype",
             "preX_mm","preY_mm","preZ_mm","preT_ns",
             "postX_mm","postY_mm","postZ_mm","postT_ns"],
            library="np"
        )
    mask = arrays["event"] == event_id
    return {k: v[mask] for k, v in arrays.items()}

def fig_to_rgb(fig):
    """Convert matplotlib figure to RGB numpy array (matplotlib-version safe)."""
    fig.canvas.draw()
    try:
        # matplotlib >= 3.8
        buf = np.asarray(fig.canvas.buffer_rgba())
        return buf[:, :, :3]
    except AttributeError:
        pass
    try:
        buf = np.frombuffer(fig.canvas.tostring_rgb(), dtype=np.uint8)
        w, h = fig.canvas.get_width_height()
        return buf.reshape(h, w, 3)
    except AttributeError:
        pass
    # fallback: tostring_argb
    buf = np.frombuffer(fig.canvas.tostring_argb(), dtype=np.uint8)
    w, h = fig.canvas.get_width_height()
    buf = buf.reshape(h, w, 4)
    return buf[:, :, 1:]  # drop alpha, keep RGB

def make_frame(data, t_max_ns, view="XZ", figsize=(10, 7)):
    """Render all steps with postT_ns <= t_max_ns."""
    mask = data["postT_ns"] <= t_max_ns
    d = {k: v[mask] for k, v in data.items()}

    fig, ax = plt.subplots(figsize=figsize, facecolor="#0a0a1a")
    ax.set_facecolor("#0a0a1a")

    # ── Draw geometry ─────────────────────────────────────────────────────────
    hx = 1.5  # mm half-width of view
    # Si layer
    ax.add_patch(mpatches.Rectangle(
        (-hx, -SI_HALF_Z), 2*hx, 2*SI_HALF_Z,
        color="#1a2a4a", zorder=0))
    ax.text(hx*0.97, 0, "Si  525 µm", color="#4488bb",
            ha="right", va="center", fontsize=8, alpha=0.8)

    # SiO2 layer (drawn thicker than 280 nm so it's visible)
    sio2_draw = max(SIO2_THICK, 0.008)
    ax.add_patch(mpatches.Rectangle(
        (-hx, SIO2_BOT_Z), 2*hx, sio2_draw,
        color="#2a1a00", zorder=0))
    ax.text(hx*0.97, SIO2_BOT_Z + sio2_draw*0.5,
            "SiO₂ 280 nm", color="#cc9922",
            ha="right", va="center", fontsize=7, alpha=0.9)

    # Interface line
    ax.axhline(SIO2_BOT_Z, color="#556677", lw=0.6, ls="--", alpha=0.6)
    ax.axhline(-SI_HALF_Z, color="#556677", lw=0.4, ls=":", alpha=0.4)

    # ── Draw tracks ───────────────────────────────────────────────────────────
    if view == "XZ":
        x0, x1 = d["preX_mm"],  d["postX_mm"]
        y0, y1 = d["preZ_mm"],  d["postZ_mm"]
    else:  # YZ
        x0, x1 = d["preY_mm"],  d["postY_mm"]
        y0, y1 = d["preZ_mm"],  d["postZ_mm"]

    for pt, (name, color, alpha) in PTYPE.items():
        pm = d["ptype"] == pt
        if pm.sum() == 0:
            continue
        segs = np.stack([
            np.stack([x0[pm], y0[pm]], axis=1),
            np.stack([x1[pm], y1[pm]], axis=1)
        ], axis=1)
        lw = 1.0 if pt in (1,2,3) else 0.8
        lc = LineCollection(segs, colors=color, alpha=alpha,
                            linewidths=lw, zorder=2)
        ax.add_collection(lc)

    # ── Legend ────────────────────────────────────────────────────────────────
    handles = []
    for pt, (name, color, alpha) in PTYPE.items():
        if (d["ptype"] == pt).sum() > 0:
            handles.append(mpatches.Patch(color=color, alpha=min(alpha+0.2, 1.0),
                                          label=name))
    ax.legend(handles=handles, loc="upper left", fontsize=7,
              facecolor="#111122", edgecolor="#334455",
              labelcolor="white", framealpha=0.85)

    # ── Step count info ───────────────────────────────────────────────────────
    n_phonons = ((d["ptype"] == 1) | (d["ptype"] == 2) | (d["ptype"] == 3)).sum()
    ax.text(0.98, 0.02,
            f"phonon steps: {n_phonons:,}",
            transform=ax.transAxes, ha="right", va="bottom",
            color="#aaaacc", fontsize=7)

    # ── Axes ──────────────────────────────────────────────────────────────────
    xlabel = "X (mm)" if view == "XZ" else "Y (mm)"
    ax.set_xlabel(xlabel, color="white", fontsize=9)
    ax.set_ylabel("Z (mm)", color="white", fontsize=9)
    ax.tick_params(colors="white", labelsize=8)
    for spine in ax.spines.values():
        spine.set_edgecolor("#334455")

    ax.set_xlim(-hx, hx)
    ax.set_ylim(-SI_HALF_Z*1.08, SIO2_TOP_Z + 0.015)

    event_id = int(data["event"][0]) if len(data["event"]) else 0
    ax.set_title(f"t ≤ {t_max_ns:.3f} ns  |  event {event_id}",
                 color="white", fontsize=10, pad=6)

    fig.tight_layout()
    rgb = fig_to_rgb(fig)
    plt.close(fig)
    return rgb

def main():
    parser = argparse.ArgumentParser(description="Animate phonon propagation")
    parser.add_argument("root_file", nargs="?", default="phonon_steps.root")
    parser.add_argument("--event",  type=int,   default=0,
                        help="Event number to animate (default: 0)")
    parser.add_argument("--fps",    type=float, default=12,
                        help="Frames per second (default: 12)")
    parser.add_argument("--frames", type=int,   default=80,
                        help="Number of animation frames (default: 80)")
    parser.add_argument("--out",    default="phonons.gif",
                        help="Output file: .gif or .mp4 (default: phonons.gif)")
    parser.add_argument("--view",   default="XZ", choices=["XZ","YZ"],
                        help="Projection plane (default: XZ)")
    parser.add_argument("--tmax",   type=float, default=None,
                        help="Override max time in ns (default: auto)")
    args = parser.parse_args()

    path = Path(args.root_file)
    if not path.exists():
        print(f"ERROR: {path} not found.", file=sys.stderr)
        sys.exit(1)

    print(f"Loading event {args.event} from {path} ...")
    data = load_event(str(path), args.event)
    n_steps = len(data["ptype"])
    print(f"  {n_steps} steps loaded")
    if n_steps == 0:
        print("No steps found for this event.", file=sys.stderr)
        sys.exit(1)

    t_min = float(data["preT_ns"].min())
    t_max = float(data["postT_ns"].max())
    if args.tmax is not None:
        t_max = args.tmax
    print(f"  Time range: {t_min:.4f} – {t_max:.3f} ns")

    # Log-spaced times give good coverage of both fast (proton) and slow
    # (phonon) timescales
    t_log = np.logspace(np.log10(max(t_min, 1e-5)), np.log10(t_max),
                        args.frames * 2 // 3)
    t_lin = np.linspace(t_min, t_max, args.frames // 3)
    times = np.unique(np.sort(np.concatenate([t_log, t_lin])))[:args.frames]

    print(f"  Rendering {len(times)} frames ({args.view} view) ...")
    frames = []
    for i, t in enumerate(times):
        if i % 10 == 0:
            print(f"    frame {i+1}/{len(times)}  t={t:.4f} ns")
        frames.append(make_frame(data, t, view=args.view))

    # Hold last frame for 2 seconds
    for _ in range(int(args.fps * 2)):
        frames.append(frames[-1])

    out = Path(args.out)
    print(f"  Writing {out} ({len(frames)} frames @ {args.fps} fps) ...")
    if out.suffix.lower() == ".gif":
        imageio.mimsave(str(out), frames, fps=args.fps, loop=0)
    else:
        imageio.mimsave(str(out), frames, fps=args.fps,
                        macro_block_size=None,
                        ffmpeg_params=["-crf","18","-pix_fmt","yuv420p"])

    print(f"Done → {out}")

if __name__ == "__main__":
    main()
