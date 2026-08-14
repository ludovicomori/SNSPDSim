#!/usr/bin/env python3
"""
make_animation.py
─────────────────
Converts Geant4 SVG/PNG frames from vis_frames_* directories into MP4
and copies the result to the Windows Desktop.

Usage:
    python make_animation.py                          # auto-detect frames dir
    python make_animation.py vis_frames_close         # specific dir
    python make_animation.py vis_frames_close --fps 8
    python make_animation.py vis_frames_long  --fps 5 --out phonons_long.mp4

Requirements:
    pip install cairosvg pillow          # for SVG→PNG conversion
    ffmpeg                               # for stitching (sudo apt install ffmpeg)
"""

import argparse
import glob
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


# ── Windows Desktop path via WSL ──────────────────────────────────────────────
def find_windows_desktop():
    """Find the Windows Desktop accessible from WSL."""
    # Try common WSL paths to Windows user Desktop
    candidates = []

    # Method 1: parse /etc/hosts or use wslpath
    try:
        result = subprocess.run(
            ["wslpath", "-u", "$(wslvar USERPROFILE)"],
            capture_output=True, text=True, shell=False
        )
        if result.returncode == 0:
            p = Path(result.stdout.strip()) / "Desktop"
            if p.exists():
                candidates.append(p)
    except Exception:
        pass

    # Method 2: /mnt/c/Users/<username>/Desktop
    mnt_c_users = Path("/mnt/c/Users")
    if mnt_c_users.exists():
        for user_dir in sorted(mnt_c_users.iterdir()):
            desktop = user_dir / "Desktop"
            if desktop.exists() and user_dir.name not in ("Public", "Default", "All Users"):
                candidates.append(desktop)

    # Method 3: check USERPROFILE env
    userprofile = os.environ.get("USERPROFILE", "")
    if userprofile:
        p = Path(userprofile.replace("\\", "/")) / "Desktop"
        if p.exists():
            candidates.append(p)

    # Pick the first valid one
    for c in candidates:
        if c.exists() and os.access(c, os.W_OK):
            return c

    return None


# ── SVG → PNG conversion ──────────────────────────────────────────────────────
def svg_to_png(svg_path: Path, png_path: Path, width: int = 1280) -> bool:
    """Convert a single SVG to PNG. Tries cairosvg, then inkscape, then rsvg."""

    # cairosvg (Python, fastest)
    try:
        import cairosvg
        cairosvg.svg2png(url=str(svg_path),
                         write_to=str(png_path),
                         output_width=width)
        return True
    except ImportError:
        pass
    except Exception as e:
        print(f"  cairosvg failed on {svg_path.name}: {e}", file=sys.stderr)

    # rsvg-convert
    try:
        r = subprocess.run(
            ["rsvg-convert", "-w", str(width), str(svg_path), "-o", str(png_path)],
            capture_output=True)
        if r.returncode == 0:
            return True
    except FileNotFoundError:
        pass

    # inkscape (>=1.0 CLI)
    try:
        r = subprocess.run(
            ["inkscape", str(svg_path),
             f"--export-filename={png_path}",
             f"-w", str(width)],
            capture_output=True)
        if r.returncode == 0:
            return True
    except FileNotFoundError:
        pass

    # ImageMagick convert (slowest but usually available)
    try:
        r = subprocess.run(
            ["convert", "-density", "150",
             "-background", "#0d0d20",
             "-flatten", str(svg_path), str(png_path)],
            capture_output=True)
        if r.returncode == 0:
            return True
    except FileNotFoundError:
        pass

    return False


# ── Collect and sort frames ───────────────────────────────────────────────────
def collect_frames(frames_dir: Path):
    """Return sorted list of (index, path) for all SVG and PNG frames."""
    frames = []

    # Geant4 exports as frame_NNNN_0000.svg — normalise to anim_NNNN.{svg,png}
    patterns = [
        ("*.svg", r"frame_(\d+)_\d+\.svg"),
        ("*.svg", r"anim_(\d+)\.svg"),
        ("*.png", r"anim_(\d+)\.png"),
        ("*.png", r"frame_(\d+)\.png"),
        ("*.jpeg", r"frame_(\d+)\.jpeg"),
        ("*.jpg",  r"frame_(\d+)\.jpg"),
    ]

    seen = set()
    for glob_pat, regex in patterns:
        for p in sorted(frames_dir.glob(glob_pat)):
            m = re.search(regex, p.name)
            if m and p not in seen:
                frames.append((int(m.group(1)), p))
                seen.add(p)

    frames.sort(key=lambda x: x[0])
    return frames


# ── Main ──────────────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="Convert Geant4 vis frames to MP4 and copy to Windows Desktop")
    parser.add_argument("frames_dir", nargs="?", default=None,
                        help="Directory containing frame_*.svg or anim_*.png "
                             "(default: auto-detect vis_frames_* in cwd)")
    parser.add_argument("--fps",    type=float, default=8,
                        help="Frames per second in output video (default: 8)")
    parser.add_argument("--out",    default=None,
                        help="Output MP4 filename (default: <frames_dir>.mp4)")
    parser.add_argument("--width",  type=int, default=1280,
                        help="Width in pixels for SVG→PNG conversion (default: 1280)")
    parser.add_argument("--no-desktop", action="store_true",
                        help="Skip copying to Windows Desktop")
    args = parser.parse_args()

    # ── Find frames directory ─────────────────────────────────────────────────
    if args.frames_dir:
        frames_dir = Path(args.frames_dir)
    else:
        # Auto-detect: prefer vis_frames_close, then vis_frames_long, then vis_frames
        for candidate in ["vis_frames_close", "vis_frames_long", "vis_frames"]:
            p = Path(candidate)
            if p.is_dir() and any(p.iterdir()):
                frames_dir = p
                print(f"Auto-detected frames directory: {frames_dir}")
                break
        else:
            print("ERROR: No frames directory found. Pass one as argument.",
                  file=sys.stderr)
            sys.exit(1)

    if not frames_dir.is_dir():
        print(f"ERROR: {frames_dir} is not a directory.", file=sys.stderr)
        sys.exit(1)

    # ── Output filename ───────────────────────────────────────────────────────
    out_mp4 = Path(args.out) if args.out else Path(f"{frames_dir.name}.mp4")

    # ── Collect frames ────────────────────────────────────────────────────────
    frames = collect_frames(frames_dir)
    if not frames:
        print(f"ERROR: No frames found in {frames_dir}", file=sys.stderr)
        sys.exit(1)
    print(f"Found {len(frames)} frames in {frames_dir}/")

    # ── Convert SVGs to PNG if needed ─────────────────────────────────────────
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir)
        png_paths = []
        need_convert = any(p.suffix.lower() == ".svg" for _, p in frames)

        if need_convert:
            print(f"Converting SVGs to PNG (width={args.width}px) ...")
            try:
                import cairosvg
                print("  Using cairosvg")
            except ImportError:
                print("  cairosvg not found — trying rsvg-convert / inkscape / convert")

        for i, (idx, src) in enumerate(frames):
            if src.suffix.lower() in (".png", ".jpeg", ".jpg"):
                png_paths.append(src)
            else:
                dst = tmp / f"frame_{i:04d}.png"
                print(f"  [{i+1}/{len(frames)}] {src.name} → {dst.name}")
                ok = svg_to_png(src, dst, width=args.width)
                if not ok:
                    print(f"  WARNING: Could not convert {src.name} — skipping",
                          file=sys.stderr)
                    continue
                png_paths.append(dst)

        if not png_paths:
            print("ERROR: No PNG frames to encode.", file=sys.stderr)
            sys.exit(1)

        # Create a sequential symlink/copy set for ffmpeg
        ffmpeg_dir = tmp / "ffmpeg_in"
        ffmpeg_dir.mkdir()
        for i, src in enumerate(png_paths):
            dst = ffmpeg_dir / f"frame_{i:04d}.png"
            if src.parent == ffmpeg_dir:
                pass
            else:
                try:
                    dst.symlink_to(src.resolve())
                except Exception:
                    shutil.copy2(src, dst)

        # ── Encode MP4 ────────────────────────────────────────────────────────
        print(f"\nEncoding {out_mp4} @ {args.fps} fps ...")
        ffmpeg_cmd = [
            "ffmpeg", "-y",
            "-framerate", str(args.fps),
            "-i", str(ffmpeg_dir / "frame_%04d.png"),
            "-c:v", "libx264",
            "-pix_fmt", "yuv420p",
            "-crf", "18",
            "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2",  # ensure even dimensions
            str(out_mp4)
        ]
        result = subprocess.run(ffmpeg_cmd, capture_output=True, text=True)
        if result.returncode != 0:
            print("ERROR: ffmpeg failed:", file=sys.stderr)
            print(result.stderr[-2000:], file=sys.stderr)
            sys.exit(1)

        size_mb = out_mp4.stat().st_size / 1e6
        print(f"Done → {out_mp4}  ({size_mb:.1f} MB, "
              f"{len(png_paths)} frames @ {args.fps} fps)")

    # ── Copy to Windows Desktop ───────────────────────────────────────────────
    if not args.no_desktop:
        desktop = find_windows_desktop()
        if desktop:
            dst = desktop / out_mp4.name
            shutil.copy2(out_mp4, dst)
            print(f"Copied to Desktop → {dst}")
        else:
            print("WARNING: Could not find Windows Desktop. "
                  "Copy manually from: " + str(out_mp4.resolve()))
            print("  Try:  cp " + str(out_mp4) +
                  " /mnt/c/Users/<YourName>/Desktop/")


if __name__ == "__main__":
    main()
