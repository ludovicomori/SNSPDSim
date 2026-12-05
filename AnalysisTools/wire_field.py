#!/usr/bin/env python3
"""Phonon energy injected into the WSi wire, and a linear proxy for the hotspot.

Step (a) of docs/state.md §0: analysis only, on an existing run, no simulation
change. Main product: the injections and their BINNED incident flux
(flux_map / plot_flux_maps / flux_frames / animate_flux) -- energy per bin of
length (or area) and time, no model. The proxy field below is SET ASIDE
(2026-10-13, the user is not convinced by the diffusion kernel); kept, unused.

INJECTIONS  one row per phonon absorbed by the wire -- when, where, and the
            INCIDENT energy it carried (hits-file "Start Energy": phonons keep
            their energy in flight). Not the KaplanQP EDep. This table is meant
            to be the source term handed to a hotspot model (Vodolazov).
            Sorted by (run, event, t). write_injections() / the CLI
              python wire_field.py --write-injections RUN_OR_SCAN [...]
            save it as <run>/injections.parquet (run_sim.sh does this after
            every run with --plots). Not applied: interface transmission eta.
            Missing: phonons below 2Delta (the electrode never records them)
            and the direction of incidence (not in the hits file).

PROXY FIELD (set aside) eps(x, y, t), excess energy density in the film [eV/nm^3], from the
            linearised, thermalised limit of a two-temperature model: injected
            energy spreads by 2-D diffusion (D) and leaks out with one time
            constant (tau). Each injection i contributes

              E_i (1-chi) exp(-(t-t_i)/tau) exp(-r^2 / 2s^2) / (2 pi s^2 d),
              s^2 = s0^2 + 2 D (t - t_i)

            i.e. the Green's function of  d(eps)/dt = D lap(eps) - eps/tau + S.
            It is a SCREENING tool: it has no superconducting non-linearity, no
            non-thermal distributions, and no strip edges (diffusion spills into
            the gaps, which are masked out; within tau ~ 100 ps the spread is
            ~ 100 nm against a 1 um strip). See docs/state.md §0.

            E_L(x, y, t): eps integrated over a cylinder of diameter L through
            the film -- "energy inside one hotspot-sized volume" -- the number
            to compare with a threshold energy E_th.

CAVEATS
  * Weights: Track Weight is a statistical weight. eps is an EXPECTATION, not a
    single-event field (a weight-3.33 phonon is not 3.33 phonons at one spot).
  * Absorption per incidence = filmAbsorption x the KaplanQP pair-breaking
    probability 1 - exp(-4 d / l(E)) (G4CMPKaplanQP); only absorbed phonons
    >= 2Delta appear in the hits file. Unabsorbed phonons are reflected and
    tracked further. chi (escape fraction) is applied on top in the proxy.
  * Phonons the wire bounces back (below 2Delta, or passing untouched) are not
    in the hits file and so are not injected.
  * The run's time cut (10 ns for the reference run) ends the picture.

Units inside: nm, ps, eV.
"""
import argparse
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import prompt_phonons as pp

# ── Meander geometry (RISQTutorialDetectorConstruction.cc:549-558), 4.7 nm device ──
N_STRIPS = 31
STRIP_PITCH_NM = 4000.
STRIP_WIDTH_NM = 1000.
STRIP_HALF_LEN_NM = 495e3          # strips run along x, |x| < 0.495 mm (0.99 mm strips)
FILM_D_NM = 4.7


def strip_centre_nm(i):
    """y centre of strip i (0..30)."""
    return -N_STRIPS * STRIP_PITCH_NM / 2. + (i + 0.5) * STRIP_PITCH_NM


def strip_index(y_nm):
    return np.round((y_nm + N_STRIPS * STRIP_PITCH_NM / 2.) / STRIP_PITCH_NM - 0.5).astype(int)


def on_strip(x_nm, y_nm):
    """True where (x, y) lies on WSi film."""
    i = np.clip(strip_index(y_nm), 0, N_STRIPS - 1)
    return (np.abs(y_nm - strip_centre_nm(i)) <= STRIP_WIDTH_NM / 2.) & \
           (np.abs(x_nm) <= STRIP_HALF_LEN_NM)


# ── Injections ───────────────────────────────────────────────────────────────

def injections(run, exclude_reemission=True, max_time_ns=None):
    """One row per phonon absorbed by the wire, with its INCIDENT energy.

    exclude_reemission drops phonons the film itself re-emitted and then
    re-absorbed: a hotspot model handles escape from the film once, so counting
    them again would double-count. Columns: t_ps, x_nm, y_nm, E_eV (incident,
    unweighted), weight, wE_eV (= E_eV * weight), strip, y_local_nm (from the
    strip centre), face, class, mode (polarisation), run, event.
    """
    df = pp.load(run, max_time_ns)
    if exclude_reemission:
        df = df[df["class"] != "film re-emission"]
    out = pd.DataFrame({
        "run": df.run.to_numpy(),
        "event": df.event.to_numpy(),
        "t_ps": df.hit_t_ns.to_numpy() * 1e3,
        "x_nm": df.hit_x_mm.to_numpy() * 1e6,
        "y_nm": df.hit_y_mm.to_numpy() * 1e6,
        "E_eV": df.birth_E_meV.to_numpy() * 1e-3,
        "weight": df.weight.to_numpy(),
        "class": df["class"].to_numpy(),
        "mode": df["mode"].to_numpy(),
        "face": np.where(np.isclose(df.hit_z_mm, pp.Z_WIRE_BOTTOM, rtol=0., atol=5e-7),
                         "underside", "top/edge"),
    })
    out["wE_eV"] = out.E_eV * out.weight
    out["strip"] = strip_index(out.y_nm)
    out["y_local_nm"] = out.y_nm - strip_centre_nm(out.strip)
    return out.sort_values(["run", "event", "t_ps"], kind="stable").reset_index(drop=True)


INJECTION_COLUMNS = ["run", "event", "t_ps", "x_nm", "y_nm", "strip", "y_local_nm",
                     "face", "E_eV", "weight", "mode", "class"]

INJECTION_NOTE = ("incident energy at the WSi film, pre-interface-transmission (eta not "
                  "applied); only phonons >= 2Delta are recorded by the electrode - "
                  "sub-gap phonons are missing; weights are statistical (expectation values)")


def _git_state():
    repo = Path(__file__).resolve().parent.parent
    try:
        head = subprocess.run(["git", "-C", str(repo), "rev-parse", "HEAD"],
                              capture_output=True, text=True, check=True).stdout.strip()
        dirty = bool(subprocess.run(["git", "-C", str(repo), "status", "--porcelain"],
                                    capture_output=True, text=True, check=True).stdout.strip())
    except (OSError, subprocess.CalledProcessError):
        return "unknown", "unknown"
    return head, str(dirty)


def write_injections(run, out=None, max_time_ns=None):
    """Write one run's injection list to Parquet; returns the output path."""
    import pyarrow as pa
    import pyarrow.parquet as pq

    run = Path(run)
    inj = injections(run, exclude_reemission=True, max_time_ns=max_time_ns)
    table = pa.Table.from_pandas(inj[INJECTION_COLUMNS], preserve_index=False)
    head, dirty = _git_state()
    meta = {
        "source_run": str(run.absolute()),
        "git_commit": head,
        "git_dirty": dirty,
        "exclude_reemission": "True",
        "max_time_ns": str(max_time_ns),
        "units": "t_ps: ps; x_nm, y_nm, y_local_nm: nm; E_eV: eV",
        "note": INJECTION_NOTE,
    }
    table = table.replace_schema_metadata(
        {**(table.schema.metadata or {}), **{k.encode(): v.encode() for k, v in meta.items()}})
    out = Path(out) if out else run / "injections.parquet"
    pq.write_table(table, out)
    return out


# ── Incident flux, binned (no model) ─────────────────────────────────────────

def flux_map(inj, strip, x_range_um=(-15., 15.), dx_um=0.25, t_edges_ps=None):
    """Incident phonon energy flux along one strip: x along the strip vs time.

    Each injection's weighted incident energy is dropped into its (x, t) bin and
    divided by the bin size, giving eV / (um * ps) -- energy per unit length of
    strip (whole 1.5 um width) per unit time. The bins ARE the window; there is
    no model. Returns (flux[nt, nx], x_edges_um, t_edges_ps).
    """
    if t_edges_ps is None:
        t_edges_ps = np.geomspace(30., 1e4, 51)
    x_edges = np.arange(x_range_um[0], x_range_um[1] + 1e-9, dx_um)
    sel = inj[inj.strip == strip]
    H, _, _ = np.histogram2d(sel.t_ps, sel.x_nm * 1e-3, bins=[t_edges_ps, x_edges],
                             weights=sel.wE_eV)
    flux = H / np.diff(t_edges_ps)[:, None] / dx_um
    return flux, x_edges, np.asarray(t_edges_ps)


def plot_flux_maps(inj, strips=(14,15,16), x_range_um=(-15., 15.), dx_um=0.25,
                   t_edges_ps=None, heavy_weight=100.):
    """One flux map per strip, shared log colour scale. Injections with weight
    >= heavy_weight are circled: they are single statistical packets, not a
    physical density (Luke x1000, oxide recombination x86.7)."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    maps = [flux_map(inj, s, x_range_um, dx_um, t_edges_ps) for s in strips]
    vmax = max(m[0].max() for m in maps) or 1.
    norm = LogNorm(vmin=vmax * 1e-4, vmax=vmax)
    fig, axes = plt.subplots(1, len(strips), figsize=(4.2 * len(strips), 5.5),
                             sharey=True, squeeze=False)
    for ax, s, (F, xe, te) in zip(axes[0], strips, maps):
        pcm = ax.pcolormesh(xe, te, np.ma.masked_equal(F, 0.), norm=norm, shading="flat")
        h = inj[(inj.strip == s) & (inj.weight >= heavy_weight) &
                (inj.x_nm * 1e-3 >= xe[0]) & (inj.x_nm * 1e-3 <= xe[-1])]
        ax.scatter(h.x_nm * 1e-3, h.t_ps, s=30, facecolors="none", edgecolors="r",
                   linewidths=0.8)
        ax.set_yscale("log")
        ax.set_title(f"strip {s}" + (" (beam)" if s == 15 else ""), fontsize=11)
        ax.set_xlabel("x along strip [µm]")
    axes[0][0].set_ylabel("Time of arrival [ps]")
    fig.colorbar(pcm, ax=axes[0].tolist(), label="incident flux [eV / (µm·ps)]")
    return fig


def flux_frames(inj, centre_nm=(0., 1875.), half_window_um=10., dx_um=0.25,
                t_edges_ps=None):
    """Same idea in the plane: for each time bin, the incident energy that
    arrived in it, binned in (x, y) and divided by bin area and duration
    [eV / (um^2 * ps)]. For an animation of 'where is energy arriving now'."""
    if t_edges_ps is None:
        t_edges_ps = np.geomspace(30., 1e4, 41)
    cx, cy = centre_nm[0] * 1e-3, centre_nm[1] * 1e-3
    xe = np.arange(cx - half_window_um, cx + half_window_um + 1e-9, dx_um)
    ye = np.arange(cy - half_window_um, cy + half_window_um + 1e-9, dx_um)
    H = np.histogramdd(np.c_[inj.t_ps, inj.y_nm * 1e-3, inj.x_nm * 1e-3],
                       bins=[t_edges_ps, ye, xe], weights=inj.wE_eV)[0]
    flux = H / np.diff(t_edges_ps)[:, None, None] / dx_um**2
    return flux, xe, ye, np.asarray(t_edges_ps)


def animate_flux(inj, out, fps=6, **kw):
    """GIF of flux_frames: where incident energy arrives, per time bin, in the
    plane around the impact. Gaps between strips grey; log colour."""
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.colors import LogNorm
    flux, xe, ye, te = flux_frames(inj, **kw)
    xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
    film = on_strip(*(np.meshgrid(xc * 1e3, yc * 1e3)))
    vmax = flux.max() or 1.
    norm = LogNorm(vmin=vmax * 1e-4, vmax=vmax)
    cmap = matplotlib.colormaps["magma"].copy()
    cmap.set_bad("0.85")
    fig = plt.figure(figsize=(7.2, 6))
    ax = fig.add_axes([0.14, 0.13, 0.62, 0.78])
    cax = fig.add_axes([0.79, 0.13, 0.03, 0.78])
    fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                 label="incident flux [eV / (µm²·ps)]")

    def frame(f):
        ax.clear()
        img = np.where(film, np.where(flux[f] > 0, flux[f], norm.vmin * 0.5), np.nan)
        ax.imshow(np.ma.masked_invalid(img), origin="lower", extent=[xe[0], xe[-1], ye[0], ye[-1]],
                  cmap=cmap, norm=norm, interpolation="nearest")
        ax.set_xlabel("x [µm]"); ax.set_ylabel("y [µm]")
        ax.set_title(f"arrivals in {te[f]:.0f}-{te[f+1]:.0f} ps", fontsize=10)
        return []

    FuncAnimation(fig, frame, frames=flux.shape[0]).save(out, writer=PillowWriter(fps=fps))
    plt.close(fig)
    return out


# ── Proxy field ──────────────────────────────────────────────────────────────

def evolve(inj, centre_nm=(0., 0.), half_window_nm=15000., dx_nm=40.,
           D_nm2_ps=60., tau_ps=100., chi=0., frame_t_ps=None, dt_ps=None,
           t_end_ps=None):
    """Advance eps on a square grid around centre_nm and snapshot it.

    Done in Fourier space, where diffusion + loss is a per-mode multiplication:
    eps_k(t+h) = eps_k(t) exp(-h (1/tau + 4 pi^2 D k^2)), plus the injections of
    each interval (dropped into their pixel at the end of the interval, so the
    timing error is <= dt_ps; default tau/20). The initial spot is one pixel
    (s0 ~ dx). The grid is periodic: keep half_window well beyond sqrt(D tau).

    D_nm2_ps 60 = 0.6 cm^2/s (WSi, Vodolazov 2017 / Zhang 2016). tau_ps is the
    single loss time standing in for escape + e-ph exchange (~20-200 ps).
    Returns a dict: eps (n_frames, N, N) [eV/nm^3], t_ps, x_nm, y_nm, mask.
    """
    n = int(round(2 * half_window_nm / dx_nm))
    x = centre_nm[0] + (np.arange(n) - n / 2 + 0.5) * dx_nm
    y = centre_nm[1] + (np.arange(n) - n / 2 + 0.5) * dx_nm
    X, Y = np.meshgrid(x, y)                       # eps[iy, ix]
    mask = on_strip(X, Y)

    if t_end_ps is None:
        t_end_ps = float(inj.t_ps.max()) if len(inj) else 1.
    if frame_t_ps is None:                         # log-spaced from first arrival
        t0 = max(1., 0.8 * float(inj.t_ps.min())) if len(inj) else 1.
        frame_t_ps = np.geomspace(t0, t_end_ps, 80)
    frame_t_ps = np.sort(np.asarray(frame_t_ps, float))
    dt_ps = dt_ps or tau_ps / 20.

    inside = ((np.abs(inj.x_nm - centre_nm[0]) < half_window_nm) &
              (np.abs(inj.y_nm - centre_nm[1]) < half_window_nm))
    sel = inj[inside]
    ix = np.clip(((sel.x_nm - x[0]) / dx_nm + 0.5).astype(int), 0, n - 1).to_numpy()
    iy = np.clip(((sel.y_nm - y[0]) / dx_nm + 0.5).astype(int), 0, n - 1).to_numpy()
    q = (sel.wE_eV * (1. - chi)).to_numpy() / (dx_nm**2 * FILM_D_NM)   # eV/nm^3
    ts = sel.t_ps.to_numpy()

    kx = np.fft.rfftfreq(n, d=dx_nm)
    ky = np.fft.fftfreq(n, d=dx_nm)
    rate = 1. / tau_ps + D_nm2_ps * (2 * np.pi)**2 * (ky[:, None]**2 + kx[None, :]**2)

    edges = np.unique(np.concatenate([np.arange(0., t_end_ps, dt_ps), frame_t_ps,
                                      [t_end_ps]]))
    F = np.zeros((n, kx.size), complex)
    frames, j, k = [], 0, 0
    order = np.argsort(ts, kind="stable")
    ts, ix, iy, q = ts[order], ix[order], iy[order], q[order]
    for a, b in zip(edges[:-1], edges[1:]):
        F *= np.exp(-(b - a) * rate)
        k2 = np.searchsorted(ts, b, side="right")
        if k2 > k:
            H = np.zeros((n, n))
            np.add.at(H, (iy[k:k2], ix[k:k2]), q[k:k2])
            F += np.fft.rfft2(H)
            k = k2
        while j < frame_t_ps.size and np.isclose(b, frame_t_ps[j]):
            frames.append(np.fft.irfft2(F, s=(n, n)).astype(np.float32))
            j += 1
    eps = np.array(frames)
    eps[eps < 0] = 0.                               # FFT round-off
    return dict(eps=eps, t_ps=frame_t_ps[:len(frames)], x_nm=x, y_nm=y, mask=mask,
                dx_nm=dx_nm, D_nm2_ps=D_nm2_ps, tau_ps=tau_ps, chi=chi,
                n_injected=int(inside.sum()), E_injected_eV=float(sel.wE_eV.sum()))


def energy_in_disc(res, L_nm=100.):
    """E_L: eps summed over a cylinder of diameter L through the film [eV]."""
    n = res["eps"].shape[-1]
    dx = res["dx_nm"]
    r = (np.arange(n) - n // 2) * dx
    R2 = r[:, None]**2 + r[None, :]**2
    disc = np.fft.ifftshift((R2 <= (L_nm / 2)**2).astype(float)) * dx**2 * FILM_D_NM
    Kd = np.fft.rfft2(disc)
    return np.array([np.fft.irfft2(np.fft.rfft2(e) * Kd, s=(n, n)).astype(np.float32)
                     for e in res["eps"]])


def summary(res, E_L, E_th_eV=(0.1, 0.3, 1.0)):
    """Per frame: max eps and max E_L on the film, and the area above each E_th."""
    m = res["mask"]
    rows = []
    for t, e, el in zip(res["t_ps"], res["eps"], E_L):
        row = dict(t_ps=t, eps_max=e[m].max(), E_L_max=el[m].max())
        for th in E_th_eV:
            row[f"area_um2_above_{th:g}eV"] = (el[m] >= th).sum() * res["dx_nm"]**2 * 1e-6
        rows.append(row)
    return pd.DataFrame(rows)


# ── Plots ────────────────────────────────────────────────────────────────────

def plot_max_vs_time(summ, E_th_eV=(0.1, 0.3, 1.0), ax=None, label=None):
    """Largest energy inside any hotspot-sized cylinder, against time."""
    import matplotlib.pyplot as plt
    if ax is None:
        _, ax = plt.subplots(figsize=(8, 5))
    ax.plot(summ.t_ps, summ.E_L_max, lw=1.6, label=label)
    for th in E_th_eV:
        ax.axhline(th, ls="--", lw=0.8, color="0.4")
        ax.text(1.0, th, f" {th:g} eV", va="center", ha="left", fontsize=8,
                transform=ax.get_yaxis_transform())
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Time [ps]")
    ax.set_ylabel(r"max over the wire of $E_L$ [eV]")
    return ax


def plot_waterfall(res, E_L, strip=15, across="centre", ax=None, xlim_um=None):
    """E_L along one strip (x) against log time. across: 'centre' or 'edge'."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    if ax is None:
        _, ax = plt.subplots(figsize=(9, 5))
    yc = strip_centre_nm(strip)
    yrow = yc if across == "centre" else yc + STRIP_WIDTH_NM / 2. - res["dx_nm"]
    iy = int(np.argmin(np.abs(res["y_nm"] - yrow)))
    Z = E_L[:, iy, :]
    vmax = max(Z.max(), 1e-6)
    pcm = ax.pcolormesh(res["x_nm"] * 1e-3, res["t_ps"], Z,
                        norm=LogNorm(vmin=vmax * 1e-4, vmax=vmax), shading="auto")
    ax.set_yscale("log")
    ax.set_xlabel("Position along strip x [µm]")
    ax.set_ylabel("Time [ps]")
    ax.set_title(f"strip {strip}, {across}", fontsize=10)
    if xlim_um:
        ax.set_xlim(*xlim_um)
    plt.colorbar(pcm, ax=ax, label=r"$E_L$ [eV]")
    return ax


def animate(res, E_L, out, E_th_eV=(0.1, 0.3, 1.0), half_view_nm=10000., fps=8):
    """GIF of E_L on the film around the impact, log colour, E_th contours."""
    import matplotlib
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter
    from matplotlib.colors import LogNorm

    x, y, m = res["x_nm"], res["y_nm"], res["mask"]
    cx, cy = x.mean(), y.mean()
    sx = np.abs(x - cx) <= half_view_nm
    sy = np.abs(y - cy) <= half_view_nm
    vmax = max(E_L[:, m].max(), 1e-6)
    norm = LogNorm(vmin=vmax * 1e-5, vmax=vmax)
    cmap = matplotlib.colormaps["magma"].copy()
    cmap.set_bad("0.85")                            # gaps between strips

    fig = plt.figure(figsize=(7.2, 6))
    ax = fig.add_axes([0.14, 0.13, 0.62, 0.78])
    cax = fig.add_axes([0.79, 0.13, 0.03, 0.78])
    fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax,
                 label=r"$E_L$ [eV]")
    ext = [x[sx][0] * 1e-3, x[sx][-1] * 1e-3, y[sy][0] * 1e-3, y[sy][-1] * 1e-3]

    def frame(f):
        ax.clear()
        Z = np.ma.masked_where(~m, E_L[f])[np.ix_(sy, sx)]
        ax.imshow(Z.clip(min=norm.vmin), origin="lower", extent=ext, cmap=cmap,
                  norm=norm, interpolation="nearest")
        ax.contour(x[sx] * 1e-3, y[sy] * 1e-3, Z.filled(0.), levels=sorted(E_th_eV),
                   colors=["#2a78d6", "#1baf7a", "#e87ba4"][:len(E_th_eV)],
                   linewidths=0.9)
        ax.set_xlabel("x [µm]"); ax.set_ylabel("y [µm]")
        ax.set_title(f"t = {res['t_ps'][f]:.3g} ps   max E_L = "
                     f"{E_L[f][m].max():.3g} eV", fontsize=10)
        return []

    anim = FuncAnimation(fig, frame, frames=len(res["t_ps"]), blit=False)
    anim.save(out, writer=PillowWriter(fps=fps))
    plt.close(fig)
    return out


def main():
    from threshold_time import resolve

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write-injections", nargs="+", metavar="RUN", required=True,
                    help="run directories, scan directories or tags")
    ap.add_argument("--out", help="output directory (default: each run directory)")
    ap.add_argument("--max-time-ns", type=float)
    args = ap.parse_args()
    for arg in args.write_injections:
        # A run directory given explicitly is used as is: resolve() only returns runs that
        # run_is_complete() accepts, which needs config/efficiency.txt, written only by
        # run_sim.sh --plots. Without this, a run made without --plots was skipped silently.
        p = Path(arg)
        runs = [p] if (p / "config").is_dir() and (p / "RISQTutorial_hits.txt").is_file() else resolve(arg)
        if not runs:
            print(f"wire_field.py: WARNING: nothing to do for {arg!r} (no complete run found)", file=sys.stderr)
        for run in runs:
            dest = Path(args.out) / f"{run.name}_injections.parquet" if args.out else None
            print(write_injections(run, dest, args.max_time_ns))


if __name__ == "__main__":
    main()
