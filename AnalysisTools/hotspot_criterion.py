#!/usr/bin/env python3
"""Fire / no-fire for the WSi SMSPD from the injections table: uniform heating.

A first, deliberately crude criterion to iterate on (docs/state.md §0). Config
and calls live in hotspot_criterion.ipynb; this module holds the logic.

SOURCE      <run>/injections.parquet (wire_field.write_injections): incident
            phonon energy x weight, position, time, one row per phonon the wire
            absorbed. Upper bound (filmAbsorption 1, eta not applied).

RELAXATION  wire_field.evolve() / energy_in_disc(), reused as they are: linear
            Green's function of  du/dt = D lap(u) - u/tau + (1-chi) S.  D = 0 is
            pure exponential decay at the injection pixel (no spreading); the
            diffusion kernel itself was set aside on 2026-10-13, so it is a knob.

CRITERION   The wire fires where the excess electron energy density, averaged
            over one hotspot-sized cylinder (diameter L, film thickness d),
            exceeds
                u* = integral_{T_op}^{T*} C_e(T) dT ,     I_sw(T*) = I_b,
                I_sw(T) = I_sw(0) (1 - (T/Tc)^2)^(3/2).
            C_e is the normal-state  gamma T,  gamma = (2 pi^2/3) N0 kB^2  (N0 per
            spin, Vodolazov convention), or the BCS superconducting C_es (Delta(T)
            from the tanh interpolation). The criterion assumes the cross-section
            is heated uniformly; uniformity() checks that at the peak.
            Not included: the film's own phonon heat capacity (C_ph/C_e(Tc) is
            1/5.65 in theory, 1/1.4 measured -- would raise u*), any kinetics,
            current crowding or vortex entry.

MAX OVER THE WIRE  evolve() snapshots full frames, and catching a tau = 10 ps
            peak needs frames every ~tau/4 over 10 ns, so the field is evolved in
            small windows (default +-1.5 um, covering the full strip width) around
            the K hottest places found directly in the injections (candidates()),
            not over the whole wire. The max over the wire is the max over those
            windows: a lower bound in principle; raise K to check.

Units: nm, ps, eV, K.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wire_field as wf

KB_EV_K = 8.617333262e-5


# ── Thermodynamics ───────────────────────────────────────────────────────────

def t_star(Tc, T_op, ib_over_isw_op):
    """T* where I_sw(T*) = I_b, for I_b given as a fraction of I_sw(T_op)."""
    a = ib_over_isw_op ** (2. / 3.) * (1. - (T_op / Tc) ** 2)
    return Tc * np.sqrt(1. - a)


def ce_normal(T, N0):
    """Normal-state electron heat capacity gamma*T [eV / (nm^3 K)], N0 per spin."""
    return (2. * np.pi**2 / 3.) * N0 * KB_EV_K**2 * np.asarray(T, float)


def delta_bcs(T, Tc):
    """BCS gap [eV], interpolation Delta0 tanh(1.74 sqrt(Tc/T - 1)), 0 above Tc."""
    T = np.asarray(T, float)
    d0 = 1.764 * KB_EV_K * Tc
    return np.where(T < Tc, d0 * np.tanh(1.74 * np.sqrt(np.clip(Tc / T - 1., 0., None))), 0.)


def ce_bcs(T, Tc, N0, nx=4001):
    """BCS C_es [eV / (nm^3 K)]: 2 N0 kB beta^2 int dxi f(1-f) (E^2 - T/2 dDelta^2/dT)."""
    T = np.atleast_1d(np.asarray(T, float))
    h = 1e-4 * Tc
    dD2 = (delta_bcs(T + h, Tc)**2 - delta_bcs(np.maximum(T - h, 1e-6), Tc)**2) / (2 * h)
    out = np.empty_like(T)
    for i, (t, g) in enumerate(zip(T, dD2)):
        kt = KB_EV_K * t
        xi = np.linspace(-40., 40., nx) * kt
        E = np.sqrt(xi**2 + delta_bcs(t, Tc)**2)
        f1f = 0.25 / np.cosh(E / (2 * kt))**2                 # f (1 - f)
        out[i] = 2 * N0 * KB_EV_K / kt**2 * np.trapezoid(f1f * (E**2 - 0.5 * t * g), xi)
    return out


def u_star(T_op, T_hi, N0, Tc=None, model="normal", n=400):
    """integral_{T_op}^{T_hi} C_e dT [eV/nm^3]. model 'normal' or 'bcs' (needs Tc)."""
    if model == "normal":
        return 0.5 * (2. * np.pi**2 / 3.) * N0 * KB_EV_K**2 * (T_hi**2 - T_op**2)
    T = np.linspace(T_op, T_hi, n)
    return float(np.trapezoid(ce_bcs(T, Tc, N0), T))


# ── Inputs ───────────────────────────────────────────────────────────────────

def load_injections(run):
    """<run>/injections.parquet, plus wE_eV = E_eV * weight. Never writes."""
    inj = pd.read_parquet(Path(run) / "injections.parquet")
    inj["wE_eV"] = inj.E_eV * inj.weight
    return inj


def disc_volume_nm3(L_nm, dx_nm):
    """Volume of the pixelated disc wire_field.energy_in_disc integrates over."""
    r = np.arange(-int(L_nm / dx_nm) - 1, int(L_nm / dx_nm) + 2) * dx_nm
    return float((r[:, None]**2 + r[None, :]**2 <= (L_nm / 2)**2).sum()) * dx_nm**2 * wf.FILM_D_NM


def candidates(inj, tau_ps, k=3, cell_nm=250., min_sep_nm=1000.):
    """K hottest places in the injections: cells of cell_nm x cell_nm ranked by the
    largest energy landing in them within any window of max(tau, 10 ps) (two
    half-bin offsets in time). Returns [(x_nm, strip)], distinct by strip or by
    more than min_sep_nm along x."""
    tb = max(tau_ps, 10.)
    cx = np.floor(inj.x_nm / cell_nm)
    cy = np.floor(inj.y_nm / cell_nm)
    best = pd.concat([inj.wE_eV.groupby([cx, cy, np.floor((inj.t_ps + off) / tb)]).sum()
                      .groupby(level=[0, 1]).max() for off in (0., tb / 2)])
    best = best.groupby(level=[0, 1]).max()
    out = []
    for (ix, iy), _ in best.sort_values(ascending=False).items():
        x = (ix + 0.5) * cell_nm
        s = int(wf.strip_index(np.array([(iy + 0.5) * cell_nm]))[0])
        if all(s != s2 or abs(x - x2) > min_sep_nm for x2, s2 in out):
            out.append((x, s))
        if len(out) == k:
            break
    return out


# ── Field in one window ──────────────────────────────────────────────────────

def window_field(inj, x_nm, strip, tau_ps, D_nm2_ps, chi, L_nm, t_end_ps,
                 half_window_nm=1500., dx_nm=20., frame_step=0.25):
    """wire_field.evolve + energy_in_disc on a window centred on (x, strip centre).
    Frames every frame_step*tau up to t_end. Returns the evolve() dict plus
    'u_L' = E_L / V_disc [eV/nm^3] (hotspot-averaged density)."""
    frames = np.arange(frame_step * tau_ps, t_end_ps + 1e-9, frame_step * tau_ps)
    res = wf.evolve(inj[inj.t_ps <= t_end_ps], centre_nm=(x_nm, wf.strip_centre_nm(strip)),
                    half_window_nm=half_window_nm, dx_nm=dx_nm, D_nm2_ps=D_nm2_ps,
                    tau_ps=tau_ps, chi=chi, frame_t_ps=frames, t_end_ps=t_end_ps)
    res["u_L"] = wf.energy_in_disc(res, L_nm) / disc_volume_nm3(L_nm, dx_nm)
    res["strip"] = strip
    return res


def uniformity(res, f, iy, ix, u_star_):
    """Across the strip width at the peak column ix, frame f: profiles of u/u*
    (pixel and hotspot-averaged) and simple figures of merit."""
    m = res["mask"][:, ix]
    y = res["y_nm"][m] - wf.strip_centre_nm(res["strip"])
    pix = res["eps"][f][m, ix] / u_star_
    hs = res["u_L"][f][m, ix] / u_star_
    return dict(y_local_nm=y, pixel=pix, hotspot=hs,
                width_frac_above=float((hs >= 1.).mean()),
                width_mean_over_peak=float(hs.mean() / hs.max()) if hs.max() > 0 else np.nan,
                width_mean_ratio=float(hs.mean()))


def proton(inj, u_star_, tau_ps, D_nm2_ps, chi, L_nm, t_end_ps, k=3, **kw):
    """max over the wire (over the K candidate windows) of u_L/u* vs time, for one
    proton. Returns (curve DataFrame [t_ps, ratio, ratio_pixel], peak dict)."""
    curve, peak = None, dict(ratio=-1.)
    for x, s in candidates(inj[inj.t_ps <= t_end_ps], tau_ps, k):
        res = window_field(inj, x, s, tau_ps, D_nm2_ps, chi, L_nm, t_end_ps, **kw)
        m = res["mask"]
        r = res["u_L"][:, m].max(axis=1) / u_star_
        rp = res["eps"][:, m].max(axis=1) / u_star_
        c = pd.DataFrame(dict(t_ps=res["t_ps"], ratio=r, ratio_pixel=rp))
        curve = c if curve is None else curve.assign(ratio=np.maximum(curve.ratio, c.ratio),
                                                     ratio_pixel=np.maximum(curve.ratio_pixel,
                                                                            c.ratio_pixel))
        f = int(np.argmax(r))
        if r[f] > peak["ratio"]:
            iy, ix = np.unravel_index(np.argmax(np.where(m, res["u_L"][f], -1.)), m.shape)
            peak = dict(ratio=float(r[f]), t_ps=float(res["t_ps"][f]),
                        x_nm=float(res["x_nm"][ix]), y_nm=float(res["y_nm"][iy]), strip=s,
                        **uniformity(res, f, iy, ix, u_star_))
        del res
    return curve, peak


def scan(runs, u_star_, taus_ps, Ds_nm2_ps, chi, L_nm, t_end_ps, k=3, **kw):
    """Every run x tau x D. runs: {label: run_dir}. Returns (summary DataFrame,
    curves {(label, tau, D): DataFrame}, peaks {(label, tau, D): dict})."""
    rows, curves, peaks = [], {}, {}
    for label, run in runs.items():
        inj = load_injections(run)
        for tau in taus_ps:
            for D in Ds_nm2_ps:
                c, p = proton(inj, u_star_, tau, D, chi, L_nm, t_end_ps, k, **kw)
                cross = c.t_ps[c.ratio >= 1.]
                rows.append(dict(proton=label, tau_ps=tau, D_nm2_ps=D,
                                 max_ratio=p["ratio"], t_peak_ps=p["t_ps"],
                                 fires=bool(len(cross)),
                                 t_cross_ps=float(cross.iloc[0]) if len(cross) else np.nan,
                                 max_ratio_pixel=float(c.ratio_pixel.max()),
                                 strip=p["strip"], x_peak_um=p["x_nm"] * 1e-3,
                                 y_local_peak_nm=p["y_nm"] - wf.strip_centre_nm(p["strip"]),
                                 width_frac_above=p["width_frac_above"],
                                 width_mean_over_peak=p["width_mean_over_peak"]))
                curves[(label, tau, D)] = c
                peaks[(label, tau, D)] = p
    return pd.DataFrame(rows), curves, peaks


# ── Plots ────────────────────────────────────────────────────────────────────

def plot_curves(curves, taus_ps, Ds_nm2_ps, labels):
    """One panel per (D, tau): max over wire of u_L/u* vs time, one line per proton."""
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(len(Ds_nm2_ps), len(taus_ps), sharex=True, sharey=True,
                             figsize=(3.6 * len(taus_ps), 3.2 * len(Ds_nm2_ps)), squeeze=False)
    for i, D in enumerate(Ds_nm2_ps):
        for j, tau in enumerate(taus_ps):
            ax = axes[i][j]
            for lab in labels:
                c = curves[(lab, tau, D)]
                ax.plot(c.t_ps, c.ratio, lw=1.1, label=lab,
                        ls="-" if lab.startswith("onwire") else "--")
            ax.axhline(1., color="k", lw=0.8)
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_title(f"D = {D:g} nm²/ps, τ = {tau:g} ps", fontsize=10)
            if i == len(Ds_nm2_ps) - 1:
                ax.set_xlabel("t [ps]")
            if j == 0:
                ax.set_ylabel(r"max$_{wire}$ $u_L/u^*$")
    axes[0][-1].legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    return fig


def plot_uniformity(peaks, keys):
    """u/u* across the strip width at each listed peak (pixel and hotspot-averaged)."""
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 4))
    for key in keys:
        p = peaks[key]
        l, = ax.plot(p["y_local_nm"], p["hotspot"], lw=1.4,
                     label=f"{key[0]}, τ={key[1]:g}, D={key[2]:g}")
        ax.plot(p["y_local_nm"], p["pixel"], lw=0.7, ls=":", color=l.get_color())
    ax.axhline(1., color="k", lw=0.8)
    ax.set_yscale("log")
    ax.set_xlabel("y across the strip, from its centre [nm]")
    ax.set_ylabel(r"$u/u^*$ at the peak (solid $u_L$, dotted pixel)")
    ax.legend(fontsize=7)
    fig.tight_layout()
    return fig
