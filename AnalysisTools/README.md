# AnalysisTools — phonon plotting scripts

Plotting/analysis scripts for the output of `RISQTutorialSteppingAction`, which writes a
single ROOT file `phonon_steps.root` containing one flat `Steps` TTree.

## 0. Environment

Use the existing **`nanow` micromamba env** — it already has uproot / awkward / numpy /
pandas / matplotlib / imageio. Neither the host `python3` nor `RISQTutorial.sif` has them.

```bash
micromamba activate nanow
```

or, without activating:

```bash
PY=~/micromamba/envs/nanow/bin/python
```

Over SSH with no X display, also `export MPLBACKEND=Agg`.

These scripts do **not** need the Geant4/G4CMP environment — run them on the host under
`nanow`, not inside the container.

Two gaps in `nanow`, neither needed for the scripts that currently work: no `ffmpeg`
(so `.gif` output only, not `.mp4`) and no PyROOT.

## 1. The `Steps` TTree

| branch | meaning |
| --- | --- |
| `run`, `event`, `trackID` | bookkeeping |
| `ptype` | particle-type ID (e.g. 6 = `e-`; phonons get their own IDs) |
| `preX/Y/Z_mm`, `postX/Y/Z_mm` | step endpoints, mm |
| `preE_eV`, `postE_eV` | total energy, eV |
| `preKE_eV`, `postKE_eV` | kinetic energy, eV |
| `preT_ns`, `postT_ns` | global time, ns |
| `stepLen_mm` | step length, mm |
| `edep_eV` | energy deposited in the step, eV |
| `procID` | 1 = phononScattering, 2 = phononDownconversion, 3 = G4CMPPhononBoundary, 4 = Transportation, 5 = UserSpecialCut, 6 = TrackLimiter, 7 = PolycrystalElastic, 8 = scPairBreaking, 0 = EM processes of the charged shower |
| `volID` | volume the step started in: 0 = world/other, 1 = Si substrate, 2 = SiO2 layer, 3 = WSi microwire |
| `parentID` | Geant4 parent track ID. A phonon whose parent is another phonon is a downconversion/scattering **daughter**; otherwise it is a **primary** created off the charged shower. |
| `weight` | statistical weight 1/f from `/g4cmp/producePhonons f`. Physical totals need `edep_eV * weight`. |

`parentID` and `weight` were added 2026-08-19. Files written before that lack
them, and no collection efficiency can be computed from those files —
`phonon_arrival_time.py` detects this and says so.

**Only primaries belong in an efficiency denominator.** Summing birth energy over
every phonon track double-counts, because a daughter's energy came out of its
parent's. On the reference run that is 225 primaries against 1976 daughters — an
8.8x difference, so the mistake is not small.

Two caveats on `procID`. IDs 3 and 5 come out empty in practice: at a geometric
boundary it is Transportation that defines the step, so phonon reflections are
counted in `procID 4` and cannot be separated by process name — use `volID` or a
Z cut. And `procID 0` is not an error; it is the EM processes (`eIoni`, `msc`, …)
that this phonon-oriented map never enumerated.

**Always use `volID`, never a Z cut, to select the wire.** The wire is 3 nm thick
and sits directly on the oxide, so a Z window wide enough to catch it also catches
oxide steps: on one test run a Z cut reported 4271 eV of "in-wire" deposition
where the true figure by volume was 363 eV.

Quick look at any output file:

```bash
$PY -c "
import uproot
t = uproot.open('build/phonon_steps.root')['Steps']
print(t.num_entries, 'steps'); print(t.keys())
"
```

## 2. Scripts that work on `phonon_steps.root`

All three verified working under `nanow`.

### `phonon_radial_density_root.py` — the workhorse
Auto-detects particle types and writes **three** PNGs in one go (radial, angular, energy).

```bash
$PY AnalysisTools/phonon_radial_density_root.py \
    --input build/phonon_steps.root --output phonon_density
# → phonon_density_radial.png, _angular.png, _energy.png
```

Useful flags: `--cx/--cy` (recentre), `--rmin/--rmax/--nr` (radial binning),
`--tmin/--tmax/--nt` (time binning), `--log`/`--log_y`, `--show`.

### `make_animation.py` — time-lapse GIF
```bash
$PY AnalysisTools/make_animation.py build/phonon_steps.root \
    --event 0 --view triple --frames 80 --fps 15 --out phonons.gif --no-desktop
```
`--view` is `top` (XY), `side` (XZ), `both`, `zoom`, or `triple`.

**Use `triple` or `zoom` if you care about the oxide.** The wide XZ panel spans
525 um of substrate and draws the 280 nm oxide ~35x thicker than life so it is
visible at all — but the phonon steps are plotted at their *true* Z, so every
oxide phonon lands on a sub-pixel line at the bottom edge of that exaggerated
band. That is why oxide phonons look absent from `--view both` animations even
on runs where they are ~24% of all phonon steps. The `zoom` panel redraws the
top 1.5 um at true scale and they appear.

Note the animation is cumulative: each frame shows every step up to `t`, so late
frames of a busy run saturate. Use `--tmax` to stop earlier.

`--no-desktop` suppresses its attempt to copy the result to a Windows desktop.
`.mp4` output would need `imageio[ffmpeg]`, absent from `nanow`.

### `phonon_arrival_time.py` — indirect-channel summary
```bash
$PY AnalysisTools/phonon_arrival_time.py --run outputs/<run_dir> --output phonon
```
Reads `RISQTutorial_hits.txt` and `phonon_steps.root` together. Prints the
collection efficiency and arrival-time percentiles, writes
`<prefix>_arrival.png` (per-mode histogram + cumulative curve).

### `plot_geometry.py` — geometry figure
```bash
$PY AnalysisTools/plot_geometry.py --run outputs/<run_dir> --out geometry.png
```
Plan view, meander zoom, strip detail, and a broken-axis layer stack. Reads the
run's `config/geometry.txt` so the figure matches the run; falls back to the
compiled defaults without `--run`.

## 3. Superseded scripts

Six scripts that no longer run against the current output moved to `legacy/` on
2026-08-19: `phonon_density_animation.py`, `phonon_density_animation_root.py`,
`phonon_density_vs_time.py`, `phonon_radial_density.py`, `animate_phonons.py`
and `load_phonon_steps.py`. See `legacy/README.md` for what blocks each one.

## 4. Getting a file that is actually worth plotting

The downsampling factors in the macro dominate everything here. At `1e-12`-scale
downsampling essentially **no phonons survive**: the `build/phonon_steps.root` currently on
disk holds 136 steps, all of type `e-`, all at `t = 0` — so every phonon plot comes out
empty and the time axis is degenerate. Use something like `1e-4`
(see `G4Macros/throwProton_cuts.mac`) to get a file with real phonon content, at the cost of
runtime and file size.

## 5. Runs are reproducible — which means repeating one proves nothing

No seed is set anywhere in the C++ or in the macros, so Geant4 starts from its
fixed default engine state every time. Two runs of the same macro at the same
commit are **bit-identical**: verified 2026-08-19 by re-running
`throwProton_cuts.mac` and comparing all 20 branches over 331,102 steps.

Consequences worth internalising:

* Re-running is a clean regression test — any difference is a code change.
* Re-running gives **no** error bar. For spread across statistically independent
  runs, use `scripts/run_sim.sh --seed N`.
* Changing *any* setting that consumes random numbers — `filmAbsorption`
  included — reshuffles the entire downstream cascade. Two configs differing
  only in a collection knob can show quite different phonon counts without any
  physics difference between them. Do not read those differences as an effect.
