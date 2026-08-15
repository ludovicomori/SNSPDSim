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

### `animate_phonons.py` — single-event GIF
```bash
$PY AnalysisTools/animate_phonons.py build/phonon_steps.root \
    --event 0 --view XZ --frames 80 --fps 12 --out phonons.gif
```
`--view` is `XZ` or `YZ`; `--tmax` truncates the time axis.

### `make_animation.py` — richer time-lapse (successor to the above)
```bash
$PY AnalysisTools/make_animation.py build/phonon_steps.root \
    --event 0 --view both --frames 80 --fps 15 --out phonons.gif --no-desktop
```
`--view` is `top` (XY), `side` (XZ) or `both`. `--no-desktop` suppresses its attempt to copy
the result to a Windows desktop. `.mp4` output would need `imageio[ffmpeg]`, absent from
`nanow`.

## 3. Scripts that do NOT run as-is

`phonon_density_animation.py`, `phonon_density_animation_root.py`,
`phonon_density_vs_time.py` and `phonon_radial_density.py` read a **`.txt`** step dump that
the current `RunAction` no longer writes (ROOT only). They need either a re-enabled text dump
or a port to `uproot` before they will run. `load_phonon_steps.py` is a file-staging helper,
not a plotting script.

Note the `_root` suffix is inconsistent between the two families: for the `density_animation`
pair it means "PyROOT renderer" (both members read `.txt`), while for the `radial_density`
pair it means "reads the `.root` file".

## 4. Getting a file that is actually worth plotting

The downsampling factors in the macro dominate everything here. At `1e-12`-scale
downsampling essentially **no phonons survive**: the `build/phonon_steps.root` currently on
disk holds 136 steps, all of type `e-`, all at `t = 0` — so every phonon plot comes out
empty and the time axis is degenerate. Use something like `1e-4`
(see `G4Macros/throwProton_cuts.mac`) to get a file with real phonon content, at the cost of
runtime and file size.
