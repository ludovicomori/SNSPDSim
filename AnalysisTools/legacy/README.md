# legacy/ — superseded analysis scripts

Nothing here runs against the simulation's current output. They are kept because
they contain working plotting logic worth copying, not because they are usable.

Moved here 2026-08-19. Recover any of them with `git mv` if a need comes back.

## Why each one stopped working

| script | blocked by |
| --- | --- |
| `phonon_density_animation.py` | reads a `phonon_steps.txt` step dump; `RunAction` writes ROOT only |
| `phonon_density_animation_root.py` | same `.txt` input, **and** needs PyROOT, absent from `nanow` |
| `phonon_radial_density.py` | same `.txt` input; superseded by `phonon_radial_density_root.py` |
| `phonon_density_vs_time.py` | expects an 8-column space-separated `RISQTutorial_hits.txt`; the sensitivity now writes 15-column CSV |
| `animate_phonons.py` | works, but `make_animation.py` is its successor and does strictly more |
| `load_phonon_steps.py` | file-staging helper for a workflow we no longer use |

Two naming traps that caused real confusion, recorded so nobody re-derives them:

* The `_root` suffix means different things in different pairs. For
  `phonon_density_animation{,_root}.py` it meant "renders via PyROOT" — **both**
  members read `.txt`. For `phonon_radial_density{,_root}.py` it means "reads the
  `.root` file", which is the useful sense.
* `load_phonon_steps.py` opens with a docstring titled `make_animation.py`, and
  `make_animation.py` opens with one titled `animate_root.py`. The docstrings were
  copied between files and never updated; trust the filename, not the header.

## What replaced them

Everything current lives one level up:

* `phonon_radial_density_root.py` — radial / angular / energy density maps
* `make_animation.py` — time-lapse GIF (`--view triple` to see the oxide)
* `phonon_arrival_time.py` — arrival-time distribution and collection efficiency
* `plot_geometry.py` — geometry figure
