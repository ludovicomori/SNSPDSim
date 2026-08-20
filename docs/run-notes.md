# Run notes — what the numbers mean and what they don't

Companion to `phonon-boundary-physics.md`, which covers G4CMP's boundary model.
This file covers the *run* side: reproducibility, downsampling, energy
bookkeeping, and the traps between a printed number and a physical claim.

Findings dated 2026-08-19 unless stated otherwise.

---

## 1. Every run is bit-identical unless you seed it

No seed is set in `RISQTutorial.cc`, in any `src/` file, or in any macro except
`pceStudy.mac`. Geant4 therefore starts from its fixed default engine state on
every launch.

Verified: `throwProton_cuts.mac` re-run at the same commit produced 331,102
steps against the baseline's 331,102, with **all 20 branches equal element by
element**.

What follows from this:

* **Repeating a run is a regression test, not a measurement.** Any difference
  means the code changed.
* **Repeating a run cannot produce an error bar.** Use
  `scripts/run_sim.sh --seed N`, which injects `/random/setSeeds N N+1` into the
  archived macro copy.
* **Any RNG-consuming setting reshuffles everything downstream.** Turning
  `filmAbsorption` from 0 to 1 adds a `G4UniformRand()` draw at every electrode
  encounter, which shifts the whole sequence. Two runs differing only in a
  collection knob can differ in total phonon count with no physics behind it.

This last point resolves an inconsistency that looked alarming: a `nocharge` run
reporting 1251 phonon tracks (772 Si / 479 SiO₂) against the `abs1` reference's
2201 (458 / 1743). The macros differ only by the two collection lines. The split
inversion is RNG-stream divergence, not a physical effect. It should never have
been flagged as an unexplained discrepancy.

## 2. The runs are one event each

`/run/beamOn 1`. Every number quoted from a single run is one proton's history,
so the spread is enormous. Two seeds of the identical config:

| | default seed | seed 7 |
|---|---|---|
| phonon tracks | 2201 | 2114 |
| primary phonons | 225 | 245 |
| energy into phonons | 27 462 eV | 31 584 eV |
| primaries born in Si | 8509 eV | 4193 eV |
| primaries born in SiO₂ | 18 953 eV | 27 390 eV |
| **collection efficiency** | **33.5 %** | **30.4 %** |

The Si/SiO₂ split moves by a factor of two between two draws of the same
configuration, because it is set by exactly where one proton happens to stop.
Quote efficiencies from a many-event, many-seed ensemble or not at all.

## 3. The 50 keV sandbox proton is not a MIP

`throwProton*.mac` fires 50 keV — a placeholder for the 120 GeV test beam, and
qualitatively a different problem. Traced through the reference run:

| stage | energy |
|---|---|
| launched at z = 0.5 mm | 50 000 eV |
| lost in the world volume before reaching the chip | **22 175 eV (44 %)** |
| deposited in the WSi wire (direct channel) | 363.5 eV |
| deposited in the SiO₂ | 18 952 eV |
| deposited in the Si, where it stops | 8 509 eV |

The proton **stops 57 nm into the substrate**, at z = 0.262443 mm, after a total
range of about 340 nm. It is a stopping ion that dumps everything into the top
few hundred nm, not a minimum-ionising particle crossing 525 µm.

So the current direct/indirect split is a property of the sandbox energy. At
120 GeV the proton traverses the whole stack with roughly uniform dE/dx, the
oxide stops being the dominant phonon source, and the balance between channels
changes completely. **Do not extrapolate these ratios to the test beam.**

## 4. The world volume is air, and the variable name lies

`RISQTutorialDetectorConstruction.cc:113`:

```cpp
fLiquidHelium = nist->FindOrBuildMaterial("G4_AIR");
```

The member is called `fLiquidHelium` everywhere; the material is `G4_AIR`. The
world is a 2 cm cube of it, and the gun sits at z = 0.5 mm, so a 50 keV proton
crosses 237 µm of air first and arrives with 27.8 keV.

That is the whole of the previously unexplained "22 keV deposited in volID 0".
It is not a bookkeeping bug — it is real energy loss in a world volume nobody
intended as a target. Options, none yet taken: make the world vacuum
(`G4_Galactic`), or move the gun to the chip surface. Either changes the
incident energy, so it invalidates comparisons with earlier runs.

Energy closes exactly once this is understood: 22 175 + 363.5 + 18 952 + 8 509
= 50 000 eV.

## 5. Efficiency: what to divide by

`RISQTutorial_hits.txt` has two energy columns and they are not interchangeable.

* `Start Energy [eV]` — the phonon's energy **at birth**
* `Energy Deposited [eV]` — its energy **when absorbed at the wire**

They differ by a factor ~2.6 on average, because phonons downconvert on the way.
An "energy efficiency" built from `Start Energy` measures nothing physical. (An
earlier 41 % figure was exactly this mistake; the corrected number is §6.)

The denominator needs equal care. Summing birth energy over every phonon track
double-counts: a downconversion daughter's energy came out of its parent's. Only
**primary** phonons — parent not itself a phonon — measure the energy handed to
the phonon system. On the reference run, 225 primaries against 1976 daughters.

And everything must be weighted. Each generated quantum stands for 1/f real ones
and carries its true energy, so physical totals need `edep * weight`. Note the
effective f is **not** the value in the macro — see §7; it is set by the
`minGenParticles` floor, and the observed weights (~10²–10⁴) reflect that, not
the requested 10⁴. Read the weight from the file; never assume it from the
macro.

The `parentID` and `weight` branches were added to the step tree on 2026-08-19
for exactly this. Files written earlier cannot support an efficiency
calculation, and `phonon_arrival_time.py` refuses rather than guessing.

A strong closure check that the chain is self-consistent:

| | primary phonon energy | edep in that layer |
|---|---|---|
| Si | 8509.35 eV | 8509.4 eV |
| SiO₂ | 18 952.5 eV | 18 952.5 eV |

All energy deposited in the crystal layers goes into primary phonons, to five
figures.

## 6. Current reference numbers

Reference run: `throwProton_collect_abs1.mac`, `RISQ_SIO2_LATTICE=1`,
`produceCharges 0`, `producePhonons 1e-4`, `filmAbsorption 1.0`,
`wireReflProb 1.0`, default seed, one event.

```
energy into the phonon system   27 462 eV   (225 primaries — set by the
                                             minGenParticles floor, not by
                                             producePhonons; see section 7)
absorbed at the wire             9 204 eV   (315 hits, weighted)
ENERGY COLLECTION EFFICIENCY      33.5 %
arrival  p50 13.3 ns   p90 270 ns
         35.8 % prompt (<1 ns), 52.1 % delayed (>10 ns)
mode split at the wire  TS 150 / TF 120 / L 45
```

`filmAbsorption = 1.0` is the ceiling case: every phonon reaching the sensor is
absorbed. It is an upper bound on collection, not a prediction — see
`phonon-boundary-physics.md` §5 on why that parameter is a free knob.

The bimodal arrival is physical and is the most useful result here: the prompt
peak is oxide-born phonons a few hundred nm from the wire, the delayed
population crossed the 525 µm substrate (~97 ns one way) and reflected. **The
two channels separate in time**, which is a better discriminator than energy.

## 7. `producePhonons` barely does anything — the floor is `minGenParticles`

Direct answer to "would upstream at 1e-4 work": **yes**. Built commit `4fbcbc1`
(last upstream commit) in a worktree and ran its own `throwProton_batch.mac`
both at its shipped `5e-12` and at `1e-4`:

| upstream run | wall time | steps | phonon tracks |
|---|---|---|---|
| `producePhonons 5e-12` (as shipped) | 14.9 s | 201 887 | 6678 |
| `producePhonons 1e-4` | 14.9 s | 207 494 | 6844 |

Identical runtime. **A factor of 2x10⁷ in the sampling rate changed the output
by 2.5 %.** Nothing about our changes "unlocked" `1e-4`, because the parameter
was never the thing controlling the cost.

The same is true of the current build:

| our build | steps | primary phonons | weighted primary KE |
|---|---|---|---|
| `producePhonons 1e-4` | 37 251 | 225 | 27 462 eV |
| `producePhonons 1e-8` | 37 202 | 230 | 27 462 eV |

### Why

`G4CMPEnergyPartition::GeneratePhonons` (`G4CMPEnergyPartition.cc:574-588`)
applies a per-interaction floor:

```cpp
G4double scale = G4CMPConfigManager::GetGenPhonons();
if (scale>0. && nPhononsTrue <= nParticlesMinimum) scale = 1.;
...
nPhononsGen = std::round(scale*nPhononsTrue);
if (nPhononsGen<nParticlesMinimum && 0.<scale && scale<1.) {
  nPhononsGen = (size_t)nParticlesMinimum;   // <-- the floor
}
scale = double(nPhononsGen)/nPhononsTrue;    // sampling recomputed to match
```

`nParticlesMinimum` is `G4CMPConfigManager::GetMinGenParticles()`, **default 10**
(`G4CMPConfigManager.cc:120`), introduced by G4CMP-598 on 2026-04-28. So every
energy deposit generates *at least* 10 primary phonons no matter what fraction
you asked for. Our ~225 primaries are ~10 per interaction across ~22
NIEL-depositing steps along the proton track — set by the floor, not by `1e-4`.

Proved by lifting the floor:

| | steps | primaries | weighted primary KE |
|---|---|---|---|
| `G4CMP_MIN_GENPARTICLES` default (10) | 37 202 | 230 | 27 462 eV |
| `G4CMP_MIN_GENPARTICLES=1` | 4 206 | **22** | 27 462 eV |

Primaries drop 10x and step count 9x, exactly as the floor predicts.

**The weights compensate correctly and energy is conserved in every case** —
27 462 eV throughout, matching the NIEL deposit. So no physics result computed
so far is affected. What *is* affected is how to think about statistics.

### Consequences

* **`/g4cmp/producePhonons` is not the statistics knob.** Below roughly 1e-2 it
  is inert. Raising or lowering it will not change how many phonons you get.
* **`minGenParticles` is the real knob**, and it is only settable through the
  environment variable `G4CMP_MIN_GENPARTICLES`. The macro command
  `/g4cmp/minParticles` is accepted but has **no effect**: `nParticlesMinimum`
  is cached in the `G4CMPEnergyPartition` constructor, which runs during
  `/run/initialize`, before any macro line after it. Verified — setting it to 1
  by macro changed nothing, by env var changed everything.
* For more statistics, raise `G4CMP_MIN_GENPARTICLES` or run more events. Do not
  reach for `producePhonons`.
* The donor's `1e-13` was therefore never "aggressive downsampling we relaxed".
  It is a value the current G4CMP largely ignores. Whether it did something on
  the G4CMP that shipped with Guillermo's original tree is untested — there is a
  `G4CMP update` commit (`8e4cd52`) in the history, so the library moved at some
  point.

`throwProton.mac` is separately a *visualisation* macro — it opens an OGL viewer
and aborts headless (`G4OpenGLStoredX::CreateViewer: error flagged by negative
view id`), writing no ROOT file at all. It was never runnable in batch.

For completeness, verbosity was also measured and is not a factor: `verbose 2` +
`storeTrajectory 1` at 1e-4 costs 18.7 s against 16.9 s, about 10 % (and a 36 MB
log).

Two changes of ours do matter for whether a run is *meaningful*, as opposed to
fast:

* **A bounded time window** (`ebbd399`, `d5babee`). `kMaxGlobalTime` was 50 ns —
  less than one 97 ns substrate crossing — so phonons died before reaching the
  far face and substrate->wire transport could not appear. Now 1 us. Upstream
  also had no effective step limit (`maxStep = sio2Thick * 1e6` = 280 mm), so
  single phonon steps could jump hundreds of ns past the cut before it was
  applied.
* **Production cuts that actually bind** (`6fa11b2`). The shipped 100 um cuts and
  100 keV `MinEnergy` were debug placeholders, and the nm-scale cuts were
  silently clamped by Geant4's ~990 eV floor until `SetEnergyRange` was added.
  Note this makes *more* secondaries, not fewer: it made the shower correct, not
  cheap.
