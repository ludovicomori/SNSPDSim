# Phonon boundary physics in G4CMP — what it actually does

Findings from reading the G4CMP source in `RISQTutorial.sif`
(`/opt/G4CMP-src`, version `g4cmp-V10-03-00`, 2026-06-05) and from runs on
2026-08-17. Written because several comments in our own detector code asserted
physics that the library does not implement.

Environment note: the container ships **both** `/opt/geant4-v10.7.0` and
`/opt/geant4-11.2.2`. The active one is **11.2.2** — `ldd build/RISQTutorial`
resolves `libG4global.so` to `/opt/geant4-11.2.2/lib`. Do not infer the version
from the presence of a source tree.

---

## 1. The boundary decision chain

`G4CMPBoundaryUtils::ApplyBoundaryAction` (`G4CMPBoundaryUtils.cc:815-834`) is a
single if/else chain, evaluated strictly in this order:

| # | test | outcome |
|---|------|---------|
| 1 | no surface properties table | `DoSimpleKill` — track dies, **no energy deposit** |
| 2 | `electrode && electrode->IsNearElectrode()` | `AbsorbAtElectrode` (the KaplanQP sensor path) |
| 3 | `absProb` | `DoAbsorption` — deposits full KE as non-ionizing, kills track |
| 4 | bounce counter ≥ limit | `DoFinalReflection` → for phonons this is `DoSimpleKill` |
| 5 | `reflProb` | `DoReflection` (this is the only place `specProb` is read) |
| 6 | else | `DoTransmission` |

Because absorb and reflect are two **independent** uniform draws:

```
P(absorb)   = absProb
P(reflect)  = (1 - absProb) * reflProb
P(transmit) = (1 - absProb) * (1 - reflProb)
```

**The electrode is tested before `reflProb`.** This matters: a surface with
`reflProb = 1.0` still collects phonons through an attached sensor. Verified
experimentally — see §4.

## 2. There is no acoustic impedance model. At all.

Our detector code carried this comment on the Si↔SiO₂ interface:

> *"G4CMP automatically handles acoustic impedance mismatch refraction when
> absorption and reflection probabilities are set to zero."*

**This is false.** A grep of the whole `/opt/G4CMP-src/library/` tree for
`impedance`, `snell`, `acoustic mismatch`, `AMM`, `Kapitza` and
`transmission coeff` returns zero hits in library code.

What `DoTransmission` (`G4CMPPhononBoundaryProcess.cc:655-839`) actually does,
per its own header comment at line 695:

```cpp
//SIMPLEST POSSIBLE IMPLEMENTATION -- PHYSICS IS NOT NECESSARILY RIGHT
```

and at lines 723-731:

```cpp
//Inbound and outbound wavevectors are the same (waveVector) by aphysical
//fiat at the moment -- Caitlyn will change this
```

Concretely, with `pAbsProb = 0, pReflProb = 0`:

- Transmission is **unconditional** — no impedance-derived coefficient anywhere.
- The wavevector is preserved **exactly**, magnitude and global direction. This
  is *stronger* than Snell, which conserves only the tangential component.
- No critical angle, no total internal reflection.
- **No mode conversion** (L↔T) — the dominant real effect at a mismatched
  interface.
- Energy and polarization are unchanged.

The only thing that changes is the group velocity, and only because
`MapKtoVDir`/`MapKtoV` are re-evaluated against the destination lattice. That is
crystal-anisotropy remapping of a fixed **k**, not refraction.

There is also a kludge worth knowing about (`:745-838`): if the transmitted
group velocity does not point out of the incident volume, G4CMP makes up to 1000
attempts to nudge **k** by `G4RandomDirection() * |k| * 0.4`, with the source
comment *"This seems egregious..."*. Failing all 1000, it warns and
`DoSimpleKill`s the track.

**Consequence for us:** phonon arrival *timing* across the oxide is
velocity-driven and trustworthy. Arrival *angular distribution* is not.

## 3. `specProb` is dead unless `reflProb > 0`

`specProb` is read at exactly one place, `G4CMPPhononBoundaryProcess.cc:272`,
inside `DoReflection` — reachable only via branch 5 above. Our
`Si_SiO2_LithoInterface` sets `pReflProb = 0`, so its `pSpecProb = 0.85` is
never consulted. It is dead configuration, not a tuning knob.

When it *is* reached with no frequency-dependent coefficients registered, it
degenerates to `specProb` specular / `1-specProb` diffuse / 0 anharmonic.

## 4. Two failure modes at a lattice-less volume

Our WSi wire carries **no registered lattice**. That is safe only in a specific
configuration, and the boundary between safe and fatal is sharp.

**Fatal:** if a surface *is* defined and the phonon reaches branch 6,
`DoTransmission` looks up the lattice on both sides and raises a
`FatalException` if either is missing (`G4CMPPhononBoundaryProcess.cc:685-693`):

```
*** G4Exception : PhononBoundary001
Expecting to do phonon transmission at interface but one or more lattices
splitting the boundary cannot be found.
```

Verified by running it — `RISQ_WIRE_REFLPROB=0.1` aborts with exit 134.

**Safe:** keep `reflProb = 1.0`, so branch 5 always fires and branch 6 is
unreachable. Reflection only needs the incident-side lattice.

**Also fatal-adjacent:** if *no* surface is defined for a volume pair, G4CMP
emits one `JustWarning` and then `DoSimpleKill`s every phonon there — silently,
with **no energy deposit**. Energy vanishes from the books.

### Measured, 2026-08-17

| config | wire touches | phonon steps | KE reaching wire |
|---|---|---|---|
| `filmAbsorption 0`, `reflProb 1` | 1016 (565 tracks) | 62 154 | 13.009 eV |
| `filmAbsorption 0.9`, `reflProb 1` | 298 (263 tracks) | 38 797 | 1.190 eV |
| `filmAbsorption 0`, `reflProb 0.1` | — | — | **aborts, PhononBoundary001** |

The middle row is the working configuration: phonons *are* being absorbed and
killed at the electrode, which is why repeat touches collapse from 1016 to 298.

## 5. `filmAbsorption` is a bare knob, not derived physics

`G4CMPPhononElectrode.cc:78`, in full:

```cpp
return G4UniformRand() < GetMaterialProperty("filmAbsorption");
```

A single uniform draw. No energy dependence, no angle dependence, nothing
computed from density or sound speed. Given §2, that is consistent — G4CMP has
no impedance machinery to derive it from.

So it is a **calibration parameter**. An acoustic-mismatch estimate (Z = ρv;
Si ≈ 2.1e7 vs WSi ≈ 4.2e7 kg m⁻²s⁻¹ → T ≈ 0.89 at normal incidence) is a
defensible starting value, but it is our own hand calculation and G4CMP neither
computes nor uses it. Real interfaces sit below AMM predictions because of
roughness, native oxide and contamination.

Neighbouring sensor constants are *not* all knobs — `gapEnergy` and
`subgapAbsorption` feed real Cooper-pair-breaking physics in `G4CMPKaplanQP`.

Exposed as macro commands (see §7).

## 6. Other traps

- **Border surfaces are directional.** `G4CMPLogicalBorderSurface` keys on an
  *ordered* `(preVolume, postVolume)` pair. A surface built as (Si, SiO₂) does
  not apply to SiO₂→Si. Register both directions or provide a skin surface.
- **`/g4cmp/phononBounces` defaults to 100**, and setting it `<= 0` makes
  `MaximumReflections()` always true — every boundary crossing becomes a silent
  kill. Our macros don't set it; at ~97 ns per 525 µm crossing in a 1 µs window
  we use roughly 10 bounces, so the limit is not biting.
- **`DoSimpleKill` deposits nothing**, unlike `DoAbsorption`. Every
  undefined-surface, max-bounce and failed-transmission kill loses energy
  silently.
- **`SetupGeometry` is not re-entrant.** It re-registers lattices and re-`new`s
  border surfaces on every call, so `ReinitializeGeometry()` segfaults. This is
  why the collection knobs update the properties table in place instead.

## 7. Macro knobs

```
/g4cmp/filmAbsorption 0.9    # sensor absorption probability, default 0.0
/g4cmp/wireReflProb   1.0    # wire surface reflection, default 1.0 — LEAVE AT 1.0
```

Equivalent environment variables, applied before geometry construction:
`RISQ_FILM_ABSORPTION`, `RISQ_WIRE_REFLPROB`. Also `RISQ_SIO2_LATTICE=1` to
enable phonon transport in the oxide (required for any of this to matter) and
`RISQ_NUM_STRIPS` for a cheaper meander.

Both knobs update the live properties table without rebuilding geometry, so they
may be issued after `/run/initialize`. `run_sim.sh` records all of them in
`config/provenance.txt`.

## 8. Scoring absorption at the wire (closed 2026-08-18)

This section previously recorded absorption at the wire as unrecorded. It is now
scored, and the fix is worth keeping written down because the obvious approach
fails silently.

**Attaching the sensitive detector to the wire yields zero hits.** Geant4 invokes
an SD for the volume the step *occurs in* — the pre-step volume. A phonon
absorbed on the wire's face is still travelling in the oxide when it dies, so the
wire never sees it. Measured: 409 of 2129 phonon tracks ended with pre-step
volume SiO₂, and **zero** ended in the wire.

The fix is to attach the SD to the *propagation media* — `log_Si` and, when the
oxide lattice is enabled, `log_SiO2` — which is also what G4CMP's own phonon
example does. That produces hits immediately.

Verification that the hits are real: every one sits at `End Z = 0.262780 mm`
exactly, the wire's bottom face.

Also fixed at the same time: the hits writer emitted 15 space-separated fields
under a 16-column comma-separated header, with `Volume Name` never written. It
now writes 15 comma-separated fields under a matching header. `Volume Name` was
dropped rather than guessed — `G4CMPElectrodeHit` carries no volume and
`G4CMP::FillHit` does not set one.

For what the resulting numbers do and do not mean, see `run-notes.md`.
