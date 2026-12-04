/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file exoticphysics/phonon/src/RISQTutorialDetectorConstruction.cc
/// \brief Two-layer detector: crystalline Si slab + amorphous SiO2 overlayer.
//
// Geometry (Z axis, top = positive Z):
//
//   +Z
//    |   [ SiO2 layer ]   240 nm  (proton enters here first)
//    |   [ Si   layer ]   525 µm
//   -Z
//
// Each layer has its own lattice. Phonons cross the Si/SiO2 interface
// via a fully transmissive G4CMPLogicalBorderSurface (pAbsProb=0,
// pReflProb=0 → G4CMP defaults to transmission at unspecified interfaces).
//
// To change a layer's crystal: uncomment the desired block in the
// "LAYER SELECTION" sections below and comment the others.
// latticeMaterial MUST match the G4LogicalVolume material for that layer.
//
// Available crystals:
//   Cubic (fully supported):  Si, Ge, Al, Cu, Nb, GaAs
//   Approximated as cubic:    SiO2_alpha, SiO2_amorph, Al2O3, CaWO4
//
// Run command (local CrystalMaps with cubic SiO2 approximation):
//   singularity run \
//     --env G4LATTICEDATA="...CrystalMaps" \
//     ~/ubuntu-sandbox/ ./RISQTutorial ../G4Macros/throwProton_batch.mac
//
// Run command (official CrystalMaps — Si only; SiO2 needs charge params):
//   singularity run \
//     --env G4LATTICEDATA="/opt/G4CMP/G4CMP-install/share/G4CMP/CrystalMaps" \
//     ~/ubuntu-sandbox/ ./RISQTutorial ../G4Macros/throwProton_batch.mac

#include "RISQTutorialDetectorConstruction.hh"
#include "RISQTutorialConfigManager.hh"
#include "RISQTutorialSensitivity.hh"
#include "RISQTutorialSteppingAction.hh"   // shared time-limit backstop
#include "G4CMPPhononElectrode.hh"
#include "G4CMPElectrodeSensitivity.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4GeometryManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4RunManager.hh"
#include "G4SDManager.hh"
#include "G4SolidStore.hh"
#include "G4SystemOfUnits.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"
#include "G4Region.hh"       // add to top of file
#include "G4RegionStore.hh"  // add to top of file
#include "G4ProductionCuts.hh"                 // StackRegion cuts
#include "RISQTutorialDetectorParameters.hh"   // RISQ_SPLIT_REGIONS
#include "G4MultiUnion.hh"   // WSi meander: union of strips + turns
#include "G4Tubs.hh"         // WSi meander: half-annulus turns
// NOTE: the two headers above are only used by the meander code that is
// currently inside an "#if 0" block in SetupGeometry(). They are deliberately
// left included so that flipping that block back to "#if 1" compiles as-is.
#include "G4Transform3D.hh"
#include "G4RotationMatrix.hh"
#include <cstdlib>
#include <string>

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

RISQTutorialDetectorConstruction::RISQTutorialDetectorConstruction()
  : fLiquidHelium(0), fGermanium(0), fAluminum(0), fTungsten(0),
    fSilicon(0), fNiobium(0),
    fWSi(0),
    fWorldPhys(0),
    fSiVacuumInterface(0),
    fSiO2WSiInterface(0),
    fSuperconductorSensitivity(0),
    fConstructed(false)
{;}

RISQTutorialDetectorConstruction::~RISQTutorialDetectorConstruction() {;}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4VPhysicalVolume* RISQTutorialDetectorConstruction::Construct()
{
  if (fConstructed) {
    if (!G4RunManager::IfGeometryHasBeenDestroyed()) {
      G4GeometryManager::GetInstance()->OpenGeometry();
      G4PhysicalVolumeStore::GetInstance()->Clean();
      G4LogicalVolumeStore::GetInstance()->Clean();
      G4SolidStore::GetInstance()->Clean();
    }
    G4LatticeManager::GetLatticeManager()->Reset();
    G4CMPLogicalBorderSurface::CleanSurfaceTable();
  }

  DefineMaterials();
  SetupGeometry();
  fConstructed = true;
  return fWorldPhys;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialDetectorConstruction::DefineMaterials()
{
  G4NistManager* nist = G4NistManager::Instance();
  fLiquidHelium = nist->FindOrBuildMaterial("G4_AIR");
  fGermanium    = nist->FindOrBuildMaterial("G4_Ge");
  fSilicon      = nist->FindOrBuildMaterial("G4_Si");
  fAluminum     = nist->FindOrBuildMaterial("G4_Al");
  fTungsten     = nist->FindOrBuildMaterial("G4_W");
  fNiobium      = nist->FindOrBuildMaterial("G4_Nb");

  // ── WSi: the SMSPD microwire material (ported from SNSPDHighEnergy) ────────
  // Stoichiometric W:Si = 42:58 at 10.5 g/cm3 (rough estimate). Real sputtered films are closer to
  // W_0.8 Si_0.2 and amorphous, so treat this as the donor's working
  // approximation rather than a measured composition.
  const G4double density_WSi = 10.5*g/cm3;
  fWSi = new G4Material("WSi", density_WSi, 2);
  fWSi->AddElement(nist->FindOrBuildElement("W"),  42);
  fWSi->AddElement(nist->FindOrBuildElement("Si"), 58);
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialDetectorConstruction::SetupGeometry()
{
  // ══════════════════════════════════════════════════════════════════════════
  // FLAG — SiO2 lattice on/off
  //
  //   true  : SiO2 gets the lattice selected in "LAYER 2" below (G4CMP
  //           phonon transport active in the oxide; charge production in
  //           the oxide requires valley parameters in the lattice config!).
  //   false : SiO2 is a plain Geant4 material. No lattice is loaded or
  //           registered for it; G4CMP creates no phonons or charge
  //           carriers there (standard EM energy deposit only). The
  //           Si→SiO2 border then uses the diffuse-reflecting
  //           fSiVacuumInterface, since transmission into a lattice-less
  //           volume is undefined.
  //
  // MEASURED CONSEQUENCE (2026-08-17, throwProton_cuts.mac, 1e-4 sampling).
  // This flag decides whether the INDIRECT channel exists at all, because the
  // oxide is the only path between the substrate and the wire:
  //   false : ZERO phonon steps in the wire. All 16455 phonon steps tagged to
  //           the oxide sat at postZ = 0.262500 mm exactly (the Si/SiO2 face)
  //           with procID 4 — i.e. they touched the diffuse reflector and came
  //           straight back. The oxide behaved as a perfect mirror.
  //   true  : phonons cross the oxide (steps span the full 0.262500 ->
  //           0.262780 mm thickness, 3065 reaching the top face) and register
  //           1016 boundary touches on the wire's bottom face, from 565
  //           distinct tracks (TS 524 / TF 369 / L 123). Median arrival 89 ns,
  //           consistent with one ~97 ns ballistic 525 um crossing at
  //           5.4 um/ns. Direct channel unchanged at 363.5 eV.
  //
  //           NB those 1016 are ARRIVALS, not penetration: every one is a
  //           zero-length step at preZ = postZ = 0.2627800 mm with procID 4,
  //           because fSiO2WSiInterface sets pReflProb = 1.0 (the wire is a
  //           perfect phonon mirror) and filmAbsorption = 0.0 in the attached
  //           sensor. Phonons deposit 0.000 eV in the wire. Collecting them
  //           needs BOTH of those numbers changed.
  //
  // ⚠ CONSTRAINT — with the lattice ON you MUST run /g4cmp/produceCharges 0.
  // The SiO2 configs (both SiO2_alpha and SiO2_amorph, which are identical
  // apart from a blank line) declare phonon parameters ONLY — no bandgap, no
  // pairEnergy, no valleys. Asking G4CMP for charges in that lattice aborts
  // the run with std::bad_alloc on the first proton step. Note this is NOT
  // the B1 "valley index out of bounds" crash: that message never appears.
  // Since /g4cmp/produceCharges is global, there is currently no way to have
  // drift charges in the Si AND phonon transport in the oxide at the same
  // time. Resolving that needs a charge-capable SiO2 lattice.
  //
  // Default stays false so existing charge-producing macros keep working.
  // Enable without a rebuild:  RISQ_SIO2_LATTICE=1 ./RISQTutorial <macro>
  // ══════════════════════════════════════════════════════════════════════════
  G4bool sio2HasLattice = false;
  if (const char* envSiO2 = std::getenv("RISQ_SIO2_LATTICE")) {
    sio2HasLattice = (std::atoi(envSiO2) != 0);
  }

  // ── Geometry parameters ───────────────────────────────────────────────────
  // Both layers share the same XY footprint.
  // Die lateral half-size. 0.5 mm (= 1 x 1 mm) matches the SNSPDHighEnergy donor
  // and the real device; 5.0 mm (= 10 x 10 mm) is the oversized die this project
  // inherited. It matters more than it looks: a lateral ballistic crossing is
  // 1.1-1.9 us at 10 mm against 0.11-0.19 us at 1 mm, so the die size sets how
  // fast phonons find the wire. Swap the two lines to change it, and rebuild.
  //const G4double halfXY    = 5.000*mm;      // 10 x 10 mm — oversized
  const G4double halfXY    = 0.500*mm;      // 1 x 1 mm — donor / real device

  const G4double siThick   = 525.0*um;      // Si substrate thickness
  // 240 nm is the fab-supplied value for the reference device (2026-08-24).
  // It replaces the 0.280 um inherited from the donor geometry; every measured
  // Z coordinate quoted in the comments below predates the change and was taken
  // with the 280 nm oxide, so the oxide top face has moved 0.262780 -> 0.262740 mm.
  const G4double sio2Thick =   0.240*um;    // thermal oxide under the wire (240 nm)

  // WSi film thickness. Needed this early because the oxide volume's thickness
  // depends on it when there is a cap.
  const G4double stripThickZ =   4.7*nm;   // 4.7 nm device (Wang et al., arXiv:2510.11725)

  // SiO2 capping layer over the wire (docs/TODO.md A6). Swap the two lines to
  // change it, and rebuild:
  //const G4double capAboveWire = 0.*nm;    // no cap          (runs C1, C2)
  const G4double capAboveWire = 40.*nm;   // 40 nm SiO2 cap  (runs D*)

  // ⚠ THE WIRE MUST NOT BE A DAUGHTER OF A LATTICE VOLUME. Merging the thermal
  // oxide and the cap into ONE box with the wire embedded inside it was tried on
  // 2026-09-15 and MEASURED WRONG: it silently destroys the phonons the film
  // re-emits. G4CMPPhononElectrode creates them exactly ON the wire surface
  // (G4CMPPhononElectrode.cc:162), G4CMP::ApplySurfaceClearance only nudges a
  // point off the TOUCHABLE's own solid and knows nothing about its daughters
  // (G4CMPGeometryUtils.cc), so each new phonon is located inside the wire —
  // which carries no lattice — and G4CMPStackingAction.cc:81-83 kills it at
  // stacking: no step, no ntuple row, no warning, energy gone.
  // Measured on one proton at a 5 ns cut: the film reported 15,887 re-emitted
  // phonons and the ntuple held ZERO of them, against 1,277 reported and 1,197
  // present in the two-volume geometry below. D2's efficiency fell 45.1% -> 27.5%
  // purely from that loss.
  // Here the wire sits on the oxide's OWN top face, so the clearance nudge puts
  // a re-emitted phonon back inside the oxide, where it is tracked.
  const G4double halfSi    = siThick   / 2.;
  const G4double halfSiO2  = sio2Thick / 2.;

  // ── Stepping / tracking limits (G4UserLimits, applied per layer below) ─────
  // WHICH PARTICLES EACH LIMIT ACTUALLY BINDS (verified with
  // /particle/select phononTS + /particle/process/dump):
  //   SetMaxAllowedStep needs the "StepLimiter" process, which
  //   G4StepLimiterPhysics attaches to CHARGED particles only. Phonons do NOT
  //   carry it, so max-step controls the sampling granularity of the ionisation
  //   track, NOT phonon trajectories (phonons fly ballistically between
  //   scatters anyway, so a long straight step there is physically correct).
  //   SetUserMaxTime is enforced by "UserSpecialCut", which phonons DO carry —
  //   so the time window below is the limit that actually shapes phonon output.
  //
  // Max step. Si keeps the "20 steps across the layer's own thickness" rule.
  // Applying the thin-oxide value to the 525 um substrate would cost ~37,500
  // steps per crossing for no extra physics.
  //
  // The oxide is FIXED at 14 nm — the value the 240 nm layer had under that rule
  // — rather than re-derived from the merged thickness (283 nm / 20 = 14.15 nm
  // with a cap), so capped and uncapped runs share one value. What it controls:
  // G4CMP spreads each charged step's primary phonons evenly along the step
  // (G4CMPHitMerging.cc:283-290, 392ff), so birth positions barely depend on it;
  // what does change is how finely the proton's energy loss is sampled, and how
  // many partitions — each subject to the G4CMP_MIN_GENPARTICLES floor — a
  // crossing is cut into. Scan it without a rebuild:
  //   RISQ_SIO2_MAX_STEP_NM=2 scripts/run_sim.sh <macro> --tag step2nm
  const G4double maxStepSi   = siThick / 20.;     // 26.25 um
  G4double       maxStepSiO2 = 14.*nm;
  if (const char* envStep = std::getenv("RISQ_SIO2_MAX_STEP_NM")) {
    const G4double v = std::atof(envStep);
    if (v > 0.) maxStepSiO2 = v*nm;
    else G4cout << "### WARNING: ignoring RISQ_SIO2_MAX_STEP_NM='" << envStep
                << "' (not a positive number)" << G4endl;
  }

  // Max tracking time: the phonon collection window, and the knob that decides
  // how much of the substrate->wire transport we actually see.
  //   transverse sound speed in Si ~5400 m/s = 5.4 um/ns  (CrystalMaps/Si/config.txt)
  //   one 525 um substrate crossing ~ 525/5.4 ~ 97 ns
  // So 100 ns is exactly ONE ballistic traversal: it kills phonons just as they
  // first reach the far face, before any reflection can return them. 1 us gives
  // ~10 crossings, enough for ballistic arrival plus several boundary
  // reflections while still terminating tracks. Both layers get the SAME value:
  // an asymmetric window would kill phonons on one side of the interface only.
  const G4double maxTrackTime = 1.0*CLHEP::microsecond;

  // Z positions (Si bottom face at -halfSi, SiO2 top face at halfSi+sio2Thick)
  // Si   centre: z = 0
  // SiO2 centre: z = halfSi + halfSiO2
  const G4double zSi   = 0.;
  const G4double zSiO2 = halfSi + halfSiO2;

  // Proton start: just above the SiO2 top face
  // Print for macro reference:
  // NB plot_geometry.py parses this line; SiO2(...) stays the thermal oxide
  // under the wire, the cap is reported on its own "### Cap:" line.
  G4cout << "### SETUP GEOM: Si(" << siThick/um << " um) + SiO2("
         << sio2Thick/nm << " nm)" << G4endl;
  G4cout << "### Proton should start above z = "
         << (zSiO2 + halfSiO2)/mm << " mm" << G4endl;
  G4cout << "### SiO2 lattice enabled: " << (sio2HasLattice ? "YES" : "NO")
         << G4endl;

  // ── Surface properties ────────────────────────────────────────────────────
  if (!fConstructed) {
    const G4double GHz        = 1e9 * hertz;
    const G4double anhCutoff  = 520.;
    const G4double reflCutoff = 350.;
    const std::vector<G4double> anhCoeffs  = {0., 0., 0., 0., 0., 1.51e-14};
    const std::vector<G4double> diffCoeffs = {};
    const std::vector<G4double> specCoeffs = {};

    // Outer (slab/world) surfaces: phonons reflect diffusely.
    fSiVacuumInterface = new G4CMPSurfaceProperty("SlabVacuumInterface",
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0, 0.0, 0.0,
        0.0, 1.0);
    fSiVacuumInterface->AddScatteringProperties(
        anhCutoff, reflCutoff,
        anhCoeffs, diffCoeffs, specCoeffs,
        GHz, GHz, GHz);

    // Oxide -> WSi microwire: where the INDIRECT signal is meant to be scored.
    // The donor defines a matching "SiO2WSiInterface"; its numeric scattering
    // constants are reused verbatim from the slab/vacuum set above because no
    // measured WSi values are available yet — refine once we have them.
    //
    // CORRECTION: an earlier comment here claimed this surface "absorbs rather
    // than reflects (absProb 1.0)". That misread the argument list. The 1.0 is
    // the 9th argument, qpAbsProb (Bogoliubov QUASIPARTICLE absorption). The
    // phonon block is the middle four: pAbsProb=0.0, pReflProb=<configurable>,
    // pSpecProb=0.0, pMinK=0.0. With reflProb at its 1.0 default the wire is a
    // perfect phonon MIRROR — measured as 1016 zero-length boundary touches at
    // preZ=postZ=0.2627800 mm depositing 0.000 eV.
    fSiO2WSiInterface = new G4CMPSurfaceProperty("SiO2WSiInterface",
        0.0, 1.0, 0.0, 0.0,
        0.0, RISQTutorialConfigManager::GetWireReflProb(), 0.0, 0.0,
        1.0, 0.0);
    fSiO2WSiInterface->AddScatteringProperties(
        anhCutoff, reflCutoff,
        anhCoeffs, diffCoeffs, specCoeffs,
        GHz, GHz, GHz);
    AttachPhononSensor(fSiO2WSiInterface);
  }

  // Publish the wire surface so macro commands can reach its properties table
  // later, then apply the current collection settings.
  fgWireSurface = fSiO2WSiInterface;
  ApplyCollectionParameters();


  // ══════════════════════════════════════════════════════════════════════════
  // LAYER 1 — Si substrate (bottom layer, proton exits through it)
  // Uncomment exactly ONE block. latticeMaterialSi must match the volume.
  // ══════════════════════════════════════════════════════════════════════════

  // ── 1a. Silicon (default, recommended) ────────────────────────────────────
  const G4String latticeNameSi   = "Si";
  G4Material*    latticeMaterialSi = fSilicon;

  // ── 1b. Germanium ─────────────────────────────────────────────────────────
  /*
  const G4String latticeNameSi     = "Ge";
  G4Material*    latticeMaterialSi = fGermanium;
  */

  // ── 1c. Aluminium ─────────────────────────────────────────────────────────
  /*
  const G4String latticeNameSi     = "Al";
  G4Material*    latticeMaterialSi = fAluminum;
  */

  // ── 1d. Niobium ───────────────────────────────────────────────────────────
  /*
  const G4String latticeNameSi     = "Nb";
  G4Material*    latticeMaterialSi = fNiobium;
  */

  // ══════════════════════════════════════════════════════════════════════════
  // LAYER 2 — SiO2 overlayer (top layer, proton enters here first)
  // Uncomment exactly ONE block. latticeMaterialSiO2 must match the volume.
  // Only used when sio2HasLattice == true (material is always used for the
  // volume itself).
  // ══════════════════════════════════════════════════════════════════════════

  // ── 2a. Amorphous (fused) SiO2 — DEFAULT, and what the real device has ────
  //    The thermal oxide is a glass. CrystalMaps/SiO2_amorph/config.txt carries
  //    the isotropic elastic tensor tuned to the fused-silica sound speeds; see
  //    the long header in that file and docs/sio2-modelling-decisions.md §5.
  //
  //    Until 2026-09-11 this line read "SiO2_alpha" and the amorphous config
  //    was shipped under CrystalMapsVariants/silica/SiO2_alpha/ specifically to
  //    shadow that name — so the simulation ran amorphous physics out of a
  //    directory called "alpha". The name, the file and the physics now agree.
  const G4String latticeNameSiO2     = "SiO2_amorph";
  G4Material*    latticeMaterialSiO2 = G4NistManager::Instance()
                                         ->FindOrBuildMaterial("G4_SILICON_DIOXIDE");

  // ── 2b. Alpha-quartz SiO2 ─────────────────────────────────────────────────
  //    For a genuinely crystalline quartz substrate. The container tree's
  //    SiO2_alpha is the real alpha-quartz entry; the copy that used to sit in
  //    this repo's CrystalMaps/ was a mislabelled duplicate of the amorphous
  //    file and carried no quartz physics at all.
  //    S4: the quartz-vs-silica difference measured below the noise floor.
  //const G4String latticeNameSiO2     = "SiO2_alpha";
  //G4Material*    latticeMaterialSiO2 = G4NistManager::Instance()
  //                                       ->FindOrBuildMaterial("G4_SILICON_DIOXIDE");


  // ── 2c. No SiO2 layer — set thickness to 0 in geometry params above ───────
  //    (Comment out both volume and lattice blocks for SiO2 if not needed)

  // ══════════════════════════════════════════════════════════════════════════

  // ── World ─────────────────────────────────────────────────────────────────
  G4VSolid*        solid_world = new G4Box("World", 1.*cm, 1.*cm, 1.*cm);
  G4LogicalVolume* log_world   = new G4LogicalVolume(solid_world,
                                                      fLiquidHelium, "World");
  log_world->SetVisAttributes(G4VisAttributes::GetInvisible());
  fWorldPhys = new G4PVPlacement(0, G4ThreeVector(),
                                  log_world, "World", 0, false, 0);

  // ── Si substrate ──────────────────────────────────────────────────────────
  G4Box* solid_Si = new G4Box("SiSolid", halfXY, halfXY, halfSi);

  G4LogicalVolume* log_Si = new G4LogicalVolume(solid_Si,
                                                  latticeMaterialSi,
                                                  "SiLog");

  G4VPhysicalVolume* phys_Si = new G4PVPlacement(
      0, G4ThreeVector(0., 0., zSi),
      log_Si, "SiSlab", log_world, false, 0, true);

  log_Si->SetVisAttributes(
      new G4VisAttributes(G4Colour(0.5, 0.5, 1.0, 0.4)));  // blue-ish

  G4UserLimits* limitsSi = new G4UserLimits();
  limitsSi->SetMaxAllowedStep(maxStepSi);
  limitsSi->SetUserMaxTime(maxTrackTime);
  log_Si->SetUserLimits(limitsSi);
  fgLimitsSi = limitsSi;

  // ══════════════════════════════════════════════════════════════════════════
  // REGION 1 of 3 — the Si substrate.
  //
  // Why log_Si needs a region at all: without one it sits in
  // DefaultRegionForTheWorld together with the world volume, whose material is
  // G4_AIR (fLiquidHelium is a misnomer inherited from the RISQ tutorial — see
  // DefineMaterials(), it calls FindOrBuildMaterial("G4_AIR")). Region
  // membership is exclusive: G4LogicalVolume holds a single fRegion pointer
  // (G4LogicalVolume.icc:290), and G4Region::ScanVolumeTree stops recursing at
  // any daughter that is already a region root (G4Region.cc:264-270). So the
  // default region holds ONLY the world volume, and scoping PAI to it would put
  // PAI on air and on nothing else.
  //
  // See RISQ_SPLIT_REGIONS in RISQTutorialDetectorParameters.hh for the switch.
  G4Region* stackRegion = nullptr;   // unused when RISQ_SPLIT_REGIONS == 1

#if RISQ_SPLIT_REGIONS
  G4Region* substrateRegion = new G4Region("SubstrateRegion");
  substrateRegion->AddRootLogicalVolume(log_Si);
  G4cout << "### DetectorConstruction: SubstrateRegion created" << G4endl;
#else
  // One region for the whole stack; SiO2 and the wire are added below. The
  // explicit cut matches the global default in RISQTutorialPhysicsList::SetCuts
  // exactly, so nothing moves — and setting it explicitly avoids Geant4's
  // "Region <...> does not have specific production cuts" warning
  // (G4RunManagerKernel.cc:981-999).
  stackRegion = new G4Region("StackRegion");
  stackRegion->AddRootLogicalVolume(log_Si);
  {
    G4ProductionCuts* stackCuts = new G4ProductionCuts();
    stackCuts->SetProductionCut(10.*nm, "gamma");
    stackCuts->SetProductionCut(10.*nm, "e-");
    stackCuts->SetProductionCut(10.*nm, "e+");
    stackCuts->SetProductionCut(10.*nm, "proton");
    stackRegion->SetProductionCuts(stackCuts);
  }
  G4cout << "### DetectorConstruction: StackRegion created (Si)" << G4endl;
#endif

  // ── SiO2 overlayer (thermal oxide + cap, one volume) ─────────────────────
  G4Box* solid_SiO2 = new G4Box("SiO2Solid", halfXY, halfXY, halfSiO2);

  G4LogicalVolume* log_SiO2 = new G4LogicalVolume(solid_SiO2,
                                                    latticeMaterialSiO2,
                                                    "SiO2Log");

  G4VPhysicalVolume* phys_SiO2 = new G4PVPlacement(
      0, G4ThreeVector(0., 0., zSiO2),
      log_SiO2, "SiO2Layer", log_world, false, 0, true);

  log_SiO2->SetVisAttributes(
      new G4VisAttributes(G4Colour(1.0, 0.8, 0.3, 0.6)));  // gold

  G4UserLimits* limitsSiO2 = new G4UserLimits();
  limitsSiO2->SetMaxAllowedStep(maxStepSiO2);
  limitsSiO2->SetUserMaxTime(maxTrackTime);
  log_SiO2->SetUserLimits(limitsSiO2);
  fgLimitsSiO2 = limitsSiO2;

  // ── REGION 2 of 3 — the SiO2 oxide. See RISQ_SPLIT_REGIONS. ───────────────
#if RISQ_SPLIT_REGIONS
  // Region for the SiO2-specific production cut set in RISQTutorialPhysicsList.
  G4Region* sio2Region = new G4Region("SiO2Region");
  sio2Region->AddRootLogicalVolume(log_SiO2);
  G4cout << "### DetectorConstruction: SiO2Region created" << G4endl;
#else
  stackRegion->AddRootLogicalVolume(log_SiO2);
  G4cout << "### DetectorConstruction: StackRegion += SiO2" << G4endl;
#endif

  G4cout << "### Limits: maxStep Si = " << maxStepSi/um << " um, SiO2 = "
         << maxStepSiO2/nm << " nm; maxTrackTime = "
         << maxTrackTime/CLHEP::nanosecond << " ns" << G4endl;

  // ══════════════════════════════════════════════════════════════════════════
  // LAYER 3 — WSi film (currently the 240-strip meander, see below)
  //
  // This is the volume where DIRECT ionisation is deposited, and the target
  // that substrate phonons must reach for the INDIRECT channel.
  //
  // Two geometries live here, selected by the "#if" below:
  //
  //   #if 1  the realistic serpentine meander of 240 straight strips joined by
  //          half-annulus turns (ported from SNSPDHighEnergy). Spans 0.9 x 0.9
  //          mm, so on the 1 x 1 mm die it is a ~32% fill factor.
  //   #if 0  an IDEALISED single plain G4Box covering the whole substrate
  //          footprint at the same 3 nm thickness and the same Z. Deliberately
  //          unphysical — 100% coverage — but it is a clean upper bound on
  //          phonon collection and a stable reference denominator.
  //
  // The meander was disabled for a while because on the inherited 10 x 10 mm
  // die it covered only 0.3% of the face, so the measured efficiency was
  // dominated by the wire footprint rather than by transport physics. Now that
  // halfXY is 0.5 mm that objection no longer applies.
  //
  // Placement: the wire sits in the WORLD, directly on the oxide's top face,
  // with or without a cap — never inside the oxide (see the warning at the top
  // of this function). The donor embeds its wire in a Si block standing in for
  // the oxide; doing that here destroys the film's re-emitted phonons.
  // ══════════════════════════════════════════════════════════════════════════
  const G4double wireZ = halfSi + sio2Thick + stripThickZ/2.;   // global Z

#if 1
  // ── ACTIVE: realistic 240-strip serpentine meander ────────────────────────
  // Flip the "#if 1" above to "#if 0" for the full-coverage slab idealisation
  // in the #else branch. The G4MultiUnion and G4Tubs includes at the top of
  // the file exist for this block.
  // The meander spans 0.9 x 0.9 mm. With halfXY = 0.5 mm (a 1 x 1 mm die, the
  // donor and the real device) it covers 240 * 1500 nm * 0.900 mm = 0.324 mm^2
  // of the 1.000 mm^2 top face, i.e. a ~32% fill factor, and leaves a 50 um
  // margin of bare oxide around it. With the oversized halfXY = 5.0 mm die the
  // same meander covers only 0.3% of the face, which is why the slab
  // idealisation was introduced in the first place.
  const G4double wireLenX     = 0.990*mm;      // strip length along X
  const G4double stripWidthY  = 1000.*nm;      // strip width along Y
  const G4double stripGapY    = 3000.*nm;      // gap between adjacent strips
  const G4double stripPitchY  = stripWidthY + stripGapY;   // 4000 nm

  // Number of strips. The donor uses 240 (spanning 0.9 mm). Each strip adds a
  // box plus a turn to a G4MultiUnion, and voxelisation cost grows with the
  // node count, so allow a cheap override for quick tests without a rebuild:
  //   RISQ_NUM_STRIPS=8 ./RISQTutorial ../G4Macros/foo.mac
  G4int numStrips = 31;
  if (const char* envStrips = std::getenv("RISQ_NUM_STRIPS")) {
    const G4int v = std::atoi(envStrips);
    if (v > 0) numStrips = v;
    else G4cout << "### WARNING: ignoring RISQ_NUM_STRIPS='" << envStrips
                << "' (not a positive integer)" << G4endl;
  }

  // Meander centred on the substrate; strip i sits at this Y.
  const G4double meanderSpanY = numStrips * stripPitchY;

  G4MultiUnion* solid_wire = new G4MultiUnion("solid_WSiWire");
  for (G4int i = 0; i < numStrips; ++i) {
    const G4double yStrip = -meanderSpanY/2. + (i + 0.5)*stripPitchY;

    G4Box* strip = new G4Box("wireStrip_" + std::to_string(i),
                             wireLenX/2., stripWidthY/2., stripThickZ/2.);
    solid_wire->AddNode(*strip,
        G4Transform3D(G4RotationMatrix(), G4ThreeVector(0., yStrip, 0.)));

    // Half-annulus turn joining strip i to strip i+1, alternating end.
    if (i + 1 < numStrips) {
      G4Tubs* turn = new G4Tubs("wireTurn_" + std::to_string(i),
                                stripGapY/2.,                      // inner R
                                stripGapY/2. + stripWidthY,        // outer R
                                stripThickZ/2., 0., 180.*deg);
      // Even strips turn at +X, odd at -X, so the path snakes back and forth.
      const G4double zRot    = (i % 2 == 0) ?  90.*deg : 270.*deg;
      const G4double turnX   = (i % 2 == 0) ?  wireLenX/2. : -wireLenX/2.;
      const G4double turnY   = yStrip + stripPitchY/2.;
      solid_wire->AddNode(*turn,
          G4Transform3D(G4RotationMatrix(0., 0., zRot),
                        G4ThreeVector(turnX, turnY, 0.)));
    }
  }
  solid_wire->Voxelize();

  G4LogicalVolume* log_wire =
      new G4LogicalVolume(solid_wire, fWSi, "WSiWireLog");

  G4cout << "### Wire: " << numStrips << " strips, "
         << wireLenX/mm << " x " << stripWidthY/nm << " nm x "
         << stripThickZ/nm << " nm, pitch " << stripPitchY/nm
         << " nm, spanning " << meanderSpanY/mm << " mm in Y" << G4endl;
  if (meanderSpanY > 2.*halfXY) {
    G4cout << "### WARNING: meander span " << meanderSpanY/mm
           << " mm exceeds the substrate width " << 2.*halfXY/mm
           << " mm — reduce RISQ_NUM_STRIPS" << G4endl;
  }
  // ── end disabled meander ──────────────────────────────────────────────────
#else
  // Full-coverage idealisation: one flat WSi slab with exactly the substrate
  // footprint (2*halfXY square) and the unchanged 3 nm film thickness. Same
  // solid/logical/physical names as the meander, so everything downstream
  // (border surface, region, volume-ID map) is untouched.
  G4Box* solid_wire = new G4Box("solid_WSiWire",
                                halfXY, halfXY, stripThickZ/2.);

  G4LogicalVolume* log_wire =
      new G4LogicalVolume(solid_wire, fWSi, "WSiWireLog");

  G4cout << "### Wire: FULL-AREA WSi slab (meander disabled), "
         << 2.*halfXY/mm << " x " << 2.*halfXY/mm << " mm x "
         << stripThickZ/nm << " nm thick, covering 100% of the substrate "
         << "footprint — idealised upper bound, not a realistic SNSPD"
         << G4endl;
#endif

  // The wire is only 3 nm thick, so it needs a far finer step than the layers
  // to resolve direct ionisation through it: same "20 steps across the
  // thickness" rule used above, which here means sub-angstrom steps.
  G4UserLimits* limitsWire = new G4UserLimits();
  limitsWire->SetMaxAllowedStep(stripThickZ/20.);
  limitsWire->SetUserMaxTime(maxTrackTime);
  log_wire->SetUserLimits(limitsWire);
  fgLimitsWire = limitsWire;

  // ══════════════════════════════════════════════════════════════════════════
  // SiO2 cap over the wire (docs/TODO.md A6) — switched by capAboveWire at the
  // top of this function; it is part of the single oxide volume, not a layer of
  // its own.
  //
  // Geometry. The real device has a 40 nm oxide deposited over the patterned
  // WSi. Modelled as a flat oxide top capAboveWire above the wire's top face,
  // so there is exactly 40 nm of oxide over every strip and the gaps between
  // strips are filled. This matches the donor's active geometry
  // (SNSPDHighEnergy DetectorConstruction.cc:513, wire top 40 nm below the
  // surface, gaps filled). A truly conformal film would be 3 nm thinner over
  // the gaps than over the strips; at 3 nm against 43 nm that is ignored.
  //
  // Physics choices, each an ASSUMPTION rather than a measurement:
  //   - the deposited cap is the same glass as the thermal oxide: same lattice
  //     (SiO2_amorph), same G4_SILICON_DIOXIDE density, and no interface at
  //     all between them. A deposited oxide is in reality slightly less dense,
  //     and the cap can only get its own properties again by splitting the
  //     volume back into two.
  //   - the oxide top and side faces reflect diffusely, like every free face.
  //   - collection is the same electrode from below, above and the 3 nm edges.
  //     The wire gains an absorbing top face that it does not have uncapped;
  //     that is the main physical effect expected of the cap.
  // The cap is its own box, from the oxide's top face up to capAboveWire above
  // the wire's top face, with the wire nested at its bottom. Its bottom face is
  // therefore coplanar with the oxide top AND the wire underside; that triple
  // plane produces a few Boundary001/Limit001 warnings per proton (a handful of
  // phonons out of ~300k tracks). That is the price of keeping re-emission
  // alive, and far cheaper than the merged geometry's silent ~40% loss.
  //
  // Re-emission from the wire's TOP face is still lost, because there the wire
  // IS a daughter (of the cap): ~6% of re-emitted phonons, measured as above.
  G4LogicalVolume*   log_cap    = nullptr;
  G4VPhysicalVolume* phys_cap   = nullptr;
  G4LogicalVolume*   wireMother = log_world;
  G4double           wireLocalZ = wireZ;
  if (capAboveWire > 0.) {
    const G4double capThick = stripThickZ + capAboveWire;     // 43 nm box
    const G4double zCap     = halfSi + sio2Thick + capThick/2.;

    G4Box* solid_cap = new G4Box("SiO2CapSolid", halfXY, halfXY, capThick/2.);
    log_cap = new G4LogicalVolume(solid_cap, latticeMaterialSiO2, "SiO2CapLog");
    phys_cap = new G4PVPlacement(0, G4ThreeVector(0., 0., zCap),
                                 log_cap, "SiO2Cap", log_world, false, 0, true);
    log_cap->SetVisAttributes(
        new G4VisAttributes(G4Colour(1.0, 0.6, 0.2, 0.4)));  // darker gold

    // Same step limit as the thermal oxide, so both oxide volumes sample the
    // ionisation track identically ($RISQ_SIO2_MAX_STEP_NM covers both).
    G4UserLimits* limitsCap = new G4UserLimits();
    limitsCap->SetMaxAllowedStep(maxStepSiO2);
    limitsCap->SetUserMaxTime(maxTrackTime);
    log_cap->SetUserLimits(limitsCap);
    fgLimitsCap = limitsCap;

    // The wire sits at the bottom of the cap, so its underside still lies on
    // the 240 nm oxide at exactly the same global Z as without a cap.
    wireMother = log_cap;
    wireLocalZ = -capThick/2. + stripThickZ/2.;

#if RISQ_SPLIT_REGIONS
    sio2Region->AddRootLogicalVolume(log_cap);
#else
    stackRegion->AddRootLogicalVolume(log_cap);
#endif
    G4cout << "### Cap: SiO2 " << capAboveWire/nm << " nm over the wire ("
           << capThick/nm << " nm box, gaps filled), top face at z = "
           << (zCap + capThick/2.)/mm << " mm; wire nested inside it" << G4endl;
  } else {
    fgLimitsCap = nullptr;
    G4cout << "### Cap: NONE — wire top face is bare (vacuum)" << G4endl;
  }

  // MUST come after ALL fgLimits* are assigned. It sat before them until
  // 2026-09-08, so every SetUserMaxTime() call was skipped on a null pointer
  // and G4UserLimits stayed at the hard-coded 1 us while the stepping-action
  // cut moved. Invisible for cuts <= 1 us; for larger ones the stale 1 us
  // limit silently became the binding cut.
  ApplyTimeLimits();

  log_wire->SetVisAttributes(
      new G4VisAttributes(G4Colour(0.0, 1.0, 1.0, 0.5)));   // cyan

  G4VPhysicalVolume* phys_wire = new G4PVPlacement(
      0, G4ThreeVector(0., 0., wireLocalZ),
      log_wire, "WSiWire", wireMother, false, 0, true);

  // ── REGION 3 of 3 — the WSi wire. See RISQ_SPLIT_REGIONS. ─────────────────
#if RISQ_SPLIT_REGIONS
  // Region for the wire, so EM options can be scoped to it — in particular the
  // PAI model, which NanoW applies as AddPAIModel("all","WireRegion","pai").
  G4Region* wireRegion = new G4Region("WireRegion");
  wireRegion->AddRootLogicalVolume(log_wire);
#else
  stackRegion->AddRootLogicalVolume(log_wire);
  G4cout << "### DetectorConstruction: StackRegion += WSi wire"
         << "  (Si + SiO2 + WSi now share ONE region)" << G4endl;
#endif

  // ── Load and register Si lattice ──────────────────────────────────────────
  G4LatticeManager* LM = G4LatticeManager::GetLatticeManager();

  G4LatticeLogical* log_lat_Si = LM->LoadLattice(latticeMaterialSi, latticeNameSi);
  if (!log_lat_Si) {
    G4Exception("RISQTutorialDetectorConstruction::SetupGeometry",
                "LatticeLoadSi", FatalException,
                ("Could not load Si lattice: " + latticeNameSi).c_str());
  }
  G4LatticePhysical* phys_lat_Si = new G4LatticePhysical(log_lat_Si);
  phys_lat_Si->SetMillerOrientation(1, 0, 0);
  LM->RegisterLattice(phys_Si, phys_lat_Si);
  G4cout << "### Si layer lattice:   " << latticeNameSi
         << "  material: " << latticeMaterialSi->GetName() << G4endl;

  // ── Load and register SiO2 lattice (only if enabled) ──────────────────────
  if (sio2HasLattice) {
    G4LatticeLogical* log_lat_SiO2 = LM->LoadLattice(latticeMaterialSiO2,
                                                        latticeNameSiO2);
    if (!log_lat_SiO2) {
      G4Exception("RISQTutorialDetectorConstruction::SetupGeometry",
                  "LatticeLoadSiO2", FatalException,
                  ("Could not load SiO2 lattice: " + latticeNameSiO2).c_str());
    }
    G4LatticePhysical* phys_lat_SiO2 = new G4LatticePhysical(log_lat_SiO2);
    phys_lat_SiO2->SetMillerOrientation(1, 0, 0);
    LM->RegisterLattice(phys_SiO2, phys_lat_SiO2);
    G4cout << "### SiO2 layer lattice: " << latticeNameSiO2
           << "  material: " << latticeMaterialSiO2->GetName() << G4endl;

    // The cap is the same glass, so it gets its own physical lattice built from
    // the same logical lattice.
    if (phys_cap) {
      G4LatticePhysical* phys_lat_cap = new G4LatticePhysical(log_lat_SiO2);
      phys_lat_cap->SetMillerOrientation(1, 0, 0);
      LM->RegisterLattice(phys_cap, phys_lat_cap);
      G4cout << "### SiO2 cap lattice:   " << latticeNameSiO2 << G4endl;
    }
  } else {
    G4cout << "### SiO2 layer lattice: NONE (plain G4 material "
           << latticeMaterialSiO2->GetName()
           << ", no G4CMP transport in oxide)" << G4endl;
  }

  // ── Boundary surfaces ─────────────────────────────────────────────────────
  // Si bottom face / world: diffuse reflection
  new G4CMPLogicalBorderSurface("border_Si_world_bot",
                                  phys_Si, fWorldPhys, fSiVacuumInterface);

  // SiO2 top face / world: diffuse reflection
  new G4CMPLogicalBorderSurface("border_SiO2_world_top",
                                  phys_SiO2, fWorldPhys, fSiVacuumInterface);

  // SiO2 / WSi microwire: absorbing, instrumented. This is the boundary the
  // INDIRECT (substrate -> phonon -> wire) channel is measured at.
  //
  // One entry covers EVERY face the two volumes share: G4CMP looks surfaces up
  // by the ordered pair of physical volumes (G4CMPLogicalBorderSurface.cc:78-83),
  // never by face. With a cap that is the wire's underside, top and 3 nm edges.
  // No wire -> oxide entry is needed: the wire has no lattice, so no phonon is
  // ever tracked inside it.
  new G4CMPLogicalBorderSurface("border_SiO2_WSiWire",
                                  phys_SiO2, phys_wire, fSiO2WSiInterface);

  // Si/SiO2 interface: fully transmissive — phonons cross freely.
  // G4CMP transmits phonons by default when no absorption/reflection is set.
  // pAbsProb=0, pReflProb=0, pSpecProb=0 → full transmission.
  /*G4CMPSurfaceProperty* siSio2Interface = new G4CMPSurfaceProperty(
      "Si_SiO2_Interface",
      0.0, 0.0, 0.0, 0.0,   // qAbsProb, qReflProb, eMinK, hMinK
      0.0, 0.0, 0.0, 0.0,   // pAbsProb, pReflProb, pSpecProb, pMinK
      0.0, 0.0);             // qpAbsProb, qpReflProb

  // Register both directions so phonons cross in either direction
  new G4CMPLogicalBorderSurface("border_Si_to_SiO2",
                                  phys_Si, phys_SiO2, siSio2Interface);
  new G4CMPLogicalBorderSurface("border_SiO2_to_Si",
                                  phys_SiO2, phys_Si, siSio2Interface);
    */                              
  if (sio2HasLattice) {
// ── Si/SiO2 interface — FULLY TRANSMISSIVE, AND THAT IS ALL IT IS ──────────
  //
  // CORRECTION 2026-09-01. An earlier comment here claimed "G4CMP automatically
  // handles acoustic impedance mismatch refraction when absorption and
  // reflection probabilities are set to zero." THAT IS FALSE. Verified: a grep
  // of the whole G4CMP library for impedance / acoustic mismatch / AMM / DMM /
  // Snell / critical angle returns NOTHING. There is no AMM, no DMM, and no
  // impedance calculation anywhere in G4CMP.
  //
  // What actually happens at a boundary is a fixed decision chain of
  // USER-SUPPLIED PROBABILITIES (G4CMPBoundaryUtils.cc:818-834), in this order:
  //   electrode? -> absProb? -> max reflections? -> reflProb? -> else TRANSMIT.
  // Transmission is never computed, only left over. And G4CMPPhononBoundary-
  // Process::DoTransmission opens with the comment "SIMPLEST POSSIBLE
  // IMPLEMENTATION -- PHYSICS IS NOT NECESSARILY RIGHT" (:695) and carries the
  // wavevector across unchanged "by aphysical fiat" (:723). So there is no
  // refraction of k, no critical angle, and no L<->T mode conversion; only the
  // group velocity is re-derived from the new lattice.
  //
  // CONSEQUENCE FOR THIS SURFACE: with pAbsProb=0 and pReflProb=0 every phonon
  // transmits unconditionally, with no angle, frequency or impedance weighting.
  // This is a perfectly transparent window, not a modelled interface. The
  // pSpecProb=0.85 below is therefore DEAD CODE: specularity only applies to
  // reflections, and with reflProb=0 a reflection never happens here.
  //
  // If Si/SiO2 transmission ever needs to be physical, it must be a hand
  // computed AMM/DMM coefficient supplied as reflProb. See
  // docs/g4cmp-limitations.md section 3.
  G4CMPSurfaceProperty* siSio2Interface = new G4CMPSurfaceProperty(
      "Si_SiO2_LithoInterface",
      0.0, 0.0, 0.0, 0.0,   // qAbsProb, qReflProb, eMinK, hMinK (Ignore charges)
      0.0, 0.0, 0.85, 0.0,  // pAbsProb=0, pReflProb=0, pSpecProb=0.85, pMinK
      0.0, 0.0);            // qpAbsProb, qpReflProb

  // Register both directions so phonons cross the boundary either way
  new G4CMPLogicalBorderSurface("border_Si_to_SiO2",
                                phys_Si, phys_SiO2, siSio2Interface);
  new G4CMPLogicalBorderSurface("border_SiO2_to_Si",
                                phys_SiO2, phys_Si, siSio2Interface);

  // ── Cap surfaces (only when the cap exists) ────────────────────────────────
  // One entry per ORDERED PAIR of physical volumes; it then covers every face
  // those two volumes share (G4CMPLogicalBorderSurface.cc:78-83). A missing
  // entry does not fail loudly: the phonon crosses unhandled and is killed.
  if (phys_cap) {
    // 240 nm oxide <-> cap: glass on glass, fully transparent both ways.
    G4CMPSurfaceProperty* oxideCapInterface = new G4CMPSurfaceProperty(
        "SiO2_SiO2Cap_Interface",
        0.0, 0.0, 0.0, 0.0,   // charges: ignored
        0.0, 0.0, 0.0, 0.0,   // pAbsProb=0, pReflProb=0 -> always transmit
        0.0, 0.0);
    new G4CMPLogicalBorderSurface("border_SiO2_to_Cap",
                                  phys_SiO2, phys_cap, oxideCapInterface);
    new G4CMPLogicalBorderSurface("border_Cap_to_SiO2",
                                  phys_cap, phys_SiO2, oxideCapInterface);
    // Cap top and side faces / world: diffuse reflection, like every free face.
    new G4CMPLogicalBorderSurface("border_Cap_world",
                                  phys_cap, fWorldPhys, fSiVacuumInterface);
    // Cap -> wire: the same electrode as oxide -> wire, so collection from the
    // top face and the 3 nm edges behaves exactly like collection from below.
    new G4CMPLogicalBorderSurface("border_Cap_WSiWire",
                                  phys_cap, phys_wire, fSiO2WSiInterface);
  }
  } else {
    // No lattice in the oxide: phonons cannot be transmitted into it.
    // Treat the Si→SiO2 face like the other outer faces (diffuse
    // reflection). No SiO2→Si surface is needed since no G4CMP
    // particles exist inside the oxide.
    new G4CMPLogicalBorderSurface("border_Si_to_SiO2",
                                  phys_Si, phys_SiO2, fSiVacuumInterface);
  }
                                  

  // ── Sensitive detector ────────────────────────────────────────────────────
  G4SDManager* SDman = G4SDManager::GetSDMpointer();
  if (!fSuperconductorSensitivity)
    fSuperconductorSensitivity = new RISQTutorialSensitivity("PhononElectrode");
  SDman->AddNewDetector(fSuperconductorSensitivity);
  log_wire->SetSensitiveDetector(fSuperconductorSensitivity);
  // A hit is recorded in the volume the phonon is killed FROM (the pre-step
  // volume), so every lattice volume touching the wire must carry the SD, or its
  // collected phonons are absorbed correctly and then silently missing from
  // RISQTutorial_hits.txt.
  if (sio2HasLattice) log_SiO2->SetSensitiveDetector(fSuperconductorSensitivity);
  if (sio2HasLattice && log_cap) log_cap->SetSensitiveDetector(fSuperconductorSensitivity);
  
  
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4CMPSurfaceProperty* RISQTutorialDetectorConstruction::fgWireSurface = nullptr;
G4UserLimits* RISQTutorialDetectorConstruction::fgLimitsSi   = nullptr;
G4UserLimits* RISQTutorialDetectorConstruction::fgLimitsSiO2 = nullptr;
G4UserLimits* RISQTutorialDetectorConstruction::fgLimitsWire = nullptr;
G4UserLimits* RISQTutorialDetectorConstruction::fgLimitsCap  = nullptr;

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialDetectorConstruction::ApplyCollectionParameters()
{
  const G4double refl = RISQTutorialConfigManager::GetWireReflProb();
  const G4double absp = RISQTutorialConfigManager::GetFilmAbsorption();

  if (fgWireSurface) {
    auto mpt = fgWireSurface->GetPhononMaterialPropertiesTablePointer();
    mpt->AddConstProperty("reflProb",       refl, true);
    mpt->AddConstProperty("filmAbsorption", absp, true);
  }

  G4cout << "### Wire phonon collection: reflProb = " << refl
         << ", filmAbsorption = " << absp << G4endl;

  // Two independent ways to collect nothing, so warn about each separately.
  if (absp <= 0.0) {
    G4cout << "###   -> filmAbsorption = 0: the sensor absorbs NOTHING, so no "
           << "phonon is ever collected at the wire." << G4endl;
  }
  // The electrode is tested BEFORE reflProb in G4CMPBoundaryUtils, so
  // reflProb = 1 does NOT block collection — it only stops phonons entering
  // the film's bulk. Keep it at 1 while the wire carries no lattice: any
  // transmission attempt into a lattice-less volume is a hard
  // FatalException (PhononBoundary001), verified by running it.
  if (refl < 1.0) {
    G4cout << "### WARNING: wireReflProb < 1 with no lattice on the wire will "
           << "abort the run (PhononBoundary001)." << G4endl;
  }
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

// ⚠ G4UserLimits/maxTrackTime IS NEARLY INERT ON PHONONS. G4UserSpecialCuts
// converts remaining time to a step length using beta = p/E, and G4CMP phonons
// have PDG mass 0, so beta = 1: it allows ~300 m where the longest real phonon
// step is 11.8 mm — 2.5e4 x too permissive, so it never truncates a step.
// Measured: only 0.69% of tracks end within 1 ns of the limit.
// The stepping-action cut is the one that works. Set both; rely on that one.
void RISQTutorialDetectorConstruction::ApplyTimeLimits()
{
  const G4double t = RISQTutorialConfigManager::GetMaxTrackTime();

  if (fgLimitsSi)   fgLimitsSi->SetUserMaxTime(t);
  if (fgLimitsSiO2) fgLimitsSiO2->SetUserMaxTime(t);
  if (fgLimitsWire) fgLimitsWire->SetUserMaxTime(t);
  if (fgLimitsCap)  fgLimitsCap->SetUserMaxTime(t);

  // Same value, not 1.1x: the G4UserLimits window almost never fires, so giving
  // it headroom would only widen the gap between the nominal and the real cut.
  RISQTutorialSteppingAction::SetMaxGlobalTime(t);

  G4cout << "### Time cut: " << t/CLHEP::nanosecond
         << " ns (enforced by the stepping action; G4UserLimits is near-inert"
         << " on phonons)" << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialDetectorConstruction::AttachPhononSensor(
    G4CMPSurfaceProperty* surfProp)
{
  if (!surfProp) return;

  // NB the trailing "true" is required: these are G4CMP-specific keys that
  // Geant4 10.7's G4MaterialPropertiesTable does not know, and AddConstProperty
  // throws a fatal mat207 unless createNewKey is set. This never showed up
  // before because nothing called this function.
  //
  // CAVEAT: these are NIOBIUM values, inherited from the SNSPDHighEnergy donor
  // (DetectorConstruction.cc:871-875), NOT aluminium and NOT WSi:
  //   gapEnergy      1.6 meV   donor: "Nuss and Goossen mention that Nb has a
  //                            delta value closer to this"
  //   phononLifetime 4.17 ps   donor: "Kaplan paper says 242ps for Al, same
  //                            table says 4.17ps ... for Nb"
  //   vSound         3.48 km/s donor: "True for room temperature, probably good
  //                            to 10%ish - should follow up"
  // For reference G4CMP's own Al example (G4CMPKaplanQP.cc header) uses
  // gapEnergy 173.7 ueV and phononLifetime 242 ps — an order of magnitude apart,
  // so the Al/Nb distinction is not cosmetic.
  //
  // gapEnergy is now set from BCS for OUR device (see below). phononLifetime and
  // vSound are still the donor's Niobium values -- see docs/TODO.md A2/A3 before
  // touching phononLifetime, because the obvious literature number is the wrong
  // Kaplan constant and would collapse collection to ~0.
  // phononLifetimeSlope 0.29 and lowQPLimit 3. are G4CMP's generic defaults.
  //
  // filmAbsorption is used by G4CMP as a bare probability — G4CMPPhononElectrode
  // .cc does literally "G4UniformRand() < filmAbsorption", with no energy or
  // angle dependence and nothing derived from acoustic impedance. It is a
  // calibration knob, not a computed quantity, so it is exposed to macros via
  // /g4cmp/filmAbsorption rather than hard-coded here.
  auto sensorProp = surfProp->GetPhononMaterialPropertiesTablePointer();
  sensorProp->AddConstProperty("filmAbsorption",
                               RISQTutorialConfigManager::GetFilmAbsorption(), true);
  // Was 90 nm, copied from the tutorial's aluminium sensor. Our wire is 3 nm.
  sensorProp->AddConstProperty("filmThickness",       4.7*CLHEP::nm,             true);
  // BCS: Delta = 1.764 * k_B * Tc. Tc = 2.8 K is the measured value for THIS
  // stack (3 nm WSi on 240 nm oxide on Si; Pena et al., JINST 20 P03001 (2025),
  // arXiv:2410.00251), giving Delta = 0.426 meV and a 2*Delta collection
  // threshold of 0.85 meV. The previous 1.6 meV was the donor's NIOBIUM value,
  // 3.7x too large, which excluded most of the phonon spectrum from collection.
  // Sanity check on BCS here: Zhang et al. measure Delta(0) = 0.58-0.61 meV at
  // Tc ~ 3.9 K, and 1.764*k_B*3.9 K = 0.59 meV. The relation holds for WSi.
  // The 4.7 nm device (Wang et al., arXiv:2510.11725) has Tc = 1.85 K instead,
  // i.e. Delta = 0.281 meV -- change this if modelling that geometry.
  sensorProp->AddConstProperty("gapEnergy",           0.281e-3*CLHEP::eV,       true);
  sensorProp->AddConstProperty("lowQPLimit",          3.,                       true);
  sensorProp->AddConstProperty("phononLifetime",      160*CLHEP::ps,           true);
  sensorProp->AddConstProperty("phononLifetimeSlope", 0.29,                     true);
  sensorProp->AddConstProperty("vSound",              3.2*CLHEP::km/CLHEP::s, true);
  sensorProp->AddConstProperty("subgapAbsorption",    0.0,                      true);

  surfProp->SetPhononElectrode(new G4CMPPhononElectrode);
}
