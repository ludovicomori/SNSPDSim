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
//    |   [ SiO2 layer ]   280 nm  (proton enters here first)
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
#include "G4MultiUnion.hh"   // WSi meander: union of strips + turns
#include "G4Tubs.hh"         // WSi meander: half-annulus turns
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
  // Stoichiometric W:Si = 1:2 at 9.3 g/cm3. Real sputtered films are closer to
  // W_0.8 Si_0.2 and amorphous, so treat this as the donor's working
  // approximation rather than a measured composition.
  const G4double density_WSi = 9.3*g/cm3;
  fWSi = new G4Material("WSi", density_WSi, 2);
  fWSi->AddElement(nist->FindOrBuildElement("W"),  1);
  fWSi->AddElement(nist->FindOrBuildElement("Si"), 2);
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
  const G4double halfXY    = 5.000*mm;      // 10 x 10 mm lateral size

  const G4double siThick   = 525.0*um;      // Si substrate thickness
  const G4double sio2Thick =   0.280*um;    // SiO2 overlayer thickness (280 nm)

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
  // Max step: same rule in both layers — at least 20 steps across the layer's
  // OWN thickness. Applying the thin-oxide value to the 525 um substrate would
  // cost ~37,500 steps per crossing for no extra physics.
  const G4double maxStepSi   = siThick   / 20.;   // 26.25 um
  const G4double maxStepSiO2 = sio2Thick / 20.;   // 14 nm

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

  // ── 2a. Amorphous SiO2 (default — thermal oxide approximation) ────────────
  //    Cubic KV table approximation. Physically correct sound speeds.
  //const G4String latticeNameSiO2     = "SiO2_amorph";
  //G4Material*    latticeMaterialSiO2 = G4NistManager::Instance()
  //                                       ->FindOrBuildMaterial("G4_SILICON_DIOXIDE");

  // ── 2b. Alpha-quartz SiO2 ─────────────────────────────────────────────────
  //    Cubic KV table approximation. Correct for crystalline quartz substrates.
  
  const G4String latticeNameSiO2     = "SiO2_alpha";
  G4Material*    latticeMaterialSiO2 = G4NistManager::Instance()
                                         ->FindOrBuildMaterial("G4_SILICON_DIOXIDE");
  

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

  // ── SiO2 overlayer ────────────────────────────────────────────────────────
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

  // Region for the SiO2-specific production cut set in RISQTutorialPhysicsList.
  G4Region* sio2Region = new G4Region("SiO2Region");
  sio2Region->AddRootLogicalVolume(log_SiO2);
  G4cout << "### DetectorConstruction: SiO2Region created" << G4endl;

  G4cout << "### Limits: maxStep Si = " << maxStepSi/um << " um, SiO2 = "
         << maxStepSiO2/nm << " nm; maxTrackTime = "
         << maxTrackTime/CLHEP::nanosecond << " ns" << G4endl;

  // ══════════════════════════════════════════════════════════════════════════
  // LAYER 3 — WSi microwire meander (ported from SNSPDHighEnergy)
  //
  // A serpentine of straight strips running along X, stacked along Y and joined
  // at alternating ends by half-annulus turns, sitting on the SiO2 top face.
  // This is the volume where DIRECT ionisation is deposited, and the target
  // that substrate phonons must reach for the INDIRECT channel.
  //
  // Deviations from the donor, deliberate and worth knowing:
  //  * The donor folds its oxide thicknesses into one Si block and places the
  //    wire inside it. Here the Si and SiO2 layers are real, separate volumes,
  //    so the wire is placed in the world directly on the oxide. That gives a
  //    genuine SiO2 -> WSi boundary for phonon transport instead of a virtual one.
  //  * The donor spans a 1x1 mm die; this substrate is 10x10 mm, so the meander
  //    is a small device centred on a larger substrate — closer to the real
  //    test-beam sample, and it leaves substrate area for phonons to travel in.
  // ══════════════════════════════════════════════════════════════════════════
  const G4double wireLenX     = 0.900*mm;      // strip length along X
  const G4double stripWidthY  = 1500.*nm;      // strip width along Y
  const G4double stripThickZ  =    3.*nm;      // film thickness (Z)
  const G4double stripGapY    = 2250.*nm;      // gap between adjacent strips
  const G4double stripPitchY  = stripWidthY + stripGapY;   // 3750 nm

  // Number of strips. The donor uses 240 (spanning 0.9 mm). Each strip adds a
  // box plus a turn to a G4MultiUnion, and voxelisation cost grows with the
  // node count, so allow a cheap override for quick tests without a rebuild:
  //   RISQ_NUM_STRIPS=8 ./RISQTutorial ../G4Macros/foo.mac
  G4int numStrips = 240;
  if (const char* envStrips = std::getenv("RISQ_NUM_STRIPS")) {
    const G4int v = std::atoi(envStrips);
    if (v > 0) numStrips = v;
    else G4cout << "### WARNING: ignoring RISQ_NUM_STRIPS='" << envStrips
                << "' (not a positive integer)" << G4endl;
  }

  // Meander centred on the substrate; strip i sits at this Y.
  const G4double meanderSpanY = numStrips * stripPitchY;
  const G4double wireZ = halfSi + sio2Thick + stripThickZ/2.;   // on the oxide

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

  // The wire is only 3 nm thick, so it needs a far finer step than the layers
  // to resolve direct ionisation through it: same "20 steps across the
  // thickness" rule used above, which here means sub-angstrom steps.
  G4UserLimits* limitsWire = new G4UserLimits();
  limitsWire->SetMaxAllowedStep(stripThickZ/20.);
  limitsWire->SetUserMaxTime(maxTrackTime);
  log_wire->SetUserLimits(limitsWire);

  log_wire->SetVisAttributes(
      new G4VisAttributes(G4Colour(0.0, 1.0, 1.0, 0.5)));   // cyan

  G4VPhysicalVolume* phys_wire = new G4PVPlacement(
      0, G4ThreeVector(0., 0., wireZ),
      log_wire, "WSiWire", log_world, false, 0, true);

  // Region for the wire, so EM options can be scoped to it — in particular the
  // PAI model, which NanoW applies as AddPAIModel("all","WireRegion","pai").
  G4Region* wireRegion = new G4Region("WireRegion");
  wireRegion->AddRootLogicalVolume(log_wire);

  G4cout << "### Wire: " << numStrips << " strips, "
         << wireLenX/mm << " x " << stripWidthY/nm << " nm x "
         << stripThickZ/nm << " nm, pitch " << stripPitchY/nm
         << " nm, spanning " << meanderSpanY/mm << " mm in Y" << G4endl;
  if (meanderSpanY > 2.*halfXY) {
    G4cout << "### WARNING: meander span " << meanderSpanY/mm
           << " mm exceeds the substrate width " << 2.*halfXY/mm
           << " mm — reduce RISQ_NUM_STRIPS" << G4endl;
  }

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
// ── Bound Lithographic Interface (Acoustic Mismatch Model) ─────────────────
  // A real bonded surface reflects, transmits, and scatters based on frequency.
// ── Bound Lithographic Interface (Standard G4CMP API) ─────────────────────
  // G4CMP automatically handles acoustic impedance mismatch refraction when 
  // absorption and reflection probabilities are set to zero.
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
  } else {
    // No lattice in the oxide: phonons cannot be transmitted into it.
    // Treat the Si→SiO2 face like the other outer faces (diffuse
    // reflection). No SiO2→Si surface is needed since no G4CMP
    // particles exist inside the oxide.
    new G4CMPLogicalBorderSurface("border_Si_to_SiO2",
                                  phys_Si, phys_SiO2, fSiVacuumInterface);
  }
                                  

  // ── Sensitive detector ────────────────────────────────────────────────────
  // RISQTutorialSensitivity::IsHit() already selects exactly what the INDIRECT
  // channel needs — a phononL/TF/TS killed at a geometric boundary with a
  // non-zero non-ionizing deposit. It was attached only to log_Si, inherited
  // from the tutorial's qubit-chip geometry where the substrate face WAS the
  // readout. On this device the readout is the microwire, so attach it there.
  //
  // ATTACH TO THE PROPAGATION MEDIUM, NOT THE FILM. Geant4 invokes an SD for
  // the volume a step OCCURS IN (the pre-step volume). A phonon absorbed on the
  // wire is still travelling in the oxide when it dies: measured, 409 of 2129
  // phonon tracks ended with pre-step volume SiO2 and ZERO ended in the wire.
  // Attaching only to log_wire therefore produced an empty hit file. This is
  // also why G4CMP's own phonon example attaches its sensitivity to the crystal
  // rather than to the electrode.
  //
  // log_wire is kept attached too: harmless, and it catches any phonon that
  // does get inside the film if a lattice is ever registered there.
  //
  // Attribution: G4CMP::FillHit records no volume on a G4CMPElectrodeHit, so
  // hits cannot be labelled by volume in the output. That is acceptable ONLY
  // because the wire interface is the sole absorbing surface in this geometry —
  // every other surface has pAbsProb = 0 and carries no electrode, and IsHit
  // additionally demands a non-zero non-ionizing deposit. If a second absorber
  // is ever added, this collapses and needs a separate named SD instance.
  G4SDManager* SDman = G4SDManager::GetSDMpointer();
  if (!fSuperconductorSensitivity)
    fSuperconductorSensitivity = new RISQTutorialSensitivity("PhononElectrode");
  SDman->AddNewDetector(fSuperconductorSensitivity);
  log_wire->SetSensitiveDetector(fSuperconductorSensitivity);
  if (sio2HasLattice) log_SiO2->SetSensitiveDetector(fSuperconductorSensitivity);
  log_Si->SetSensitiveDetector(fSuperconductorSensitivity);
  
  
  
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

G4CMPSurfaceProperty* RISQTutorialDetectorConstruction::fgWireSurface = nullptr;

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
  // WSi (Tc ~ 3.4 K) wants a gap nearer 1.4 meV. Replace before any collection
  // efficiency from this sensor is quoted as physics.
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
  sensorProp->AddConstProperty("filmThickness",       3.*CLHEP::nm,             true);
  sensorProp->AddConstProperty("gapEnergy",           1.6e-3*CLHEP::eV,         true);
  sensorProp->AddConstProperty("lowQPLimit",          3.,                       true);
  sensorProp->AddConstProperty("phononLifetime",      4.17*CLHEP::ps,           true);
  sensorProp->AddConstProperty("phononLifetimeSlope", 0.29,                     true);
  sensorProp->AddConstProperty("vSound",              3.480*CLHEP::km/CLHEP::s, true);
  sensorProp->AddConstProperty("subgapAbsorption",    0.0,                      true);

  surfProp->SetPhononElectrode(new G4CMPPhononElectrode);
}
