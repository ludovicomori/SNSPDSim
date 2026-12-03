/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file RISQTutorialPhysicsList.cc
/// \brief Maximum-fidelity physics list for RISQTutorial.
///
/// ┌─────────────────────────────────────────────────────────────────────┐
/// │  OVERKILL MODE — expect 10–50× slower than default FTFP_BERT        │
/// │    120 GeV proton   → FTFP_BERT_HP hadronic                        │
/// │    MeV delta-e      → Penelope EM (accurate to ~50 eV in Si/SiO2)  │
/// │    keV fluorescence → SetFluo + SetPixe                            │
/// │    ~90 eV Auger     → SetAuger + SetAugerCascade                   │
/// │    50 eV floor      → SetMinEnergy + SetEnergyRange (50 eV)        │
/// │    meV phonons      → G4CMPPhysics                                 │
/// │                                                                     │
/// │  NOTE: G4EmDNA models require G4_WATER and crash in Geant4 10.7    │
/// │  on non-water materials. Penelope + 1 nm cuts is the correct        │
/// │  approach for Si/SiO2 and gives equivalent accuracy.               │
/// └─────────────────────────────────────────────────────────────────────┘

#include "RISQTutorialPhysicsList.hh"
#include "RISQTutorialConfigManager.hh"       // /g4cmp/paiMode, /g4cmp/paiParticles
#include "RISQTutorialDetectorParameters.hh"  // RISQ_SPLIT_REGIONS

// ── G4CMP ─────────────────────────────────────────────────────────────────
#include "G4CMPPhysics.hh"

// ── EM: Penelope ──────────────────────────────────────────────────────────
#include "G4EmPenelopePhysics.hh"
#include "G4EmExtraPhysics.hh"
#include "G4EmParameters.hh"

// ── Optical photons ───────────────────────────────────────────────────────
#include "G4OpticalPhysics.hh"

// ── Hadronic ──────────────────────────────────────────────────────────────
#include "G4HadronElasticPhysicsHP.hh"
#include "G4HadronPhysicsFTFP_BERT_HP.hh"
#include "G4StoppingPhysics.hh"
#include "G4IonPhysics.hh"
#include "G4IonElasticPhysics.hh"

// ── Decay ─────────────────────────────────────────────────────────────────
#include "G4DecayPhysics.hh"
#include "G4RadioactiveDecayPhysics.hh"

// ── Neutron ───────────────────────────────────────────────────────────────
#include "G4NeutronTrackingCut.hh"

// ── Step limiter ──────────────────────────────────────────────────────────
#include "G4StepLimiterPhysics.hh"

// ── Region / cuts ─────────────────────────────────────────────────────────
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4ProductionCuts.hh"
#include "G4ProductionCutsTable.hh"

// ── Units ─────────────────────────────────────────────────────────────────
#include "G4SystemOfUnits.hh"
#include "G4UnitsTable.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

RISQTutorialPhysicsList::RISQTutorialPhysicsList()
  : G4VModularPhysicsList()
{
  SetVerboseLevel(1);

  RegisterPhysics(new G4EmPenelopePhysics());
  RegisterPhysics(new G4EmExtraPhysics());
  RegisterPhysics(new G4OpticalPhysics());
  RegisterPhysics(new G4DecayPhysics());
  RegisterPhysics(new G4RadioactiveDecayPhysics());
  RegisterPhysics(new G4HadronElasticPhysicsHP());
  RegisterPhysics(new G4HadronPhysicsFTFP_BERT_HP());
  RegisterPhysics(new G4StoppingPhysics());
  RegisterPhysics(new G4IonPhysics());
  RegisterPhysics(new G4IonElasticPhysics());
  RegisterPhysics(new G4NeutronTrackingCut());
  RegisterPhysics(new G4StepLimiterPhysics());
  RegisterPhysics(new G4CMPPhysics());   // must be last
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

RISQTutorialPhysicsList::~RISQTutorialPhysicsList() {}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialPhysicsList::SetCuts()
{
  // Physical defaults; overridable per run with the standard Geant4 macro
  // commands (no rebuild): "/run/setCut <v> <unit>" for the global cut and
  // "/run/setCutForRegion SiO2Region <v> <unit>" for the oxide, issued after
  // /run/initialize.
  const G4double cutGlobal = 10.*nm;   // well below the minimum step (sio2Thick/4 = 60 nm)
  const G4double cutSiO2   = 1.*nm;

  SetCutValue(cutGlobal, "gamma");
  SetCutValue(cutGlobal, "e-");
  SetCutValue(cutGlobal, "e+");
  SetCutValue(cutGlobal, "proton");

#if RISQ_SPLIT_REGIONS
  // SiO2 region cut — resolves Auger electron ranges (~3–5 nm in SiO2).
  // Penelope tracks electrons down to our 50 eV floor (ranges ~1–5 nm in
  // SiO2, density 2.2 g/cm³), so the default 1 nm is the physically
  // meaningful limit — below this, energy is deposited locally anyway.
  // NB in practice the floor, not this length, sets the real threshold:
  // see the emMin note in ConstructProcess() below.
  G4Region* sio2Region =
      G4RegionStore::GetInstance()->GetRegion("SiO2Region", false);
  if (sio2Region) {
    G4ProductionCuts* cuts = new G4ProductionCuts();
    cuts->SetProductionCut(cutSiO2, "gamma");
    cuts->SetProductionCut(cutSiO2, "e-");
    cuts->SetProductionCut(cutSiO2, "e+");
    cuts->SetProductionCut(cutSiO2, "proton");
    sio2Region->SetProductionCuts(cuts);
    G4cout << "### PhysicsList: SiO2Region production cut = "
           << G4BestUnit(cutSiO2, "Length") << G4endl;
  } else {
    G4cout << "### PhysicsList: SiO2Region not found — global cut "
           << G4BestUnit(cutGlobal, "Length") << " applies everywhere" << G4endl;
  }
#else
  // One region for the whole stack, so there is no per-layer cut to set here —
  // StackRegion's cuts are assigned in RISQTutorialDetectorConstruction and are
  // identical to cutGlobal. This loses nothing: measured in the couple table of
  // outputs/20260901-164914_throwProton_collect_abs1_nominal, the 1 nm oxide cut
  // and the 10 nm global cut BOTH converted to the same 50 eV threshold for
  // gamma/e-/e+, because the emMin floor below dominates. cutSiO2 is retained
  // for the RISQ_SPLIT_REGIONS == 1 path.
  (void)cutSiO2;
  G4cout << "### PhysicsList: single StackRegion — no per-layer cut (the 1 nm"
         << " oxide cut was inert; emMin sets the real 50 eV threshold)"
         << G4endl;
#endif
  G4cout << "### PhysicsList: global production cut = "
         << G4BestUnit(cutGlobal, "Length") << G4endl;

  if (verboseLevel > 0) DumpCutValuesTable();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialPhysicsList::ConstructParticle()
{
  G4VModularPhysicsList::ConstructParticle();
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialPhysicsList::ConstructProcess()
{
  // ══════════════════════════════════════════════════════════════════════════
  // PAI — MUST be registered BEFORE the base ConstructProcess() below.
  //
  // Geant4 does not activate PAI lazily. G4EmPenelopePhysics::ConstructProcess()
  // ends by constructing a G4EmModelActivator, and that constructor calls
  // ActivatePAI() immediately if any regions are registered. So by the time the
  // base ConstructProcess() returns it is already too late — the models have
  // been attached (or not). This is also why /g4cmp/paiMode has to precede
  // /run/initialize, unlike every other /g4cmp/ command in our macros.
  //
  // What ActivatePAI() does per region (verified in the 10.7 source shipped in
  // the container, G4EmModelActivator.cc:390-491; the 11.2 library carries the
  // identical strings, so the code path is the same):
  //   - loops over every ionisation process, attaching one G4PAIModel (or
  //     G4PAIPhotModel) instance per (region, process) pair via AddEmModel.
  //     Multi-region PAI is therefore supported by construction.
  //   - a region name that does not exist yields "### WARNING:
  //     ActivatePAI::GetRegion fails to find <name>" and is SKIPPED, not fatal.
  //     (NanoW has exactly this silent no-op: physics.cc:45 asks for
  //     "substrateRegion", which construction.cc:445 leaves commented out. Its
  //     PAI has only ever been active on one region — but that one region holds
  //     the wire AND the substrate AND the oxide, so the physics it ran is the
  //     same "whole stack" configuration we set up here.)
  //   - PAI is applied only ABOVE a per-process floor: 50 keV for hIoni,
  //     110 eV for eIoni, 5 keV for muIoni. Below the floor a G4BraggModel
  //     (G4MollerBhabhaModel for e-) is attached instead. A 50 keV sandbox
  //     proton therefore sits exactly ON the hIoni threshold and will see
  //     little or no PAI; at 120 GeV it is fully active.
  //
  // ⚠ INTERACTION WITH PENELOPE: our EM base is G4EmPenelopePhysics, not the
  // option4 base NanoW layers PAI over. With paiParticles = "all" (the default)
  // PAI also replaces Penelope's eIoni above 110 eV inside these three regions.
  // Set /g4cmp/paiParticles proton to keep Penelope's electron transport and
  // change only the proton's deposit structure — which is the actual question
  // in docs/sio2-modelling-decisions.md Q4.
  const G4String paiMode = RISQTutorialConfigManager::GetPAIMode();
  RISQTutorialConfigManager::LockPAI();   // later macro commands now warn

  if (paiMode != "off") {
    const G4String paiPart = RISQTutorialConfigManager::GetPAIParticles();
    G4EmParameters* pp = G4EmParameters::Instance();

    // The whole wire+substrate system, in ONE AddPAIModel call. Multi-region
    // PAI is the configuration we trust least, and a single region removes the
    // question entirely — see RISQ_SPLIT_REGIONS in
    // RISQTutorialDetectorParameters.hh for why it costs nothing.
#if RISQ_SPLIT_REGIONS
    const G4String paiRegions[] = { "WireRegion", "SiO2Region",
                                    "SubstrateRegion" };
#else
    const G4String paiRegions[] = { "StackRegion" };
#endif
    G4String paiWhere;
    for (const G4String& r : paiRegions) {
      pp->AddPAIModel(paiPart, r, paiMode);
      paiWhere += (paiWhere.empty() ? "" : " + ") + r;
    }

    G4cout << "### PhysicsList: PAI model '" << paiMode << "' for '" << paiPart
           << "' in " << paiWhere << G4endl;
    G4cout << "###   VERIFY: G4EmModelActivator should print one 'add <"
           << paiMode << "> model' line per region above"
           << " (/process/em/verbose 2)." << G4endl;
    G4cout << "###   NB PAI applies above 50 keV for hIoni / 110 eV for eIoni;"
           << " below that Geant4 substitutes Bragg/MollerBhabha." << G4endl;
  } else {
    G4cout << "### PhysicsList: PAI off (Penelope ionisation everywhere)"
           << G4endl;
  }

  G4VModularPhysicsList::ConstructProcess();

  // ── Atomic de-excitation: full cascade ────────────────────────────────────
  G4EmParameters* emParams = G4EmParameters::Instance();

  emParams->SetFluo(true);              // Si Kα X-ray (1.74 keV), O Kα (0.52 keV)
  emParams->SetAuger(true);            // Si L-shell Auger cascade (~90 eV)
  emParams->SetAugerCascade(true);     // full multi-step cascade
  emParams->SetPixe(true);             // proton-induced X-ray emission
  emParams->SetDeexcitationIgnoreCut(true); // de-excite even below 1 nm cut

  // ── Low-energy EM floor (emMin) ──────────────────────────────────────────
  // This is the physically DOMINANT knob for our fine cuts: at 1–10 nm range
  // cuts the energy-equivalent is below emMin, so emMin is the effective e-/γ
  // production threshold (both the 1 nm SiO2 and 10 nm Si cuts clamp to it).
  // Two coupled settings, mirroring NanoW's NANOW_CUT_EMIN_EV:
  //   - SetMinEnergy: lower edge of the EM loss / cross-section tables.
  //   - production-cut-table SetEnergyRange: the floor used to convert cut
  //     LENGTHS into energy thresholds. Without it a sub-keV cut is silently
  //     clamped up to Geant4's default ~990 eV floor (verified via dumpCouples).
  //
  // CHOICE = 50 eV (2026-07-23): this is Penelope's nominal validity floor, so
  // the transport physics stays inside the model's trusted range, and it is
  // much faster than a lower floor. Trade-off: it is coarser than NanoW's 25 eV
  // / an aggressive 10 eV, which resolve finer low-energy deposition in the thin
  // oxide at higher CPU cost and (below ~50 eV) into extrapolated physics.
  // NB: this floor does NOT threshold G4CMP phonons/charges — those are gated
  // by G4CMP's own band-gap / EminPhonons / EminCharges, independently.
  const G4double emMin = 50.*eV;
  emParams->SetMinEnergy(emMin);
  G4ProductionCutsTable::GetProductionCutsTable()->SetEnergyRange(emMin, 100.*TeV);

  // ICRU-90 (2014) stopping powers — more accurate than ICRU-49 for Si
  emParams->SetUseICRU90Data(true);

  // Safest MSC step limit — critical for correct transport in 240 nm SiO2
  emParams->SetMscStepLimitType(fUseSafetyPlus);

  emParams->SetVerbose(0);
  emParams->SetWorkerVerbose(0);

  G4cout << "### PhysicsList: Penelope EM active, Auger+Fluo+PIXE enabled, "
         << "MinEnergy = " << G4BestUnit(emMin, "Energy") << G4endl;
}
