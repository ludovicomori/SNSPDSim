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
  const G4double cutGlobal = 10.*nm;   // half the minimum step (sio2Thick/4 = 70 nm)
  const G4double cutSiO2   = 1.*nm;

  SetCutValue(cutGlobal, "gamma");
  SetCutValue(cutGlobal, "e-");
  SetCutValue(cutGlobal, "e+");
  SetCutValue(cutGlobal, "proton");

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

  // Safest MSC step limit — critical for correct transport in 280 nm SiO2
  emParams->SetMscStepLimitType(fUseSafetyPlus);

  emParams->SetVerbose(0);
  emParams->SetWorkerVerbose(0);

  G4cout << "### PhysicsList: Penelope EM active, Auger+Fluo+PIXE enabled, "
         << "MinEnergy = " << G4BestUnit(emMin, "Energy") << G4endl;
}
