/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// Run action — opens/closes phonon_steps.root using G4RootAnalysisManager.
// G4RootAnalysisManager writes ROOT binary format natively; no external
// ROOT installation required. Output is ~10x smaller than text and
// ~5x faster to write due to buffering and compression.
//
// NOTE: ntuple must be created AFTER OpenFile() to avoid uninitialized
// ROOT buffer crash (vector::reserve) on the first AddNtupleRow call.

#include "RISQTutorialRunAction.hh"
#include "RISQTutorialSteppingAction.hh"   // ReducedNtuple() -- schema selector
#include "G4RootAnalysisManager.hh"
#include "G4Run.hh"
#include "globals.hh"

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

RISQTutorialRunAction::RISQTutorialRunAction()
{
  // Constructor intentionally empty.
  // Ntuple schema is defined in BeginOfRunAction, after OpenFile(),
  // so ROOT buffers are properly initialized before any Fill calls.
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

RISQTutorialRunAction::~RISQTutorialRunAction() {;}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialRunAction::BeginOfRunAction(const G4Run*)
{
  auto am = G4RootAnalysisManager::Instance();
  am->SetVerboseLevel(1);

  // Open file first — ntuple creation must follow OpenFile()
  am->OpenFile("phonon_steps");   // produces phonon_steps.root

  // ── Define TTree "Steps" (ntuple ID = 0) ──────────────────────────────────
  // ptype encoding:
  //   1=phononL  2=phononTF  3=phononTS
  //   4=G4CMPDriftElectron  5=G4CMPDriftHole
  //   6=e-  7=e+  8=gamma  9=proton  10=neutron
  //   11=pi+  12=pi-  13=pi0  14=kaon+  15=kaon-
  //   16=mu+  17=mu-  99=other
  //
  // procID encoding:
  //   1=phononScattering  2=phononDownconversion  3=PhononBoundary
  //   4=Transportation    5=UserSpecialCut        6=TrackLimiter
  //   7=PolycrystalElastic 8=scPairBreaking       0=other
  //   9=TIME CUT: track killed by the stepping action's time limit. Its edep_eV
  //     INCLUDES the remaining kinetic energy, which the cut throws away — so
  //     summing edep over procID 9 gives the energy lost to the time window.
  //   NB 3 and 5 are near-empty in practice: reflections are attributed to
  //     Transportation, and UserSpecialCut barely fires on phonons.

  // ── Schema depends on $RISQ_NTUPLE_MODE ───────────────────────────────────
  // Measured on a 4.26 GB full-mode file: the nine geometry branches (preX/Y/Z,
  // postX/Y/Z, stepLen and the two total-energy columns) carry 77% of the bytes,
  // because high-entropy doubles barely compress -- 7.4 bytes/row against 1.2-1.6
  // for the ID and energy columns, which repeat. The efficiency/arrival analysis
  // never reads any of them; they exist for the density plots and the animation,
  // and BOTH of those already require full mode. So reduced mode does not write
  // them at all. The columns it does write keep their names and relative order,
  // so every reader that asks for them by name works unchanged.
  const G4bool reduced = RISQTutorialSteppingAction::ReducedNtuple();

  am->CreateNtuple("Steps", reduced ? "Per-track birth/death rows"
                                    : "Phonon and primary step data");

  // Integer columns
  if (!reduced) am->CreateNtupleIColumn("run");   // full mode only: always 0 here
  am->CreateNtupleIColumn("event");
  am->CreateNtupleIColumn("trackID");
  am->CreateNtupleIColumn("ptype");

  // Pre-step point. Only the birth time and birth kinetic energy survive in
  // reduced mode -- the position is what the density plots want.
  if (!reduced) {
    am->CreateNtupleDColumn("preX_mm");
    am->CreateNtupleDColumn("preY_mm");
    am->CreateNtupleDColumn("preZ_mm");
    am->CreateNtupleDColumn("preE_eV");
  }
  am->CreateNtupleDColumn("preKE_eV");
  am->CreateNtupleDColumn("preT_ns");

  // Post-step point. postT_ns stays: on a death row it is when the track ended,
  // which is the diagnostic behind the "track end time" percentiles.
  if (!reduced) {
    am->CreateNtupleDColumn("postX_mm");
    am->CreateNtupleDColumn("postY_mm");
    am->CreateNtupleDColumn("postZ_mm");
    am->CreateNtupleDColumn("postE_eV");
    am->CreateNtupleDColumn("postKE_eV");
  }
  am->CreateNtupleDColumn("postT_ns");

  // Step quantities
  if (!reduced) am->CreateNtupleDColumn("stepLen_mm");
  am->CreateNtupleDColumn("edep_eV");

  // Process identifier
  am->CreateNtupleIColumn("procID");

  // Volume the step started in. Without this, in-wire deposition can only be
  // guessed from a Z cut, which cannot separate the 3 nm wire from the oxide
  // directly beneath it — and that separation IS the direct-vs-indirect split.
  // 0 = other/world, 1 = Si substrate, 2 = SiO2 layer, 3 = WSi microwire.
  am->CreateNtupleIColumn("volID");       // 19

  // Track provenance and statistical weight. Both are needed to turn raw step
  // counts into a physical collection efficiency:
  //   parentID  distinguishes a PRIMARY phonon (created by the energy
  //             partition off the charged shower) from a downconversion or
  //             scattering DAUGHTER. Summing birth energy over all tracks
  //             double-counts, because a daughter's energy is part of its
  //             parent's — only primaries measure the energy handed to the
  //             phonon system.
  //   weight    is 1/f from /g4cmp/producePhonons downsampling. Each surviving
  //             quantum stands for 1/f real ones and carries its true energy,
  //             so physical totals need edep * weight, not edep.
  am->CreateNtupleIColumn("parentID");    // 20
  am->CreateNtupleDColumn("weight");      // 21
  //   nBounces  counts fGeomBoundary crossings on this track so far. It is only
  //             meaningful on a track's LAST row, where it is the total. It
  //             exists because the reduced ntuple mode (the default; see
  //             $RISQ_NTUPLE_MODE) drops the intermediate steps that the old
  //             pre/post-Z heuristic used to count, and counting on the step
  //             status is anyway more honest -- that heuristic could not tell a
  //             reflection from a transmission.
  am->CreateNtupleIColumn("nBounces");    // 22

  am->FinishNtuple();

  G4cout << "### RunAction: phonon_steps.root opened" << G4endl;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialRunAction::EndOfRunAction(const G4Run*)
{
  auto am = G4RootAnalysisManager::Instance();
  am->Write();
  am->CloseFile();
  G4cout << "### RunAction: phonon_steps.root written and closed" << G4endl;
}
