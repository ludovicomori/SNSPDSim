/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// Stepping action — fills ROOT ntuple with every step and kills tracks
// whose post-step global time exceeds fgMaxGlobalTime.

#include "RISQTutorialSteppingAction.hh"
#include "G4RootAnalysisManager.hh"
#include "G4Step.hh"
#include "G4Track.hh"
#include "G4StepPoint.hh"
#include "G4RunManager.hh"
#include "G4LogicalVolume.hh"
#include "G4VPhysicalVolume.hh"
#include "G4Run.hh"
#include "globals.hh"
#include <cstdlib>   // getenv, for $RISQ_NTUPLE_MODE

// ── Time cut ──────────────────────────────────────────────────────────────────
// THE time cut for phonons: G4UserLimits/maxTrackTime does not work on them
// (see RISQTutorialDetectorConstruction::ApplyTimeLimits). Set via
// /g4cmp/maxTrackTime or $RISQ_MAX_TRACK_TIME_NS.
//
// Sizing: transverse sound speed in Si is 5.4 um/ns, so one 525 um crossing is
// ~97 ns. 1 us gives ~10 crossings — ballistic arrival plus several boundary
// reflections. (An earlier note here read 5400 m/s as ~5 mm/ns, 1000x too fast.)
//
// Fires only at the END of a step, and phonon steps run to ~2 us, so the cut
// overshoots: measured median track end 1018.7 ns against a 1000 ns limit.
G4double RISQTutorialSteppingAction::fgMaxGlobalTime = 1000.0 * CLHEP::ns;
G4int    RISQTutorialSteppingAction::fgBounces = 0;

// Read once, on first use. "full" restores the every-step behaviour; anything
// else (including unset) gives the reduced birth/death schema.
G4bool RISQTutorialSteppingAction::ReducedNtuple() {
  static const G4bool reduced = []{
    const char* m = std::getenv("RISQ_NTUPLE_MODE");
    const G4bool full = (m && G4String(m) == "full");
    G4cout << "### Ntuple mode: " << (full ? "FULL (every step)"
                                           : "REDUCED (birth + death per track)")
           << "   [$RISQ_NTUPLE_MODE]" << G4endl;
    return !full;
  }();
  return reduced;
}

void RISQTutorialSteppingAction::SetMaxGlobalTime(G4double t) {
  fgMaxGlobalTime = t;
}

G4double RISQTutorialSteppingAction::GetMaxGlobalTime() {
  return fgMaxGlobalTime;
}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

RISQTutorialSteppingAction::RISQTutorialSteppingAction()
{
  // Deliberately does NOT print the time cut: this ctor runs before
  // ApplyTimeLimits(), so it would report the default and contradict the
  // authoritative "### Time cut:" line. One source of truth in geometry.txt.
  G4cout << "### SteppingAction: writing steps to ROOT ntuple" << G4endl;
}

RISQTutorialSteppingAction::~RISQTutorialSteppingAction() {;}

//....oooOO0OOooo........oooOO0OOooo........oooOO0OOooo........oooOO0OOooo....

void RISQTutorialSteppingAction::UserSteppingAction(const G4Step* step)
{
  G4String pname = step->GetTrack()
                       ->GetParticleDefinition()
                       ->GetParticleName();

  // Debug: print first occurrence of each particle type seen
  if (fSeenParticles.find(pname) == fSeenParticles.end()) {
    G4cout << "### SteppingAction: first step for particle: "
           << pname << G4endl;
    fSeenParticles.insert(pname);
  }

  // ── Map particle name → integer type ──────────────────────────────────────
  G4int ptype = 0;
  if      (pname == "phononL")             ptype = 1;
  else if (pname == "phononTF")            ptype = 2;
  else if (pname == "phononTS")            ptype = 3;
  else if (pname == "G4CMPDriftElectron")  ptype = 4;
  else if (pname == "G4CMPDriftHole")      ptype = 5;
  else if (pname == "e-")                  ptype = 6;
  else if (pname == "e+")                  ptype = 7;
  else if (pname == "gamma")               ptype = 8;
  else if (pname == "proton")              ptype = 9;
  else if (pname == "neutron")             ptype = 10;
  else if (pname == "pi+")                 ptype = 11;
  else if (pname == "pi-")                 ptype = 12;
  else if (pname == "pi0")                 ptype = 13;
  else if (pname == "kaon+")              ptype = 14;
  else if (pname == "kaon-")              ptype = 15;
  else if (pname == "mu+")                ptype = 16;
  else if (pname == "mu-")                ptype = 17;
  else                                     ptype = 99;

  // ── Collect step data ──────────────────────────────────────────────────────
  const G4StepPoint* pre  = step->GetPreStepPoint();
  const G4StepPoint* post = step->GetPostStepPoint();

  G4int runNo   = G4RunManager::GetRunManager()
                    ->GetCurrentRun()->GetRunID();
  G4int eventNo = G4RunManager::GetRunManager()
                    ->GetCurrentEvent()->GetEventID();
  G4int trackID = step->GetTrack()->GetTrackID();

  // ── Volume the step started in ────────────────────────────────────────────
  // Matched on the logical-volume name set in RISQTutorialDetectorConstruction.
  // Needed to separate DIRECT deposition in the 3 nm wire from deposition in
  // the oxide immediately below it, which a Z cut alone cannot do.
  G4int volID = 0;
  if (pre->GetPhysicalVolume()) {
    const G4String& vname = pre->GetPhysicalVolume()->GetLogicalVolume()->GetName();
    if      (vname == "SiLog")      volID = 1;
    else if (vname == "SiO2Log")    volID = 2;
    else if (vname == "WSiWireLog") volID = 3;
    else if (vname == "SiO2CapLog") volID = 4;   // 40 nm cap over the wire
  }

  G4double preX  = pre->GetPosition().x()  / CLHEP::mm;
  G4double preY  = pre->GetPosition().y()  / CLHEP::mm;
  G4double preZ  = pre->GetPosition().z()  / CLHEP::mm;
  G4double preE  = pre->GetTotalEnergy()   / CLHEP::eV;
  G4double preKE = pre->GetKineticEnergy() / CLHEP::eV;
  G4double preT  = pre->GetGlobalTime()    / CLHEP::ns;

  G4double postX  = post->GetPosition().x()  / CLHEP::mm;
  G4double postY  = post->GetPosition().y()  / CLHEP::mm;
  G4double postZ  = post->GetPosition().z()  / CLHEP::mm;
  G4double postE  = post->GetTotalEnergy()   / CLHEP::eV;
  G4double postKE = post->GetKineticEnergy() / CLHEP::eV;
  G4double postT  = post->GetGlobalTime()    / CLHEP::ns;

  G4double stepLen = step->GetStepLength()         / CLHEP::mm;
  G4double edep    = step->GetTotalEnergyDeposit() / CLHEP::eV;

  // ── Map process name → integer ID ─────────────────────────────────────────
  // Names must match the process table exactly (verify with /process/list and
  // /particle/select phononTS + /particle/process/dump). Two of the original
  // names matched no real process: boundary reflection is
  // "G4CMPPhononBoundary", not "phononReflection", and the UserMaxTime limit is
  // enforced by a process named "UserSpecialCut".
  //
  // CAVEAT measured on a 1e-4 run: IDs 3 and 5 still come out empty. At a
  // geometric boundary it is Transportation that defines the step (the boundary
  // process only supplies the PostStepDoIt), so reflections are counted in
  // procID 4 and cannot be separated by process name alone — use the pre/post
  // volume or a Z-position cut instead. procID 0 is not an error: it collects
  // the EM processes (eIoni, msc, ...) of the charged shower, which this
  // phonon-oriented map never enumerated.
  G4int procID = 0;
  if (post->GetProcessDefinedStep()) {
    G4String proc = post->GetProcessDefinedStep()->GetProcessName();
    if      (proc.find("phononScattering")     != G4String::npos) procID = 1;
    else if (proc.find("phononDownconversion") != G4String::npos) procID = 2;
    else if (proc.find("PhononBoundary")       != G4String::npos) procID = 3;
    else if (proc.find("Transportation")       != G4String::npos) procID = 4;
    else if (proc.find("UserSpecialCut")       != G4String::npos) procID = 5;
    else if (proc.find("TrackLimiter")         != G4String::npos) procID = 6;
    else if (proc.find("PolycrystalElastic")   != G4String::npos) procID = 7;
    else if (proc.find("scPairBreaking")       != G4String::npos) procID = 8;
  }

  // ── Time cut ──────────────────────────────────────────────────────────────
  // Decided BEFORE the ntuple fill so the discarded energy and a distinguishing
  // procID go into the row; the kill itself happens after, so the final step is
  // still recorded. Before 2026-09-08 this was a bare SetTrackStatus and the
  // track's remaining kinetic energy simply vanished, unrecorded anywhere.
  const G4bool timeKill = (post->GetGlobalTime() >= fgMaxGlobalTime);
  if (timeKill) {
    edep  += postKE;   // book the KE this cut throws away
    procID = 9;        // ... and make it findable
  }

  // ── Reduced-ntuple bookkeeping ────────────────────────────────────────────
  // The analysis only ever consumes a track's FIRST step (birth energy and
  // volume, for the denominator), its LAST step (procID and the energy the cut
  // discarded), and how many boundaries it crossed. Everything between is
  // ~50-100 rows per track that nothing reads: 15 GB for 5 PAI events.
  //
  // Boundary crossings are counted here rather than reconstructed downstream
  // because in reduced mode the intermediate rows no longer exist. Counting on
  // fGeomBoundary is also more honest than the old pre/post-Z heuristic, which
  // could not distinguish a reflection from a transmission.
  const G4bool isBirth = (step->GetTrack()->GetCurrentStepNumber() == 1);
  if (isBirth) fgBounces = 0;
  if (post->GetStepStatus() == fGeomBoundary) ++fgBounces;

  // A track dies when Geant4 is about to stop it for good, or when the cut above
  // is about to kill it (the SetTrackStatus call happens after this fill, so the
  // status is still fAlive at this point).
  //
  // Test fStopAndKill specifically, NOT "!= fAlive": fStopButAlive and fSuspend
  // are also not-alive but the track RESUMES afterwards, so a "!= fAlive" test
  // emitted a spurious death row each time and the track then carried on.
  // Measured on run A_slab10mm: 2,700 tracks got 3+ rows, one of them 653.
  const G4TrackStatus st = step->GetTrack()->GetTrackStatus();
  const G4bool isDeath =
      timeKill || st == fStopAndKill || st == fKillTrackAndSecondaries;

  if (ReducedNtuple() && !isBirth && !isDeath) return;

  // ── Fill ntuple row ───────────────────────────────────────────────────────
  // The order here MUST match RISQTutorialRunAction's CreateNtuple* calls, which
  // are guarded by the same ReducedNtuple() flag. Keep the two in step.
  auto am = G4RootAnalysisManager::Instance();
  const G4int id = 0;
  const G4bool reduced = ReducedNtuple();
  G4int col = 0;
  if (!reduced) am->FillNtupleIColumn(id, col++, runNo);
  am->FillNtupleIColumn(id, col++, eventNo);
  am->FillNtupleIColumn(id, col++, trackID);
  am->FillNtupleIColumn(id, col++, ptype);
  if (!reduced) {
    am->FillNtupleDColumn(id, col++, preX);
    am->FillNtupleDColumn(id, col++, preY);
    am->FillNtupleDColumn(id, col++, preZ);
    am->FillNtupleDColumn(id, col++, preE);
  }
  am->FillNtupleDColumn(id, col++, preKE);
  am->FillNtupleDColumn(id, col++, preT);
  if (!reduced) {
    am->FillNtupleDColumn(id, col++, postX);
    am->FillNtupleDColumn(id, col++, postY);
    am->FillNtupleDColumn(id, col++, postZ);
    am->FillNtupleDColumn(id, col++, postE);
    am->FillNtupleDColumn(id, col++, postKE);
  }
  am->FillNtupleDColumn(id, col++, postT);
  if (!reduced) am->FillNtupleDColumn(id, col++, stepLen);
  am->FillNtupleDColumn(id, col++, edep);
  am->FillNtupleIColumn(id, col++, procID);
  am->FillNtupleIColumn(id, col++, volID);
  am->FillNtupleIColumn(id, col++, step->GetTrack()->GetParentID());
  am->FillNtupleDColumn(id, col++, step->GetTrack()->GetWeight());
  // Boundary crossings so far on this track. Only meaningful on the death row,
  // where it is the track's total; on the birth row it is 0 or 1.
  am->FillNtupleIColumn(id, col++, fgBounces);
  am->AddNtupleRow(id);

  if (timeKill) step->GetTrack()->SetTrackStatus(fStopAndKill);
}
