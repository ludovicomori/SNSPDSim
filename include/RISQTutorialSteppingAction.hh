/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

#ifndef RISQTutorialSteppingAction_hh
#define RISQTutorialSteppingAction_hh 1

#include "G4UserSteppingAction.hh"
#include "globals.hh"
#include <set>

class G4Step;

class RISQTutorialSteppingAction : public G4UserSteppingAction
{
public:
  RISQTutorialSteppingAction();
  virtual ~RISQTutorialSteppingAction();
  virtual void UserSteppingAction(const G4Step* step);

  // The phonon time cut that actually works. Set through
  // RISQTutorialConfigManager::SetMaxTrackTime, which drives this and the
  // (inert on phonons) G4UserLimits window together.
  static void SetMaxGlobalTime(G4double t);
  static G4double GetMaxGlobalTime();

  // Ntuple verbosity. "reduced" (the default) writes only the first and last
  // step of every track plus a per-track boundary-crossing count; "full" writes
  // every step, as this always used to. See docs/TODO.md C.
  static G4bool ReducedNtuple();

private:
  std::set<G4String> fSeenParticles;
  static G4double fgMaxGlobalTime;

  // Boundary crossings on the track currently being stepped. Geant4 runs one
  // track to completion before popping the next off the stack, so a single
  // counter is sufficient -- no per-track map is needed.
  static G4int fgBounces;
};

#endif
