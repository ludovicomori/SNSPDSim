/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// $Id$
// File:  RISQTutorialConfigMessenger.cc
//
// Description:	Macro command defitions to set user configuration in
//		RISQTutorialConfigManager.
//
// 20170816  Michael Kelsey

#include "RISQTutorialConfigMessenger.hh"
#include "RISQTutorialConfigManager.hh"
#include "G4UIcmdWithAString.hh"
#include "G4UIcmdWithADouble.hh"
#include "G4UIcmdWithADoubleAndUnit.hh"


// Constructor and destructor

RISQTutorialConfigMessenger::RISQTutorialConfigMessenger(RISQTutorialConfigManager* mgr)
  : G4UImessenger("/g4cmp/", "User configuration for G4CMP phonon example"),
    theManager(mgr), hitsCmd(0), filmAbsCmd(0), wireReflCmd(0),
    paiModeCmd(0), paiPartCmd(0), maxTimeCmd(0) {
  hitsCmd = CreateCommand<G4UIcmdWithAString>("HitsFile",
			      "Set filename for output of phonon hit locations");

  // Phonon collection at the WSi microwire. Both commands trigger a geometry
  // re-initialisation, so they may be issued after /run/initialize.
  filmAbsCmd = CreateCommand<G4UIcmdWithADouble>("filmAbsorption",
      "Probability that a phonon reaching the WSi wire is absorbed by the"
      " sensor film (0-1). Default 0.0 = nothing is ever collected.");

  wireReflCmd = CreateCommand<G4UIcmdWithADouble>("wireReflProb",
      "Phonon reflection probability at the SiO2->WSi surface (0-1)."
      " Default 1.0 = the wire is a perfect mirror. KEEP IT AT 1.0: the wire"
      " carries no G4CMP lattice, so any transmission into it is a fatal"
      " PhononBoundary001. This does NOT gate collection — the electrode is"
      " tested before reflProb, so filmAbsorption works with reflProb = 1.");

  // Phonon collection window. Unlike the PAI commands this one is LIVE and may
  // be issued at any time. It deliberately moves TWO limits at once: the
  // G4UserLimits window (which books the killed track's energy) and the
  // stepping-action backstop at 1.1x (which does not). Moving either alone
  // changes which one binds, and they do not behave the same way.
  maxTimeCmd = CreateCommand<G4UIcmdWithADoubleAndUnit>("maxTrackTime",
      "Phonon tracking-time window, e.g. \"5 us\". Default 1 us. Also sets the"
      " stepping-action backstop to 1.1x this. Env: $RISQ_MAX_TRACK_TIME_NS.");
  maxTimeCmd->SetUnitCategory("Time");

  // ⚠ Both PAI commands MUST precede /run/initialize — see SetPAIMode().
  paiModeCmd = CreateCommand<G4UIcmdWithAString>("paiMode",
      "Photo-Absorption Ionisation model over the whole wire+substrate stack"
      " (a single StackRegion: Si + SiO2 + WSi): off | pai | pai_photon."
      " Default off. MUST BE ISSUED BEFORE /run/initialize (Geant4 activates"
      " PAI inside G4EmPenelopePhysics::ConstructProcess). Env: $RISQ_PAI.");
  paiModeCmd->SetCandidates("off pai pai_photon");

  paiPartCmd = CreateCommand<G4UIcmdWithAString>("paiParticles",
      "Which particles PAI replaces the ionisation model for: \"all\", or a"
      " single particle name such as \"proton\". Default \"all\", matching"
      " NanoW. NB \"all\" also displaces Penelope's eIoni above 110 eV inside"
      " these regions. Before /run/initialize. Env: $RISQ_PAI_PARTICLES.");
}


RISQTutorialConfigMessenger::~RISQTutorialConfigMessenger() {
  delete hitsCmd; hitsCmd=0;
  delete filmAbsCmd; filmAbsCmd=0;
  delete wireReflCmd; wireReflCmd=0;
  delete paiModeCmd; paiModeCmd=0;
  delete paiPartCmd; paiPartCmd=0;
  delete maxTimeCmd; maxTimeCmd=0;
}


// Parse user input and add to configuration

void RISQTutorialConfigMessenger::SetNewValue(G4UIcommand* cmd, G4String value) {
  if (cmd == hitsCmd) theManager->SetHitOutput(value);
  if (cmd == filmAbsCmd)
    theManager->SetFilmAbsorption(G4UIcmdWithADouble::GetNewDoubleValue(value));
  if (cmd == wireReflCmd)
    theManager->SetWireReflProb(G4UIcmdWithADouble::GetNewDoubleValue(value));
  if (cmd == paiModeCmd) theManager->SetPAIMode(value);
  if (cmd == paiPartCmd) theManager->SetPAIParticles(value);
  if (cmd == maxTimeCmd)
    theManager->SetMaxTrackTime(
        G4UIcmdWithADoubleAndUnit::GetNewDoubleValue(value));
}
