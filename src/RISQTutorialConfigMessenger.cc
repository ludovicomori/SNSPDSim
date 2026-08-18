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


// Constructor and destructor

RISQTutorialConfigMessenger::RISQTutorialConfigMessenger(RISQTutorialConfigManager* mgr)
  : G4UImessenger("/g4cmp/", "User configuration for G4CMP phonon example"),
    theManager(mgr), hitsCmd(0), filmAbsCmd(0), wireReflCmd(0) {
  hitsCmd = CreateCommand<G4UIcmdWithAString>("HitsFile",
			      "Set filename for output of phonon hit locations");

  // Phonon collection at the WSi microwire. Both commands trigger a geometry
  // re-initialisation, so they may be issued after /run/initialize.
  filmAbsCmd = CreateCommand<G4UIcmdWithADouble>("filmAbsorption",
      "Probability that a phonon reaching the WSi wire is absorbed by the"
      " sensor film (0-1). Default 0.0 = nothing is ever collected.");

  wireReflCmd = CreateCommand<G4UIcmdWithADouble>("wireReflProb",
      "Phonon reflection probability at the SiO2->WSi surface (0-1)."
      " Default 1.0 = the wire is a perfect mirror. Must be reduced below 1"
      " for filmAbsorption to have any effect.");
}


RISQTutorialConfigMessenger::~RISQTutorialConfigMessenger() {
  delete hitsCmd; hitsCmd=0;
  delete filmAbsCmd; filmAbsCmd=0;
  delete wireReflCmd; wireReflCmd=0;
}


// Parse user input and add to configuration

void RISQTutorialConfigMessenger::SetNewValue(G4UIcommand* cmd, G4String value) {
  if (cmd == hitsCmd) theManager->SetHitOutput(value);
  if (cmd == filmAbsCmd)
    theManager->SetFilmAbsorption(G4UIcmdWithADouble::GetNewDoubleValue(value));
  if (cmd == wireReflCmd)
    theManager->SetWireReflProb(G4UIcmdWithADouble::GetNewDoubleValue(value));
}
