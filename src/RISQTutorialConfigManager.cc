/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

// $Id$
// File:  RISQTutorialConfigManager.cc
//
// Description:	Singleton container class for user configuration of G4CMP
//		phonon example. Looks for environment variables	at
//		initialization to set default values; active values may be
//		changed via macro commands (see RISQTutorialConfigMessenger).
//
// 20170816  M. Kelsey -- Extract hit filename from G4CMPConfigManager.

#include "RISQTutorialConfigManager.hh"
#include "RISQTutorialConfigMessenger.hh"
#include "RISQTutorialDetectorConstruction.hh"
#include "G4RunManager.hh"
#include <stdlib.h>


// Constructor and Singleton Initializer

RISQTutorialConfigManager* RISQTutorialConfigManager::theInstance = 0;

RISQTutorialConfigManager* RISQTutorialConfigManager::Instance() {
  if (!theInstance) theInstance = new RISQTutorialConfigManager;
  return theInstance;
}

RISQTutorialConfigManager::RISQTutorialConfigManager()
  : Hit_file(getenv("G4CMP_HIT_FILE")?getenv("G4CMP_HIT_FILE"):"RISQTutorial_hits.txt"),
    Primary_file("RISQTutorial_primary.txt"),
    // Defaults reproduce the historical behaviour exactly: the wire reflects
    // every phonon (reflProb 1.0) and the sensor absorbs none (filmAbsorption
    // 0.0), so no phonon is ever collected until the user opts in.
    filmAbsorption(getenv("RISQ_FILM_ABSORPTION")
                   ? atof(getenv("RISQ_FILM_ABSORPTION")) : 0.0),
    wireReflProb(getenv("RISQ_WIRE_REFLPROB")
                 ? atof(getenv("RISQ_WIRE_REFLPROB")) : 1.0),
    messenger(new RISQTutorialConfigMessenger(this)) {;}

RISQTutorialConfigManager::~RISQTutorialConfigManager() {
  delete messenger; messenger=0;
}


// Trigger rebuild of geometry if parameters change

void RISQTutorialConfigManager::UpdateGeometry() {
  G4RunManager::GetRunManager()->ReinitializeGeometry(true);
}


// Push phonon-collection constants onto the live surface properties table,
// without touching the geometry. See RISQTutorialDetectorConstruction.

void RISQTutorialConfigManager::UpdateCollection() {
  RISQTutorialDetectorConstruction::ApplyCollectionParameters();
}
