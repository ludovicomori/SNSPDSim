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
#include "G4SystemOfUnits.hh"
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
    // Phonon collection window; 1 us is the historical value. See
    // RISQTutorialDetectorConstruction::ApplyTimeLimits.
    maxTrackTime(getenv("RISQ_MAX_TRACK_TIME_NS")
                 ? atof(getenv("RISQ_MAX_TRACK_TIME_NS"))*CLHEP::nanosecond
                 : 1.0*CLHEP::microsecond),
    // PAI off by default: turning it on changes the ionisation model, so every
    // existing baseline stays reproducible unless the user opts in.
    paiMode(getenv("RISQ_PAI") ? getenv("RISQ_PAI") : "off"),
    paiParticles(getenv("RISQ_PAI_PARTICLES")
                 ? getenv("RISQ_PAI_PARTICLES") : "all"),
    paiLocked(false),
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


// Phonon collection window. Live — mutates the existing G4UserLimits objects
// and the stepping-action backstop together.

void RISQTutorialConfigManager::SetMaxTrackTime(G4double v) {
  if (v <= 0.) {
    G4Exception("RISQTutorialConfigManager::SetMaxTrackTime", "RISQTIME001",
                JustWarning, "maxTrackTime must be positive; ignored.");
    return;
  }
  Instance()->maxTrackTime = v;
  RISQTutorialDetectorConstruction::ApplyTimeLimits();
}


// PAI selection. Unlike every other command here this one is consumed ONCE,
// early, so a late macro command cannot take effect — warn instead of lying.

void RISQTutorialConfigManager::SetPAIMode(const G4String& v) {
  if (v != "off" && v != "pai" && v != "pai_photon") {
    G4Exception("RISQTutorialConfigManager::SetPAIMode", "RISQPAI001",
                JustWarning,
                ("Unknown PAI mode '" + v + "'; expected off|pai|pai_photon."
                 " Ignored.").c_str());
    return;
  }

  if (Instance()->paiLocked) {
    G4Exception("RISQTutorialConfigManager::SetPAIMode", "RISQPAI002",
                JustWarning,
                "/g4cmp/paiMode was issued AFTER the physics list was built,"
                " so it has NO EFFECT. Geant4 activates PAI from inside"
                " G4EmPenelopePhysics::ConstructProcess(), so this command must"
                " come BEFORE /run/initialize (or use $RISQ_PAI).");
    return;
  }

  Instance()->paiMode = v;
}

void RISQTutorialConfigManager::SetPAIParticles(const G4String& v) {
  if (Instance()->paiLocked) {
    G4Exception("RISQTutorialConfigManager::SetPAIParticles", "RISQPAI002",
                JustWarning,
                "/g4cmp/paiParticles was issued AFTER the physics list was"
                " built, so it has NO EFFECT. Put it before /run/initialize.");
    return;
  }

  Instance()->paiParticles = v;
}
