/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

#ifndef RISQTutorialConfigManager_hh
#define RISQTutorialConfigManager_hh 1

// $Id$
// File:  RISQTutorialConfigManager.hh
//
// Description:	Singleton container class for user configuration of G4CMP
//		phonon example. Looks for environment variables	at
//		initialization to set default values; active values may be
//		changed via macro commands (see RISQTutorialConfigMessenger).
//
// 20170816  M. Kelsey -- Extract hit filename from G4CMPConfigManager.

#include "globals.hh"

class RISQTutorialConfigMessenger;


class RISQTutorialConfigManager {
public:
  ~RISQTutorialConfigManager();	// Must be public for end-of-job cleanup
  static RISQTutorialConfigManager* Instance();   // Only needed by static accessors

  // Access current values
  static const G4String& GetHitOutput()  { return Instance()->Hit_file; }
  static const G4String& GetPrimaryOutput()  { return Instance()->Primary_file; }

  // Phonon collection at the WSi microwire. See RISQTutorialDetectorConstruction
  // for why BOTH of these must move off their defaults before any phonon is
  // collected: the surface reflects everything, and the sensor absorbs nothing.
  static G4double GetFilmAbsorption() { return Instance()->filmAbsorption; }
  static G4double GetWireReflProb()   { return Instance()->wireReflProb; }

  // Change values (e.g., via Messenger)
  static void SetHitOutput(const G4String& name)
    { Instance()->Hit_file=name; UpdateGeometry(); }

  // Change values (e.g., via Messenger)
  static void SetPrimaryOutput(const G4String& name)
    { Instance()->Hit_file=name; UpdateGeometry(); }

  // NB these call UpdateCollection(), NOT UpdateGeometry(). Rebuilding the
  // geometry to change a surface constant crashes (SetupGeometry is not
  // re-entrant) and is unnecessary — G4CMP re-reads both values from the
  // properties table at every boundary crossing.
  static void SetFilmAbsorption(G4double v)
    { Instance()->filmAbsorption=v; UpdateCollection(); }

  static void SetWireReflProb(G4double v)
    { Instance()->wireReflProb=v; UpdateCollection(); }

  static void UpdateCollection();

  
  static void UpdateGeometry();

private:
  RISQTutorialConfigManager();		// Singleton: only constructed on request
  RISQTutorialConfigManager(const RISQTutorialConfigManager&) = delete;
  RISQTutorialConfigManager(RISQTutorialConfigManager&&) = delete;
  RISQTutorialConfigManager& operator=(const RISQTutorialConfigManager&) = delete;
  RISQTutorialConfigManager& operator=(RISQTutorialConfigManager&&) = delete;

  static RISQTutorialConfigManager* theInstance;

private:
  G4String Hit_file;	// Output file of e/h hits ($G4CMP_HIT_FILE)
  G4String Primary_file;	// Output file of primaries

  G4double filmAbsorption;	// Sensor absorption prob ($RISQ_FILM_ABSORPTION)
  G4double wireReflProb;	// Wire surface phonon reflProb ($RISQ_WIRE_REFLPROB)

  RISQTutorialConfigMessenger* messenger;
};

#endif	/* RISQTutorialConfigManager_hh */
