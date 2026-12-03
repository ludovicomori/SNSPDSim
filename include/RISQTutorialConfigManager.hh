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

  // ── PAI (Photo-Absorption Ionisation) ─────────────────────────────────────
  // "off" | "pai" | "pai_photon".  Applied to the whole wire+substrate stack
  // (one StackRegion holding Si + SiO2 + WSi), mirroring NanoW's real setup.
  // See RISQ_SPLIT_REGIONS in RISQTutorialDetectorParameters.hh.
  //
  // ⚠ TIMING: this is read ONCE, in RISQTutorialPhysicsList::ConstructProcess(),
  // BEFORE the base ConstructProcess() runs — because Geant4 activates PAI from
  // inside G4EmPenelopePhysics::ConstructProcess() (it builds a
  // G4EmModelActivator, whose ctor calls ActivatePAI()). So unlike every other
  // /g4cmp/ command in our macros, /g4cmp/paiMode MUST be issued BEFORE
  // /run/initialize. Setting it later warns and does nothing; see paiLocked.
  static const G4String& GetPAIMode()      { return Instance()->paiMode; }
  static const G4String& GetPAIParticles() { return Instance()->paiParticles; }

  // Called by the physics list once the value has been consumed, so that any
  // later macro command can be diagnosed instead of silently ignored.
  static void LockPAI() { Instance()->paiLocked = true; }
  static G4bool IsPAILocked() { return Instance()->paiLocked; }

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

  // NB no UpdateGeometry()/UpdateCollection() here: PAI is an EM-physics
  // setting, not a geometry or surface one, and re-running the physics
  // constructors after the tables are built is not supported.
  // Phonon collection window. Live — settable at any time. Drives both time
  // limits; the stepping-action one is what actually enforces it.
  static G4double GetMaxTrackTime() { return Instance()->maxTrackTime; }
  static void SetMaxTrackTime(G4double v);

  static void SetPAIMode(const G4String& v);
  static void SetPAIParticles(const G4String& v);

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

  G4double maxTrackTime;	// phonon window ($RISQ_MAX_TRACK_TIME_NS)
  G4String paiMode;		// off|pai|pai_photon        ($RISQ_PAI)
  G4String paiParticles;	// "all", or a particle name ($RISQ_PAI_PARTICLES)
  G4bool   paiLocked;		// set once the physics list has consumed paiMode

  RISQTutorialConfigMessenger* messenger;
};

#endif	/* RISQTutorialConfigManager_hh */
