/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file exoticphysics/phonon/include/PhononDetectorConstruction.hh
/// \brief Definition of the RISQTutorialDetectorConstruction class
//
// Simplified to a single Si slab for phonon propagation studies.

#ifndef RISQTutorialDetectorConstruction_h
#define RISQTutorialDetectorConstruction_h 1

#include "G4VUserDetectorConstruction.hh"
#include "globals.hh"

class G4Material;
class G4VPhysicalVolume;
class G4CMPSurfaceProperty;
class G4CMPElectrodeSensitivity;

class RISQTutorialDetectorConstruction : public G4VUserDetectorConstruction
{
public:
  // Push /g4cmp/filmAbsorption and /g4cmp/wireReflProb onto the LIVE surface
  // properties table. Deliberately does NOT rebuild the geometry: SetupGeometry
  // is not re-entrant (it re-registers lattices and re-news border surfaces on
  // every call, which segfaults), and it does not need to be — G4CMP reads both
  // values out of the table at each boundary crossing, so an in-place update
  // takes effect immediately. Safe to call before the geometry exists (no-op).
  static void ApplyCollectionParameters();

  RISQTutorialDetectorConstruction();
  virtual ~RISQTutorialDetectorConstruction();

  virtual G4VPhysicalVolume* Construct();

private:
  void DefineMaterials();
  void SetupGeometry();
  void AttachPhononSensor(G4CMPSurfaceProperty* surfProp);

  // Materials
  G4Material* fLiquidHelium;
  G4Material* fGermanium;
  G4Material* fAluminum;
  G4Material* fTungsten;
  G4Material* fSilicon;
  G4Material* fNiobium;
  G4Material* fWSi;            // Tungsten silicide — the SMSPD microwire

  // World physical volume
  G4VPhysicalVolume* fWorldPhys;

  // Surface property for Si/vacuum boundary
  G4CMPSurfaceProperty* fSiVacuumInterface;
  // Surface property for the oxide/microwire boundary (phonon absorption site)
  G4CMPSurfaceProperty* fSiO2WSiInterface;
  // Static alias to the above, so the ConfigManager can reach the live table
  // without a handle on the detector instance.
  static G4CMPSurfaceProperty* fgWireSurface;

  // Sensitive detector
  G4CMPElectrodeSensitivity* fSuperconductorSensitivity;

  G4bool fConstructed;
};

#endif
