#ifndef GPD3D_DETECTORCONSTRUCTION_HH
#define GPD3D_DETECTORCONSTRUCTION_HH

#include "G4VUserDetectorConstruction.hh"

class G4LogicalVolume;

/// The detector. Energy is recorded in the gas above the Timepix and in the GAGG wall and cap.
class GPD3D_DetectorConstruction : public G4VUserDetectorConstruction
{
  public:
    G4VPhysicalVolume* Construct() override;
    void ConstructSDandField() override;

  private:
    G4LogicalVolume* gas_sensitive_Log = nullptr;
    G4LogicalVolume* lvGAGGWall = nullptr;
    G4LogicalVolume* lvGAGGCap = nullptr;
};

#endif
