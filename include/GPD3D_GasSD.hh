#ifndef GPD3D_GASSD_HH
#define GPD3D_GASSD_HH

#include "GPD3D_EnergySD.hh"

/// The gas: besides the total, writes every energy deposit with its position and time.
class GPD3D_GasSD : public GPD3D_EnergySD
{
public:
  using GPD3D_EnergySD::GPD3D_EnergySD;
  void Initialize(G4HCofThisEvent* hits) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;
  G4bool HasSteps() const { return fHasSteps; }

private:
  G4bool fHasSteps = false;
};

#endif
