#ifndef GPD3D_GAGGSD_HH
#define GPD3D_GAGGSD_HH

#include "GPD3D_EnergySD.hh"

#include <utility>
#include <vector>

/// A GAGG volume: besides the total, writes its energy pulses with their time, at any time.
class GPD3D_GAGGSD : public GPD3D_EnergySD
{
public:
  GPD3D_GAGGSD(const G4String& name, G4int part) : GPD3D_EnergySD(name), fPart(part) {}
  void Initialize(G4HCofThisEvent* hits) override;
  G4bool ProcessHits(G4Step* step, G4TouchableHistory* history) override;
  void EndOfEvent(G4HCofThisEvent*) override;

private:
  G4int fPart;  // 0: wall, 1: cap
  std::vector<std::pair<G4double, G4double>> fDeposits;  // time, energy
};

#endif
