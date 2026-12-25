#ifndef GPD3D_ENERGYSD_HH
#define GPD3D_ENERGYSD_HH

#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4VSensitiveDetector.hh"

/// Total energy that all particles of one event deposit in a volume, and the time of the first deposit.
class GPD3D_EnergySD : public G4VSensitiveDetector
{
public:
  using G4VSensitiveDetector::G4VSensitiveDetector;
  void Initialize(G4HCofThisEvent*) override
  {
    fEnergy = 0.;
    fTime = -1. * ns;  // no deposit
  }
  G4bool ProcessHits(G4Step* step, G4TouchableHistory*) override
  {
    const G4double energy = step->GetTotalEnergyDeposit();
    const G4double time = step->GetPostStepPoint()->GetGlobalTime();
    // Later deposits come from radioactive decay, not from the crossing particle.
    if (energy <= 0. || time > 1. * ms) return false;
    fEnergy += energy;
    if (fTime < 0. || time < fTime) fTime = time;
    return true;
  }
  G4double Energy() const { return fEnergy; }
  G4double Time() const { return fTime; }

private:
  G4double fEnergy = 0.;
  G4double fTime = -1.;
};

#endif
