#ifndef GPD3D_PRIMARYGENERATORACTION_HH
#define GPD3D_PRIMARYGENERATORACTION_HH

#include "G4GenericMessenger.hh"
#include "G4PhysicalConstants.hh"
#include "G4ThreeVector.hh"
#include "G4VUserPrimaryGeneratorAction.hh"

#include <vector>

/// One component of the orbital background.
///
/// Particles arrive with uniform intensity from the zone thetaMin < theta < thetaMax, theta being
/// the angle from the zenith (+z). They start on the smallest sphere that encloses the
/// detector: it is computed from the geometry, so it follows any change of the detector.
/// N generated particles correspond to N / Rate() seconds in orbit.
class GPD3D_PrimaryGeneratorAction : public G4VUserPrimaryGeneratorAction
{
public:
  GPD3D_PrimaryGeneratorAction();
  void GeneratePrimaries(G4Event* event) override;

  /// Particles entering the sphere per unit time.
  G4double Rate();
  G4double Radius() const { return fRadius; }
  G4ThreeVector Centre() const { return fCentre; }
  G4String Particle() const { return fParticle; }
  G4String Spectrum() const { return fSpectrum; }
  G4double ThetaMin() const { return fThetaMin; }
  G4double ThetaMax() const { return fThetaMax; }
  G4double EnergyMin() const { return fEnergyMin; }

private:
  void LoadSpectrum(const G4String& path);
  void PrepareRun();
  void EncloseGeometry();
  G4double SampleEnergy() const;

  G4GenericMessenger fMessenger;
  G4String fParticle = "gamma";
  G4String fSpectrum;
  G4double fThetaMin = 0.;
  G4double fThetaMax = CLHEP::pi;
  G4double fEnergyMin = 0.;

  std::vector<G4double> fEnergy, fFlux;  // tabulated spectrum
  std::vector<G4double> fE, fF, fCdf;    // above fEnergyMin

  G4ThreeVector fCentre;
  G4double fRadius = 0.;
  G4int fRun = -1;
};

#endif
