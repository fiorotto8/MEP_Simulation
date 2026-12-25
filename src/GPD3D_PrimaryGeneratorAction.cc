#include "GPD3D_PrimaryGeneratorAction.hh"

#include "G4Event.hh"
#include "G4LogicalVolume.hh"
#include "G4Navigator.hh"
#include "G4ParticleTable.hh"
#include "G4Polyhedron.hh"
#include "G4PrimaryParticle.hh"
#include "G4PrimaryVertex.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4TransportationManager.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VSolid.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>

namespace {
const G4double kIntensity = 1. / (MeV * cm2 * s * steradian);

void Fatal(const G4String& message)
{
  G4Exception("GPD3D_PrimaryGeneratorAction", "Source", FatalException, message);
}

// Between two points the flux is a power law F = F0 (E/E0)^(k-1); x = k ln(E1/E0).
G4double Exponent(G4double e0, G4double f0, G4double e1, G4double f1)
{
  return std::log(f1 / f0) + std::log(e1 / e0);
}

G4double Integral(G4double e0, G4double f0, G4double e1, G4double f1)
{
  const G4double x = Exponent(e0, f0, e1, f1);
  return f0 * e0 * std::log(e1 / e0) * (std::fabs(x) < 1e-9 ? 1. : std::expm1(x) / x);
}
}  // namespace

GPD3D_PrimaryGeneratorAction::GPD3D_PrimaryGeneratorAction()
  : fMessenger(this, "/gpd3d/gen/", "Orbital background")
{
  fMessenger.DeclareProperty("particle", fParticle, "Geant4 particle name.");
  fMessenger.DeclareMethod("spectrum", &GPD3D_PrimaryGeneratorAction::LoadSpectrum,
    "CSV: kinetic energy per particle [MeV], intensity [1/(MeV cm2 s sr)].");
  fMessenger.DeclarePropertyWithUnit("thetaMin", "deg", fThetaMin, "Start of the zone, from the zenith.");
  fMessenger.DeclarePropertyWithUnit("thetaMax", "deg", fThetaMax, "End of the zone, from the zenith.");
  fMessenger.DeclarePropertyWithUnit("energyMin", "MeV", fEnergyMin, "Ignore lower energies.");
}

void GPD3D_PrimaryGeneratorAction::LoadSpectrum(const G4String& path)
{
  std::ifstream in(path);
  if (!in) Fatal("Cannot read spectrum " + path);
  fSpectrum = path;
  fEnergy.clear();
  fFlux.clear();
  std::string line;
  while (std::getline(in, line)) {
    if (line.find_first_not_of(" \t\r") == std::string::npos || line[0] == '#') continue;
    std::istringstream fields(line);
    G4double e = 0., f = 0.;
    char comma = 0;
    if (!(fields >> e >> comma >> f) || comma != ',' || !(e > 0.) || !(f > 0.)
        || !std::isfinite(e) || !std::isfinite(f)
        || (!fEnergy.empty() && e * MeV <= fEnergy.back()))
      Fatal("Need positive values with increasing energy in " + path + ": " + line);
    fEnergy.push_back(e * MeV);
    fFlux.push_back(f * kIntensity);
  }
  if (fEnergy.size() < 2) Fatal("Need at least two points in " + path);
}

void GPD3D_PrimaryGeneratorAction::PrepareRun()
{
  if (fEnergy.empty()) Fatal("No spectrum: use /gpd3d/gen/spectrum");
  if (!(0. <= fThetaMin && fThetaMin < fThetaMax && fThetaMax <= CLHEP::pi + 1e-9))
    Fatal("Need 0 <= thetaMin < thetaMax <= 180 deg");
  if (fEnergyMin >= fEnergy.back()) Fatal("energyMin is above the spectrum");

  fE = fEnergy;
  fF = fFlux;
  if (fEnergyMin > fEnergy.front()) {  // start at energyMin, interpolating the flux there
    const auto i = std::upper_bound(fEnergy.begin(), fEnergy.end(), fEnergyMin) - fEnergy.begin();
    const G4double t = std::log(fEnergyMin / fEnergy[i - 1]) / std::log(fEnergy[i] / fEnergy[i - 1]);
    fE.erase(fE.begin(), fE.begin() + i - 1);
    fF.erase(fF.begin(), fF.begin() + i - 1);
    fE[0] = fEnergyMin;
    fF[0] *= std::pow(fF[1] / fF[0], t);
  }
  fCdf = {0.};
  for (std::size_t i = 1; i < fE.size(); ++i)
    fCdf.push_back(fCdf.back() + Integral(fE[i - 1], fF[i - 1], fE[i], fF[i]));
}

G4double GPD3D_PrimaryGeneratorAction::SampleEnergy() const
{
  const G4double u = G4UniformRand() * fCdf.back();
  const auto i = std::clamp<std::size_t>(
    std::upper_bound(fCdf.begin(), fCdf.end(), u) - fCdf.begin(), 1, fCdf.size() - 1);
  const G4double t = (u - fCdf[i - 1]) / (fCdf[i] - fCdf[i - 1]);
  const G4double span = std::log(fE[i] / fE[i - 1]);
  const G4double x = Exponent(fE[i - 1], fF[i - 1], fE[i], fF[i]);
  return fE[i - 1] * std::exp(span * (std::fabs(x) < 1e-9 ? t : std::log1p(t * std::expm1(x)) / x));
}

void GPD3D_PrimaryGeneratorAction::EncloseGeometry()
{
  const auto* world = G4TransportationManager::GetTransportationManager()
                        ->GetNavigatorForTracking()->GetWorldVolume()->GetLogicalVolume();
  // Points on the surface of every volume placed in the world.
  std::vector<G4ThreeVector> points;
  for (std::size_t i = 0; i < world->GetNoDaughters(); ++i) {
    const auto* volume = world->GetDaughter(i);
    const auto* surface = volume->GetLogicalVolume()->GetSolid()->GetPolyhedron();
    const G4RotationMatrix rotation = volume->GetObjectRotationValue();
    for (int k = 1; surface && k <= surface->GetNoVertices(); ++k)
      points.push_back(rotation * G4ThreeVector(surface->GetVertex(k)) + volume->GetObjectTranslation());
  }
  if (points.empty()) Fatal("The world is empty");

  // Smallest sphere around them: the centre moves towards the farthest point, less and less.
  const auto farthest = [&points, this] {
    return *std::max_element(points.begin(), points.end(), [this](const auto& a, const auto& b) {
      return (a - fCentre).mag2() < (b - fCentre).mag2();
    });
  };
  fCentre = points[0];
  for (int step = 2; step < 10000; ++step) fCentre += (farthest() - fCentre) / step;
  fRadius = 1.001 * (farthest() - fCentre).mag();

  std::ostringstream sphere;
  sphere << "Source sphere: centre " << fCentre / mm << " mm, radius " << fRadius / mm << " mm";
  if (world->GetSolid()->Inside(fCentre) != kInside || world->GetSolid()->DistanceToOut(fCentre) <= fRadius)
    Fatal("The world is too small. " + sphere.str());
  if (G4Threading::IsMasterThread()) G4cout << sphere.str() << G4endl;
}

G4double GPD3D_PrimaryGeneratorAction::Rate()
{
  if (fRadius == 0.) EncloseGeometry();
  PrepareRun();
  const G4double solidAngle = CLHEP::twopi * (std::cos(fThetaMin) - std::cos(fThetaMax)) * steradian;
  return CLHEP::pi * fRadius * fRadius * solidAngle * fCdf.back();
}

void GPD3D_PrimaryGeneratorAction::GeneratePrimaries(G4Event* event)
{
  if (fRadius == 0.) EncloseGeometry();
  const G4int run = G4RunManager::GetRunManager()->GetCurrentRun()->GetRunID();
  if (run != fRun) {  // the macro may have changed the settings since the last run
    PrepareRun();
    fRun = run;
  }

  G4ThreeVector origin;  // unit vector towards where the particle comes from
  const G4double cosTheta =
    std::cos(fThetaMax) + G4UniformRand() * (std::cos(fThetaMin) - std::cos(fThetaMax));
  origin.setRThetaPhi(1., std::acos(cosTheta), CLHEP::twopi * G4UniformRand());

  // Uniform over a disc of the sphere's radius facing that direction, then back onto the sphere.
  G4ThreeVector start;
  start.setRhoPhiZ(fRadius * std::sqrt(G4UniformRand()), CLHEP::twopi * G4UniformRand(), 0.);
  start.rotateUz(origin);
  start += origin * std::sqrt(std::max(0., fRadius * fRadius - start.mag2()));

  auto* definition = G4ParticleTable::GetParticleTable()->FindParticle(fParticle);
  if (!definition) Fatal("Unknown particle " + fParticle);
  auto* particle = new G4PrimaryParticle(definition);
  particle->SetKineticEnergy(SampleEnergy());
  particle->SetMomentumDirection(-origin);
  auto* vertex = new G4PrimaryVertex(fCentre + start, 0.);
  vertex->SetPrimary(particle);
  event->AddPrimaryVertex(vertex);
}
