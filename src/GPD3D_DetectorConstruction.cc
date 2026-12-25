// Material budget of one MEP detector: only the layers around the gas, all on one axis.
// Thicknesses are those of the ESA proposal (Table 3, p. 22, and the cross-section of Fig. 16a, p. 21);
// "assumed" marks what it does not say. z = 0 is the bottom and +z points to the mirrors.
#include "GPD3D_DetectorConstruction.hh"
#include "GPD3D_GAGGSD.hh"
#include "GPD3D_GasSD.hh"

#include "G4Box.hh"
#include "G4Colour.hh"
#include "G4Cons.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4PhysicalConstants.hh"
#include "G4Polycone.hh"
#include "G4ProductionCuts.hh"
#include "G4Region.hh"
#include "G4SDManager.hh"
#include "G4SubtractionSolid.hh"
#include "G4SystemOfUnits.hh"
#include "G4Tubs.hh"
#include "G4UserLimits.hh"
#include "G4VisAttributes.hh"

G4VPhysicalVolume* GPD3D_DetectorConstruction::Construct()
{
  // ---------- MATERIALS ----------
  auto nist = G4NistManager::Instance();
  const auto element = [nist](const char* name) { return nist->FindOrBuildElement(name); };
  auto H = element("H");
  auto C = element("C");
  auto O = element("O");
  auto Al = nist->FindOrBuildMaterial("G4_Al");
  auto Be = nist->FindOrBuildMaterial("G4_Be");
  auto Cu = nist->FindOrBuildMaterial("G4_Cu");
  auto Ni = nist->FindOrBuildMaterial("G4_Ni");
  auto Si = nist->FindOrBuildMaterial("G4_Si");
  auto Ti = nist->FindOrBuildMaterial("G4_Ti");
  auto W = nist->FindOrBuildMaterial("G4_W");
  auto Silica = nist->FindOrBuildMaterial("G4_SILICON_DIOXIDE");
  auto Vacuum = nist->FindOrBuildMaterial("G4_Galactic");

  // Ar/DME 60/40 by volume at 3 bar, as an ideal gas at 20 C (temperature assumed).
  const G4double pressure = 3. * bar;
  const G4double temperature = 293.15 * kelvin;
  const G4double argonMass = 0.6 * 39.948 * g / mole;
  const G4double dmeMass = 0.4 * 46.0684 * g / mole;
  const G4double gasDensity = (argonMass + dmeMass) * pressure / (Avogadro * k_Boltzmann * temperature);
  auto DME = new G4Material("DME", gasDensity, 3, kStateGas, temperature, pressure);
  DME->AddElement(C, 2);
  DME->AddElement(H, 6);
  DME->AddElement(O, 1);
  DME->GetIonisation()->SetMeanExcitationEnergy(60. * eV);
  auto Gas = new G4Material("ArDME", gasDensity, 2, kStateGas, temperature, pressure);
  Gas->AddElement(element("Ar"), argonMass / (argonMass + dmeMass));
  Gas->AddMaterial(DME, dmeMass / (argonMass + dmeMass));

  auto Macor = new G4Material("Macor", 2.52 * g / cm3, 6);
  Macor->AddMaterial(Silica, 0.46);
  Macor->AddMaterial(nist->FindOrBuildMaterial("G4_MAGNESIUM_OXIDE"), 0.17);
  Macor->AddMaterial(nist->FindOrBuildMaterial("G4_ALUMINUM_OXIDE"), 0.16);
  Macor->AddMaterial(nist->FindOrBuildMaterial("G4_POTASSIUM_OXIDE"), 0.10);
  Macor->AddMaterial(nist->FindOrBuildMaterial("G4_BORON_OXIDE"), 0.07);
  Macor->AddElement(element("F"), 0.04);

  auto GAGG = new G4Material("GAGG", 6.63 * g / cm3, 4);
  GAGG->AddElement(element("Gd"), 3);
  GAGG->AddElement(element("Al"), 2);
  GAGG->AddElement(element("Ga"), 3);
  GAGG->AddElement(O, 12);

  auto Epoxy = new G4Material("Epoxy", 1.20 * g / cm3, 3);
  Epoxy->AddElement(C, 0.70);
  Epoxy->AddElement(H, 0.06);
  Epoxy->AddElement(O, 0.24);
  auto FR4 = new G4Material("FR4", 1.85 * g / cm3, 2);
  FR4->AddMaterial(Epoxy, 0.38);
  FR4->AddMaterial(Silica, 0.62);
  auto CarbonFibre = new G4Material("CarbonFibre", 1.6 * g / cm3, 2);
  CarbonFibre->AddElement(C, 0.65);
  CarbonFibre->AddMaterial(Epoxy, 0.35);

  // ---------- WORLD ----------
  auto world = new G4LogicalVolume(new G4Box("world", 0.5 * m, 0.5 * m, 0.5 * m), Vacuum, "world");
  world->SetVisAttributes(G4VisAttributes::GetInvisible());
  auto worldPlacement = new G4PVPlacement(nullptr, {}, world, "world", nullptr, false, 0);

  // Makes a volume and places its centre at height z, in the world unless a mother is given.
  const auto add = [world](G4VSolid* solid, G4Material* material, G4double z, const G4Colour& colour,
                           G4LogicalVolume* mother = nullptr) {
    auto* logical = new G4LogicalVolume(solid, material, solid->GetName() + "_LV");
    auto* look = new G4VisAttributes(colour);
    look->SetForceSolid(true);
    logical->SetVisAttributes(look);
    new G4PVPlacement(nullptr, {0., 0., z}, logical, solid->GetName(), mother ? mother : world, false, 0);
    return logical;
  };
  const auto disc = [](const G4String& name, G4double rMin, G4double rMax, G4double thick) {
    return new G4Tubs(name, rMin, rMax, thick / 2., 0., twopi);
  };
  const auto squareHole = [](G4VSolid* solid, G4double side) {
    return new G4SubtractionSolid(solid->GetName(), solid, new G4Box("hole", side / 2., side / 2., 1. * cm));
  };
  const G4Colour grey(0.7, 0.7, 0.75, 0.25), dark(0.3, 0.3, 0.3), white(0.95, 0.95, 0.9, 0.5), green(0., 0.4, 0.),
    copper(0.8, 0.45, 0.3), yellow(0.8, 0.8, 0.1, 0.6), blue(0.2, 0.5, 0.9, 0.4), orange(0.9, 0.4, 0.1);

  // ---------- ALUMINIUM BOX ----------
  // Floor 11 mm (box 6 mm + base plate 5 mm), walls 5 mm, top 12 mm (lid 6 mm + filter wheel 6 mm).
  // The real box is wider; the thickness that a particle crosses is the same. The hole is as wide as the
  // inside of the collimator, so that the tungsten leaves no gap at the joint.
  const G4double floorTop = 11. * mm, topLow = 125. * mm, topHigh = 137. * mm;
  const G4double boxZ[] = {0., floorTop, floorTop, topLow, topLow, topHigh};
  const G4double boxInner[] = {0., 0., 65. * mm, 65. * mm, 15.8 * mm, 15.8 * mm};
  const G4double boxOuter[] = {70. * mm, 70. * mm, 70. * mm, 70. * mm, 70. * mm, 70. * mm};
  add(new G4Polycone("Box", 0., twopi, 6, boxZ, boxInner, boxOuter), Al, 0., grey);

  // ---------- GAGG ----------
  // 10 mm on the sides and at the bottom, with the hole for the connector.
  lvGAGGCap = add(disc("GAGG_Cap", 7.3 * mm, 60. * mm, 10. * mm), GAGG, floorTop + 5. * mm, yellow);
  lvGAGGWall = add(disc("GAGG_Wall", 54.3 * mm, 64.3 * mm, 44. * mm), GAGG, floorTop + 32. * mm, yellow);

  // ---------- GAS CELL ----------
  const G4double side = 14.08 * mm;  // 256 pixels of 55 um
  const G4double gasLow = 29.3 * mm, gasHigh = gasLow + 30. * mm, gasMiddle = gasLow + 15. * mm;
  add(new G4Box("Timepix3", side / 2., side / 2., 0.35 * mm), Si, gasLow - 0.35 * mm, dark);  // 0.7 mm, assumed
  add(disc("Board", 0., 54. * mm, 1.5 * mm), FR4, gasLow - 1.45 * mm, green);
  add(squareHole(disc("Anode", 0., 30. * mm, 0.5 * mm), 15. * mm), Cu, gasLow - 0.25 * mm, copper);
  add(disc("Body", 20. * mm, 53. * mm, 30. * mm), Macor, gasMiddle, white);
  add(disc("Window", 0., 36. * mm, 0.2 * mm), Be, gasHigh + 0.1 * mm, blue);
  add(squareHole(disc("WindowFrame", 0., 36. * mm, 5.3 * mm), 16. * mm), Ti, gasHigh + 2.85 * mm, grey);
  auto cell = add(disc("GAS_CHAMBER", 0., 20. * mm, 30. * mm), Gas, gasMiddle, yellow);
  gas_sensitive_Log = add(new G4Box("GAS_SENSITIVE", side / 2., side / 2., 15. * mm), Gas, 0., blue, cell);

  // ---------- COLLIMATOR ----------
  // 100 mm long, 0.2 mm of tungsten inside 0.8 mm of carbon fibre (position and fibre thickness assumed).
  const G4double low = 16. * mm, high = 22.6 * mm, collimatorTop = topHigh + 100. * mm;
  add(new G4Cons("CollimatorFibre", low, low + 0.8 * mm, high, high + 0.8 * mm, 50. * mm, 0., twopi),
      CarbonFibre, topHigh + 50. * mm, dark);
  add(new G4Cons("CollimatorTungsten", low - 0.2 * mm, low, high - 0.2 * mm, high, 50. * mm, 0., twopi),
      W, topHigh + 50. * mm, dark);

  // ---------- MIRRORS, PLATFORM AND TELESCOPE TUBE ----------
  // They are up to 7.5 m away and fill the view of the collimator, so a plate on its mouth replaces them:
  // the X-rays that the plate lets through or emits reach the gas at the same rate. The nickel covers the
  // share of the view taken by the six mirrors (23%). The carbon fibre lets through as many cosmic X-rays
  // as the platform and the tube (11.9 and 86.3 kg, Table 14, p. 43; carbon fibre assumed).
  const G4double plate = 10. * mm, mirrorRadius = 11. * mm;
  add(disc("Mirrors", 0., mirrorRadius, plate), Ni, collimatorTop + plate / 2., orange);
  add(disc("PlatformAndTube", mirrorRadius, high + 0.8 * mm, plate), CarbonFibre, collimatorTop + plate / 2., dark);

  // ---------- DETAILED TRACKING IN THE GAS ----------
  // Electrons above about 1 keV are followed; steps are shorter than a pixel (55 um).
  auto gasCuts = new G4ProductionCuts();
  gasCuts->SetProductionCut(1.0 * um);
  auto gasRegion = new G4Region("Gas");
  gasRegion->SetProductionCuts(gasCuts);
  gasRegion->AddRootLogicalVolume(cell);
  gas_sensitive_Log->SetUserLimits(new G4UserLimits(50.0 * um));

  return worldPlacement;
}

void GPD3D_DetectorConstruction::ConstructSDandField()
{
  const auto record = [this](G4LogicalVolume* volume, G4VSensitiveDetector* sd) {
    G4SDManager::GetSDMpointer()->AddNewDetector(sd);
    SetSensitiveDetector(volume, sd);
  };
  record(gas_sensitive_Log, new GPD3D_GasSD("Gas"));
  record(lvGAGGWall, new GPD3D_GAGGSD("GAGGWall", 0));
  record(lvGAGGCap, new GPD3D_GAGGSD("GAGGCap", 1));
}
