#include "GPD3D_RunAction.hh"
#include "GPD3D_PrimaryGeneratorAction.hh"

#include "G4AnalysisManager.hh"
#include "G4Element.hh"
#include "G4LogicalVolume.hh"
#include "G4LogicalVolumeStore.hh"
#include "G4Material.hh"
#include "G4PhysicalVolumeStore.hh"
#include "G4Run.hh"
#include "G4SystemOfUnits.hh"
#include "G4Threading.hh"
#include "G4UImanager.hh"
#include "G4VPhysicalVolume.hh"
#include "G4VSolid.hh"
#include "G4Version.hh"

#include <atomic>
#include <set>
#include <sstream>

namespace {
std::atomic<G4bool> gDescribed;  // whether this run's description is written
}

GPD3D_RunAction::GPD3D_RunAction(GPD3D_PrimaryGeneratorAction* source) : fSource(source)
{
  auto* out = G4AnalysisManager::Instance();
  out->SetDefaultFileType("root");
  if (G4Threading::IsMultithreadedApplication()) out->SetNtupleMerging(true);

  out->CreateNtuple("events", "Events with energy in the gas");
  out->CreateNtupleIColumn("event");
  // Energy in the first millisecond, and time of the first deposit (-1: none).
  for (const auto* name : {"primary_MeV", "gas_keV", "gas_ns", "wall_keV", "wall_ns", "cap_keV", "cap_ns"})
    out->CreateNtupleDColumn(name);
  for (const auto* name : {"start_x_mm", "start_y_mm", "start_z_mm", "dir_x", "dir_y", "dir_z"})
    out->CreateNtupleFColumn(name);
  out->FinishNtuple();

  // Filled in the same order by DescribeRun().
  out->CreateNtuple("run", "Description of the run");
  for (const auto* name : {"particle", "spectrum", "gas", "geometry", "commands", "geant4"})
    out->CreateNtupleSColumn(name);
  for (const auto* name : {"generated", "rate_per_s", "time_s", "theta_min_deg", "theta_max_deg", "energy_min_MeV",
                           "sphere_radius_mm", "sphere_x_mm", "sphere_y_mm", "sphere_z_mm", "gas_density_mg_cm3", "gas_pressure_bar",
                           "gas_temperature_K", "gas_x_min_mm", "gas_x_max_mm", "gas_y_min_mm", "gas_y_max_mm",
                           "gas_z_min_mm", "gas_z_max_mm"})
    out->CreateNtupleDColumn(name);
  out->FinishNtuple();

  out->CreateNtuple("gas", "Every energy deposit in the gas");
  for (const auto* name : {"event", "track", "parent", "pdg"}) out->CreateNtupleIColumn(name);
  for (const auto* name : {"x_mm", "y_mm", "z_mm"}) out->CreateNtupleFColumn(name);
  out->CreateNtupleDColumn("time_ns");
  for (const auto* name : {"edep_keV", "kinetic_keV"}) out->CreateNtupleFColumn(name);  // before the step
  out->FinishNtuple();

  out->CreateNtuple("gagg", "Every energy pulse in the GAGG, also of events without energy in the gas");
  for (const auto* name : {"event", "part"}) out->CreateNtupleIColumn(name);  // part 0: wall, 1: cap
  out->CreateNtupleDColumn("time_ns");
  out->CreateNtupleFColumn("edep_keV");
  out->FinishNtuple();
}

void GPD3D_RunAction::BeginOfRunAction(const G4Run*)
{
  if (IsMaster()) {
    fSource->Rate();  // stops here if the source settings are wrong
    gDescribed = false;
  }
  if (!G4AnalysisManager::Instance()->OpenFile())
    G4Exception("GPD3D_RunAction", "Output", FatalException, "Cannot open the output file");
}

void GPD3D_RunAction::EndOfRunAction(const G4Run* run)
{
  auto* out = G4AnalysisManager::Instance();
  if (IsMaster() && run->GetNumberOfEvent() != run->GetNumberOfEventToBeProcessed())
    G4Exception("GPD3D_RunAction", "Incomplete", FatalException, "Run stopped early: its output is not valid");
  // In a merged file only worker threads can write: the first one to finish describes the run.
  if ((!IsMaster() || !G4Threading::IsMultithreadedApplication()) && !gDescribed.exchange(true)) DescribeRun(run);
  out->Write();
  out->CloseFile();
}

void GPD3D_RunAction::DescribeRun(const G4Run* run)
{
  // The gas volume and its limits in the world, assuming it is not rotated.
  const auto* volume = G4LogicalVolumeStore::GetInstance()->GetVolume("GAS_SENSITIVE_LV");
  const auto* material = volume->GetMaterial();
  std::ostringstream gas;
  gas << material->GetName() << ", mass fractions:";
  for (std::size_t i = 0; i < material->GetNumberOfElements(); ++i)
    gas << " " << material->GetElement(G4int(i))->GetName() << " " << material->GetFractionVector()[i];
  G4ThreeVector low, high;
  volume->GetSolid()->BoundingLimits(low, high);

  // Every volume once: position in its mother, material and shape.
  std::ostringstream geometry;
  std::set<G4String> names;
  for (const auto* placed : *G4PhysicalVolumeStore::GetInstance()) {
    const auto* content = placed->GetLogicalVolume();
    if (content == volume) {
      for (const auto* mother = placed; mother;) {  // up to the world
        low += mother->GetObjectTranslation();
        high += mother->GetObjectTranslation();
        const auto* logical = mother->GetMotherLogical();
        mother = nullptr;
        for (const auto* other : *G4PhysicalVolumeStore::GetInstance())
          if (logical && other->GetLogicalVolume() == logical) { mother = other; break; }
      }
    }
    if (!names.insert(placed->GetName()).second) continue;
    geometry << placed->GetName() << " in " << (placed->GetMotherLogical() ? placed->GetMotherLogical()->GetName() : "-")
             << " at " << placed->GetObjectTranslation() / mm << " mm, " << content->GetMaterial()->GetName() << " "
             << content->GetMaterial()->GetDensity() / (g / cm3) << " g/cm3\n" << *content->GetSolid() << "\n";
  }

  std::ostringstream commands;
  auto* ui = G4Threading::IsMultithreadedApplication() ? G4UImanager::GetMasterUIpointer()
                                                         : G4UImanager::GetUIpointer();
  for (G4int i = 0; i < ui->GetNumberOfHistory(); ++i)
    commands << ui->GetPreviousCommand(i) << "\n";

  const G4double rate = fSource->Rate() * s;
  const G4double generated = run->GetNumberOfEventToBeProcessed();
  auto* out = G4AnalysisManager::Instance();
  G4int column = 0;
  for (const auto& text : {fSource->Particle(), fSource->Spectrum(), G4String(gas.str()), G4String(geometry.str()),
                           G4String(commands.str()), G4String(G4Version)})
    out->FillNtupleSColumn(1, column++, text);
  for (const G4double value : {generated, rate, generated / rate,
                               fSource->ThetaMin() / deg, fSource->ThetaMax() / deg, fSource->EnergyMin() / MeV,
                               fSource->Radius() / mm, fSource->Centre().x() / mm, fSource->Centre().y() / mm,
                               fSource->Centre().z() / mm,
                               material->GetDensity() / (mg / cm3), material->GetPressure() / bar,
                               material->GetTemperature() / kelvin, low.x() / mm, high.x() / mm, low.y() / mm,
                               high.y() / mm, low.z() / mm, high.z() / mm})
    out->FillNtupleDColumn(1, column++, value);
  out->AddNtupleRow(1);
}
