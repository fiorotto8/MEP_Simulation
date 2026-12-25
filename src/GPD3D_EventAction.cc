#include "GPD3D_EventAction.hh"
#include "GPD3D_GasSD.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4SDManager.hh"
#include "G4SystemOfUnits.hh"

void GPD3D_EventAction::EndOfEventAction(const G4Event* event)
{
  const auto find = [](const G4String& name) {
    return G4SDManager::GetSDMpointer()->FindSensitiveDetector(name);
  };
  const auto* gas = static_cast<GPD3D_GasSD*>(find("Gas"));
  if (!gas->HasSteps()) return;
  const auto* wall = static_cast<GPD3D_EnergySD*>(find("GAGGWall"));
  const auto* cap = static_cast<GPD3D_EnergySD*>(find("GAGGCap"));

  auto* out = G4AnalysisManager::Instance();
  out->FillNtupleIColumn(0, 0, event->GetEventID());
  const auto* vertex = event->GetPrimaryVertex();
  const auto* primary = vertex->GetPrimary();
  out->FillNtupleDColumn(0, 1, primary->GetKineticEnergy() / MeV);
  G4int column = 2;
  for (const auto* volume : {static_cast<const GPD3D_EnergySD*>(gas), wall, cap}) {
    out->FillNtupleDColumn(0, column++, volume->Energy() / keV);
    out->FillNtupleDColumn(0, column++, volume->Time() / ns);
  }
  for (int k = 0; k < 3; ++k) {
    out->FillNtupleFColumn(0, 8 + k, G4float(vertex->GetPosition()[k] / mm));
    out->FillNtupleFColumn(0, 11 + k, G4float(primary->GetMomentumDirection()[k]));
  }
  out->AddNtupleRow(0);
}
