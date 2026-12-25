#include "GPD3D_GAGGSD.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4EventManager.hh"

#include <algorithm>

void GPD3D_GAGGSD::Initialize(G4HCofThisEvent* hits)
{
  GPD3D_EnergySD::Initialize(hits);
  fDeposits.clear();
}

G4bool GPD3D_GAGGSD::ProcessHits(G4Step* step, G4TouchableHistory* history)
{
  GPD3D_EnergySD::ProcessHits(step, history);
  if (step->GetTotalEnergyDeposit() <= 0.) return false;
  fDeposits.emplace_back(step->GetPostStepPoint()->GetGlobalTime(), step->GetTotalEnergyDeposit());
  return true;
}

void GPD3D_GAGGSD::EndOfEvent(G4HCofThisEvent*)
{
  // Deposits within 10 ns of the first one form a pulse; the scintillation itself is slower.
  std::sort(fDeposits.begin(), fDeposits.end());
  auto* out = G4AnalysisManager::Instance();
  const G4int event = G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID();
  for (std::size_t i = 0; i < fDeposits.size();) {
    const G4double start = fDeposits[i].first;
    G4double energy = 0.;
    for (; i < fDeposits.size() && fDeposits[i].first - start < 10. * ns; ++i) energy += fDeposits[i].second;
    out->FillNtupleIColumn(3, 0, event);
    out->FillNtupleIColumn(3, 1, fPart);
    out->FillNtupleDColumn(3, 2, start / ns);
    out->FillNtupleFColumn(3, 3, G4float(energy / keV));
    out->AddNtupleRow(3);
  }
}
