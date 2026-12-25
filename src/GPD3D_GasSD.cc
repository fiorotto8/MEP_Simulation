#include "GPD3D_GasSD.hh"

#include "G4AnalysisManager.hh"
#include "G4Event.hh"
#include "G4EventManager.hh"

void GPD3D_GasSD::Initialize(G4HCofThisEvent* hits)
{
  GPD3D_EnergySD::Initialize(hits);
  fHasSteps = false;
}

G4bool GPD3D_GasSD::ProcessHits(G4Step* step, G4TouchableHistory* history)
{
  GPD3D_EnergySD::ProcessHits(step, history);
  if (step->GetTotalEnergyDeposit() <= 0.) return false;
  fHasSteps = true;

  const auto* track = step->GetTrack();
  const auto* before = step->GetPreStepPoint();
  const auto* after = step->GetPostStepPoint();
  // Charged particles lose energy along the step, neutral ones where it ends.
  const G4ThreeVector position = track->GetDefinition()->GetPDGCharge() != 0.
    ? 0.5 * (before->GetPosition() + after->GetPosition()) : after->GetPosition();

  auto* out = G4AnalysisManager::Instance();
  out->FillNtupleIColumn(2, 0, G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID());
  out->FillNtupleIColumn(2, 1, track->GetTrackID());
  out->FillNtupleIColumn(2, 2, track->GetParentID());
  out->FillNtupleIColumn(2, 3, track->GetDefinition()->GetPDGEncoding());
  for (int k = 0; k < 3; ++k) out->FillNtupleFColumn(2, 4 + k, G4float(position[k] / mm));
  out->FillNtupleDColumn(2, 7, after->GetGlobalTime() / ns);
  out->FillNtupleFColumn(2, 8, G4float(step->GetTotalEnergyDeposit() / keV));
  out->FillNtupleFColumn(2, 9, G4float(before->GetKineticEnergy() / keV));
  out->AddNtupleRow(2);
  return true;
}
