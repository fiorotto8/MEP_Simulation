#ifndef GPD3D_EVENTACTION_HH
#define GPD3D_EVENTACTION_HH

#include "G4UserEventAction.hh"

/// Writes the totals of each event that deposits energy in the gas.
class GPD3D_EventAction : public G4UserEventAction
{
public:
  void EndOfEventAction(const G4Event* event) override;
};

#endif
