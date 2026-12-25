#ifndef GPD3D_RUNACTION_HH
#define GPD3D_RUNACTION_HH

#include "G4UserRunAction.hh"

class GPD3D_PrimaryGeneratorAction;

/// ROOT output, one file per run. Trees: 0 events, 1 run, 2 gas, 3 gagg.
class GPD3D_RunAction : public G4UserRunAction
{
public:
  explicit GPD3D_RunAction(GPD3D_PrimaryGeneratorAction* source);
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run* run) override;

private:
  void DescribeRun(const G4Run* run);

  GPD3D_PrimaryGeneratorAction* fSource;
};

#endif
