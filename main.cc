// Orbital background on the MEP detector: energy deposited in the gas and in the GAGG veto.
//   gpd3d             draw the detector (macros/vis.mac)
//   gpd3d run.mac     run a macro
#include "GPD3D_DetectorConstruction.hh"
#include "GPD3D_EventAction.hh"
#include "GPD3D_PrimaryGeneratorAction.hh"
#include "GPD3D_RunAction.hh"

#include "G4EmLivermorePolarizedPhysics.hh"
#include "G4RunManagerFactory.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4UIExecutive.hh"
#include "G4UImanager.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VisExecutive.hh"
#include "Shielding.hh"

#include <memory>

class ActionInitialization : public G4VUserActionInitialization
{
public:
  void BuildForMaster() const override
  {
    fSource = std::make_unique<GPD3D_PrimaryGeneratorAction>();
    SetUserAction(new GPD3D_RunAction(fSource.get()));
  }
  void Build() const override
  {
    auto* source = new GPD3D_PrimaryGeneratorAction;
    SetUserAction(source);
    SetUserAction(new GPD3D_RunAction(source));
    SetUserAction(new GPD3D_EventAction);
  }

private:
  // The master thread generates nothing, but reads the /gpd3d/gen/ commands and describes the run.
  mutable std::unique_ptr<GPD3D_PrimaryGeneratorAction> fSource;
};

int main(int argc, char** argv)
{
  if (argc > 2) {
    G4cerr << "Usage: " << argv[0] << " [run.mac]" << G4endl;
    return 2;
  }
  std::unique_ptr<G4UIExecutive> session;
  if (argc == 1) session = std::make_unique<G4UIExecutive>(argc, argv);

  std::unique_ptr<G4RunManager> runManager(G4RunManagerFactory::CreateRunManager());
  runManager->SetUserInitialization(new GPD3D_DetectorConstruction);
  // Physics of Xie et al. 2021 (IXPE background, Astropart. Phys. 128, 102566).
  auto* physics = new Shielding(0);
  physics->ReplacePhysics(new G4EmLivermorePolarizedPhysics(0));
  physics->RegisterPhysics(new G4StepLimiterPhysics);  // applies the step limit set in the gas
  runManager->SetUserInitialization(physics);
  runManager->SetUserInitialization(new ActionInitialization);

  G4VisExecutive vis("quiet");
  vis.Initialize();
  auto* ui = G4UImanager::GetUIpointer();
  ui->SetMaxHistSize(100000);  // all commands are saved in the output
  ui->ExecuteMacroFile(session ? "macros/vis.mac" : argv[1]);
  const G4int status = ui->GetLastReturnCode();
  if (session) session->SessionStart();
  if (status != 0) G4cerr << "Macro failed with Geant4 status " << status << G4endl;
  return status == 0 ? 0 : 1;
}
