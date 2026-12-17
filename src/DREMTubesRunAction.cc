//**************************************************
// \file DREMTubesRunAction.cc
// \brief: Implementation of DREMTubesRunAction class
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim) @lopezzot
// \start date: 7 July 2021
//**************************************************

//Includers from project files
//
#include "DREMTubesRunAction.hh"
#include "DREMTubesRunMetadata.hh"
#include "G4Exception.hh"
#include "DREMTubesEventAction.hh"

//Includers from Geant4
//
//#include "g4root.hh"
#include "G4AnalysisManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4UnitsTable.hh"
#include "G4SystemOfUnits.hh"

//Includers from C++
//
#include <string>

//Define constructor
//
DREMTubesRunAction::DREMTubesRunAction( DREMTubesEventAction* eventAction )
    : G4UserRunAction(),
      fEventAction( eventAction ){

    //print event number per each event (default, can be overwritten with macro)
    //
    G4RunManager::GetRunManager()->SetPrintProgress(1);

    //Instantiate analysis manager
    //
    auto analysisManager = G4AnalysisManager::Instance();
    analysisManager->SetVerboseLevel( 1 );
    analysisManager->SetNtupleMerging( 1 );
    analysisManager->SetBasketEntries(100);

    //Using ROOT as analysisManager type, print it
    //
    G4cout << "DREMTubes-> Using " << analysisManager->GetType() << G4endl;

    //Define ntuple structure
    //
    analysisManager->CreateNtuple("DREMTubesout", "DREMTubesoutput");

    //Helpers to create the columns of the ntuple:
    //  addD / addI: scalar column (double / int), filled by name in EventAction
    //  addV: vector column, filled automatically from the EventAction vector
    //To add a scalar column: one line here + the matching Fill line in EventAction.
    //To remove it: delete both lines. The other columns are not affected.
    //The order of the lines here is the order of the branches in the output.
    //(if fEventAction is null a scalar column is only created)
    auto addD = [this, analysisManager](const G4String& name) {
        const G4int id = analysisManager->CreateNtupleDColumn(name);
        if (fEventAction) fEventAction->SetColumnId(name, id);
    };
    auto addI = [this, analysisManager](const G4String& name) {
        const G4int id = analysisManager->CreateNtupleIColumn(name);
        if (fEventAction) fEventAction->SetColumnId(name, id);
    };
    auto addV = [analysisManager](const G4String& name, std::vector<G4double>& vec) {
        analysisManager->CreateNtupleDColumn(name, vec);
    };

    //Primary particle
    addD("PrimaryParticleEnergy");
    addI("PrimaryPDGID");
    addD("PrimaryX");
    addD("PrimaryY");

    //Energy deposited (truth level)
    addD("EnergyDepCalo");
    addD("EnergyScin");
    addD("EnergyCher");
    addD("PSEnergy");

    //Backscattering
    addD("BackscatterEnergy");

    //Leakage energy (l = lateral, d = longitudinal)
    addD("EscapedEnergyl");
    addD("EscapedEnergyd");

    //Photoelectrons detected (PMT and SiPM)
    addD("NofPMTScinDet");
    addD("NofPMTCherDet");
    addD("NofSiPMScinDet");
    addD("NofSiPMCherDet");

    // Raw SD binning and event identity, registered by name.
    addD("CaloTimeStart");
    addD("CaloTimeBinWidth");
    addI("CaloTimeNBins");
    addD("CaloDistanceStart");
    addD("CaloDistanceBinWidth");
    addI("CaloDistanceNBins");
    addD("ScintillationDecayTime");
    addD("ScintillationEffectiveVelocity");
    addI("EventID");
    addD("PrimaryCalorimeterEntryTime");

    //Vector columns (filled automatically)
    addV("VectorSignals", fEventAction->GetVectorSignals());
    addV("VectorSignalsCher", fEventAction->GetVectorSignalsCher());
    addV("VecTowerE", fEventAction->GetVecTowerE());
    addV("VecSPMT", fEventAction->GetVecSPMT());
    addV("VecCPMT", fEventAction->GetVecCPMT());
    addV("VecLeakCounter", fEventAction->GetVecLeakCounter());
    // Sparse sensitive-detector collections use the same collection.member
    // convention as the Key4hep IDEA fibre calorimeter. The time and distance
    // members remain integer bin indices; their common binning is stored in
    // the scalar metadata columns above.
    analysisManager->CreateNtupleIColumn("DREMTCher.TowerID", fEventAction->GetCherenkovTowerIDs());
    analysisManager->CreateNtupleIColumn("DREMTCher.CellID", fEventAction->GetCherenkovFiberIDs());
    analysisManager->CreateNtupleIColumn("DREMTCher.ProductionTimeBin", fEventAction->GetCherenkovProductionTimeBins());
    analysisManager->CreateNtupleIColumn("DREMTCher.ArrivalTimeBin", fEventAction->GetCherenkovTimeBins());
    analysisManager->CreateNtupleIColumn("DREMTCher.DistanceBin", fEventAction->GetCherenkovDistanceBins());
    analysisManager->CreateNtupleIColumn(
        fEventAction->StepSmearing() ? "DREMTCher.nDetectedPE" : "DREMTCher.energy",
        fEventAction->GetCherenkovPhotonCounts());
    analysisManager->CreateNtupleIColumn("DREMTScin.TowerID", fEventAction->GetScintillationTowerIDs());
    analysisManager->CreateNtupleIColumn("DREMTScin.CellID", fEventAction->GetScintillationFiberIDs());
    analysisManager->CreateNtupleIColumn("DREMTScin.ProductionTimeBin", fEventAction->GetScintillationProductionTimeBins());
    analysisManager->CreateNtupleIColumn("DREMTScin.ArrivalTimeBin", fEventAction->GetScintillationTimeBins());
    analysisManager->CreateNtupleIColumn("DREMTScin.DistanceBin", fEventAction->GetScintillationDistanceBins());
    if (fEventAction->StepSmearing())
        analysisManager->CreateNtupleIColumn("DREMTScin.nDetectedPE", fEventAction->GetScintillationPE());
    else
        analysisManager->CreateNtupleDColumn("DREMTScin.energy", fEventAction->GetScintillationVisibleEnergies());
    analysisManager->FinishNtuple();

}

//Define de-constructor
//
DREMTubesRunAction::~DREMTubesRunAction(){

    //Delete only instance of G4AnalysisManager
    //
    //delete G4AnalysisManager::Instance();

}

//Define BeginOfRunAction() and EndOfRunAction() methods
//
void DREMTubesRunAction::BeginOfRunAction( const G4Run* Run )  {

    if (IsMaster()) {
        try {
            hidra_run_metadata::Write(*Run);
        } catch (const std::exception& error) {
            G4ExceptionDescription message;
            message << "Cannot write metadata for run " << Run->GetRunID() << ": " << error.what();
            G4Exception("DREMTubesRunAction::BeginOfRunAction", "RunMetadataWrite",
                        FatalException, message);
        }
    }

    //Save random seeds (optional)
    //
    //G4RunManager::GetRunManager()->SetRandomNumberStore( true );

    //Open output file, one per Run
    //
    auto analysisManager = G4AnalysisManager::Instance();
    std::string runnumber = std::to_string( Run->GetRunID() );
    G4String outputfile = "DREMTubesout_Run"+runnumber+".root";
    analysisManager->OpenFile( outputfile );

}

void DREMTubesRunAction::EndOfRunAction( const G4Run* ) {

    auto analysisManager = G4AnalysisManager::Instance();

    analysisManager->Write();
    analysisManager->CloseFile();

}

//**************************************************