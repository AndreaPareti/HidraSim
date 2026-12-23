//**************************************************
// \file DREMTubesActionInitialization.cc
// \brief: Implementation of DREMTubesActionInitialization class
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim) @lopezzot
// \start date: 7 July 2021
//**************************************************

//Includers from project files
//
#include "DREMTubesActionInitialization.hh"
#include "DREMTubesPrimaryGeneratorAction.hh"
#include "DREMTubesRunAction.hh"
#include "DREMTubesEventAction.hh"
#include "DREMTubesSteppingAction.hh"

//Constructor
//
DREMTubesActionInitialization::DREMTubesActionInitialization( DREMTubesDetectorConstruction* detConstruction, const G4bool FullOptic, const G4bool& savePrimaryDirection )
    : G4VUserActionInitialization(),
    fFullOptic( FullOptic ),
    fSavePrimaryDirection( savePrimaryDirection ),
    fDetConstruction( detConstruction )		
{}

//De-constructor
//
DREMTubesActionInitialization::~DREMTubesActionInitialization() {}

//BuildForMaster() method
//
void DREMTubesActionInitialization::BuildForMaster() const {
    
    auto eventAction = new DREMTubesEventAction;
    SetUserAction( new DREMTubesRunAction( eventAction, fSavePrimaryDirection ) );

}

//Build() method
//
void DREMTubesActionInitialization::Build() const {
  
    SetUserAction(new DREMTubesPrimaryGeneratorAction);
    auto eventAction = new DREMTubesEventAction;
    SetUserAction(new DREMTubesRunAction( eventAction, fSavePrimaryDirection ));
    SetUserAction(eventAction);
    SetUserAction(new DREMTubesSteppingAction(eventAction, fDetConstruction, fFullOptic));

}  

//**************************************************
