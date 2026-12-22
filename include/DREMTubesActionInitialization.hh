//**************************************************
// \file DREMTubesActionInitialization.hh
// \brief: Definition of DREMTubesActionInitialization class
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim) @lopezzot
// \start date: 7 July 2021
//**************************************************

//Prevent including header multiple times
//
#ifndef DREMTubesActionInitialization_h
#define DREMTubesActionInitialization_h 1

//Includers from Geant4
//
#include "G4VUserActionInitialization.hh"
#include "G4Types.hh"

//Includers from C++
//
#include <chrono>
#include <random>

//Forward declaration
//
class DREMTubesDetectorConstruction;

class DREMTubesActionInitialization : public G4VUserActionInitialization {
    
    public:
        //Constructor
        //
        // The macro setting must outlive the action initialization and run actions.
        DREMTubesActionInitialization(DREMTubesDetectorConstruction*, const G4bool FullOptic, const G4bool& savePrimaryDirection );
        DREMTubesActionInitialization(DREMTubesDetectorConstruction*, G4bool, const G4bool&&) = delete;
        virtual ~DREMTubesActionInitialization();

        virtual void BuildForMaster() const;
        virtual void Build() const;

    private:

        G4bool fFullOptic;
        const G4bool& fSavePrimaryDirection;

	DREMTubesDetectorConstruction* fDetConstruction;

};

#endif

//**************************************************
