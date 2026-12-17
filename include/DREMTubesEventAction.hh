//**************************************************
// \file DREMTubesEventAction.hh
// \brief: Definition of DREMTubesEventAction class
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim) @lopezzot
// \start date: 7 July 2021
//**************************************************

//Prevent including header multiple times
//
#ifndef DREMTubesEventAction_h
#define DREMTubesEventAction_h 1

//Includers from Geant4
//
#include "G4UserEventAction.hh"
#include "globals.hh"

//Includers from C++
//
#include <map>
#include <string>
#include <vector>

class DREMTubesEventAction : public G4UserEventAction {

    public:
        //Constructor
        //
        explicit DREMTubesEventAction(G4bool stepSmearing);
        G4bool StepSmearing() const { return fStepSmearing; }
        //De-constructor
        //
        virtual ~DREMTubesEventAction();

        virtual void  BeginOfEventAction(const G4Event* event);
        virtual void    EndOfEventAction(const G4Event* event);

        void AddScin(G4double de);//Add energy in scintillating fibers
        void AddCher(G4double de);//Add energy in Cherenkov fibers
        void Addenergy(G4double de);//Add energy depositedin calo
        void SavePrimaryPDGID(G4int pdgid);
        void SavePrimaryXY(G4double x, G4double y);
        void SaveAbsorberMaterial(G4String AbsorberMaterialName);
        void SavePrimaryEnergy(G4double primaryparticleenergy);
        //void AddEscapedEnergy(G4double escapedenergy);
        void AddEscapedEnergyl(G4double escapedenergy);
        void AddEscapedEnergyd(G4double escapedenergy);
        void AddBackscatterEnergy(G4double energy);
        void AddPSEnergy(G4double de);

        //Save vectors in ntuple
	//
        std::vector<G4double>& GetVectorSignals() {return VectorSignals;}
        std::vector<G4double>& GetVectorSignalsCher() {return VectorSignalsCher;}
	std::vector<G4double>& GetVecTowerE() {return VecTowerE;}
	std::vector<G4double>& GetVecSPMT() {return VecSPMT;}
	std::vector<G4double>& GetVecCPMT() {return VecCPMT;}
    std::vector<G4double>& GetVecLeakCounter() {return VecLeakCounter;}

        std::vector<G4int>& GetCherenkovTowerIDs() {return CherenkovTowerIDs;}
        std::vector<G4int>& GetCherenkovFiberIDs() {return CherenkovFiberIDs;}
        std::vector<G4int>& GetCherenkovProductionTimeBins() {return CherenkovProductionTimeBins;}
        std::vector<G4int>& GetCherenkovTimeBins() {return CherenkovTimeBins;}
        std::vector<G4int>& GetCherenkovDistanceBins() {return CherenkovDistanceBins;}
        std::vector<G4int>& GetCherenkovPhotonCounts() {return CherenkovPhotonCounts;}
        std::vector<G4int>& GetScintillationTowerIDs() {return ScintillationTowerIDs;}
        std::vector<G4int>& GetScintillationFiberIDs() {return ScintillationFiberIDs;}
        std::vector<G4int>& GetScintillationProductionTimeBins() {return ScintillationProductionTimeBins;}
        std::vector<G4int>& GetScintillationTimeBins() {return ScintillationTimeBins;}
        std::vector<G4int>& GetScintillationDistanceBins() {return ScintillationDistanceBins;}
        std::vector<G4int>& GetScintillationPE() {return ScintillationPE;}
        std::vector<G4double>& GetScintillationVisibleEnergies() {return ScintillationVisibleEnergies;}

        //Fill vector of scintillating fibers with energy deposition
        //
        void AddVectorScin(G4double de, G4int fiber);
        //Fill vector of cherenkov fibers with chernekov photoelectrons
        //
        void AddVectorCher(G4int fiber, G4int n);
        //Fill vector of energy in each tower
	//
	void AddVecTowerE(G4int TowerID, G4double de);
        //Fill vector of signals in scintillating PMTs
	//
    	void AddVecSPMT(G4int PMTID, G4double de);
    	//Fill vector of signals in Cherenkov PMTs
        //
	void AddVecCPMT(G4int PMTID, G4double de);
    //
    //  Fill leakage counter with deposited energy
    void AddVecLeakCounter(G4int LCID, G4double de);

    // Scalar ntuple columns are filled by name, not by number:
    // RunAction registers the id of each column (SetColumnId),
    // EventAction looks it up (ColumnId) when it fills the ntuple.
    // Adding or removing a column never changes the ids of the others.
    void SetColumnId(const std::string& name, G4int id);
    G4int ColumnId(const std::string& name) const;
    //

    private:
        const G4bool fStepSmearing;
        void StoreCalorimeterHits(const G4Event* event);
        G4int EventID{-1};
        G4double PrimaryCalorimeterEntryTime{-1.}; // Placeholder retained from the SD schema.
        std::vector<G4int> CherenkovTowerIDs;
        std::vector<G4int> CherenkovFiberIDs;
        std::vector<G4int> CherenkovProductionTimeBins;
        std::vector<G4int> CherenkovTimeBins;
        std::vector<G4int> CherenkovDistanceBins;
        std::vector<G4int> CherenkovPhotonCounts;
        // Parallel sparse scintillation vectors. Each index identifies one
        // production-time, arrival-time and longitudinal-distance cell.
        std::vector<G4int> ScintillationTowerIDs;
        std::vector<G4int> ScintillationFiberIDs;
        std::vector<G4int> ScintillationProductionTimeBins;
        std::vector<G4int> ScintillationTimeBins;
        std::vector<G4int> ScintillationDistanceBins;
        std::vector<G4int> ScintillationPE;
        std::vector<G4double> ScintillationVisibleEnergies;
        G4int CalorimeterHitsCollectionID{-1};

        G4double  EnergyScin; //Energy in scintillating fibers
        G4double  EnergyCher; //Energy in Cherenkov fibers
        G4int     NofCherDet; //Number of Cherenkov p.e. detected
    	G4int     NofScinDet; //Number of Scintillating p.e. detected
        G4double  EnergyDepCalo;  //Energy deposited in the calorimeter (tubes + air of its structure; no invisible energy)
        G4int     PrimaryPDGID; //PDGID of primary particle
        G4double  PrimaryParticleEnergy; //Primary particle energy
        G4double  PrimaryX; //Primary particle energy
        G4double  PrimaryY; //Primary particle energy
        //G4double  EscapedEnergy; //Energy deposited in leakage absorber
        G4double  EscapedEnergyl; //Energy deposited in leakage lateral absorber
        G4double  EscapedEnergyd; //Energy deposited in leakage longitudinal absorber
        G4double BackscatterEnergy; //Energy from backscattering particles
	G4double  PSEnergy;

        //Vector of SiPMs filled with scintillating signals
    	//
        std::vector<G4double> VectorSignals;
        //Vector of SiPMs filled with Cherenkov signals
	//
        std::vector<G4double> VectorSignalsCher;
	//Vector of PMTs filled with scintillating signals
    	//
    	std::vector<G4double> VecSPMT;
    	//Vector of PMTs filled with Cherenkov signals
    	//
	std::vector<G4double> VecCPMT;
    	//Vector of energy deposited in towers
	//
    	std::vector<G4double> VecTowerE;
        //
   	    std::vector<G4double> VecLeakCounter;

        std::map<std::string, G4int> fColumnId; //Ids of the scalar ntuple columns, by name
        //

};

//Inline functions definition
//
//inline void DREMTubesEventAction::AddEscapedEnergy(G4double escapedenergy){
//    EscapedEnergy += escapedenergy;
//}
inline void DREMTubesEventAction::AddEscapedEnergyl(G4double escapedenergy){
    EscapedEnergyl += escapedenergy;
}
inline void DREMTubesEventAction::AddEscapedEnergyd(G4double escapedenergy){
    EscapedEnergyd += escapedenergy;
}
inline void DREMTubesEventAction::AddBackscatterEnergy(G4double energy){
    BackscatterEnergy += energy;
}
inline void DREMTubesEventAction::SavePrimaryPDGID(G4int pdgid){
    PrimaryPDGID = pdgid;
}
inline void DREMTubesEventAction::SavePrimaryXY(G4double x, G4double y){
    PrimaryX = x;
    PrimaryY = y;
}


inline void DREMTubesEventAction::SavePrimaryEnergy(G4double primaryparticleenergy){
    PrimaryParticleEnergy = primaryparticleenergy;
}

inline void DREMTubesEventAction::AddVectorScin(G4double de, G4int fiber) {
    VectorSignals.at(fiber) += de;
}

inline void DREMTubesEventAction::AddVectorCher(G4int fiber, G4int n) {
    VectorSignalsCher.at(fiber) = VectorSignalsCher.at(fiber) + n;
}

inline void DREMTubesEventAction::AddVecTowerE(G4int TowerID, G4double de) {
    VecTowerE.at(TowerID) += de;
}

inline void DREMTubesEventAction::AddVecSPMT(G4int PMTID, G4double de) {
    VecSPMT.at(PMTID) += de;
}

inline void DREMTubesEventAction::AddVecCPMT(G4int PMTID, G4double de) {
    VecCPMT.at(PMTID) += de;
}

inline void DREMTubesEventAction::AddVecLeakCounter(G4int LCID, G4double de) {
    VecLeakCounter.at(LCID) += de;
}

inline void DREMTubesEventAction::AddScin(G4double de){
    EnergyScin += de;
}

inline void DREMTubesEventAction::AddCher(G4double de){
    EnergyCher += de;
}

inline void DREMTubesEventAction::Addenergy(G4double de){
    EnergyDepCalo += de;
}

inline void DREMTubesEventAction::AddPSEnergy(G4double de){
    PSEnergy += de;
}
#endif

//**************************************************