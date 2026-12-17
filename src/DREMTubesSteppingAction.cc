//**************************************************
// \file DREMTubesSteppingAction.cc
// \brief: Implementation of 
//         DREMTubesSteppingAction.cc
// \author: Lorenzo Pezzotti (CERN EP-SFT-sim)
//          @lopezzot
// \start date: 7 July 2021
//**************************************************

//Includers from project files
//
#include "DREMTubesSteppingAction.hh"
#include "DREMTubesEventAction.hh"
#include "DREMTubesDetectorConstruction.hh"

//Includers from Geant4
//
#include <cstdlib>
#include "G4Step.hh"
#include "G4RunManager.hh"
#include "G4OpticalPhoton.hh"

//Define constructor
//
DREMTubesSteppingAction::DREMTubesSteppingAction( DREMTubesEventAction* eventAction,
						  const DREMTubesDetectorConstruction* detConstruction,
                                                  const G4bool FullOptic)
    : G4UserSteppingAction(),
    fEventAction(eventAction),
    fDetConstruction(detConstruction),
    fFullOptic(FullOptic) {
		
        fSignalHelper = DREMTubesSignalHelper::Instance(); 
		
}

//Define de-constructor
//
DREMTubesSteppingAction::~DREMTubesSteppingAction() {}

//Define UserSteppingAction() method
//
void DREMTubesSteppingAction::UserSteppingAction( const G4Step* step ) {
    
    AuxSteppingAction(step);
    if (fFullOptic) {
        G4cerr << "ERROR: FULL OPTICS NOT SUPPORTED IN THIS VERSION" << G4endl;
        std::abort();
    }
    FastSteppingAction(step);
}

//Define AuxSteppingAction() method
//
void DREMTubesSteppingAction::AuxSteppingAction( const G4Step* step ) {

    // Get step info
    //
    G4VPhysicalVolume* volume 
        = step->GetPreStepPoint()->GetTouchableHandle()->GetVolume();
    G4double edep = step->GetTotalEnergyDeposit();

    //--------------------------------------------------
    //Store auxiliary information from event steps
    //--------------------------------------------------

    if ( volume->GetName() == "leakageabsorberl"){
        fEventAction->AddEscapedEnergyl(step->GetTrack()->GetKineticEnergy());
        step->GetTrack()->SetTrackStatus(fStopAndKill);
    } 
    if ( volume->GetName() == "leakageabsorberd" ){
        fEventAction->AddEscapedEnergyd(step->GetTrack()->GetKineticEnergy());
        step->GetTrack()->SetTrackStatus(fStopAndKill);
    }

    // Backscattering particles
    const auto* preStep = step->GetPreStepPoint();

    if (volume == fDetConstruction->GetBackscatterPV() &&
        preStep->GetStepStatus() == fGeomBoundary) {

        G4ThreeVector globalDir = preStep->GetMomentumDirection();

        G4AffineTransform transform =
            preStep->GetTouchableHandle()
                ->GetHistory()->GetTopTransform();

        G4ThreeVector localDir =
            transform.TransformAxis(globalDir);

        if (localDir.z() < 0.) {

            // Particle moving backwards: backscattering
            fEventAction->AddBackscatterEnergy(
                preStep->GetKineticEnergy()
            );

            step->GetTrack()->SetTrackStatus(fStopAndKill);
        }
    }

    if ( volume->GetName() == "Clad_S_fiber" ||
         volume->GetName() == "Core_S_fiber" ||
	 volume->GetName() == "Abs_Scin_fiber"  ||
	 volume->GetName() == "Clad_C_fiber" ||
	 volume->GetName() == "Core_C_fiber" ||
         volume->GetName() == "Abs_Cher_fiber"  ) {
        fEventAction->AddVecTowerE(fDetConstruction->GetTowerID(step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(3)),
				  edep );
    }
    	
    if ( volume->GetName() == "Preshower_scin" || volume->GetName() == "Preshower_pb" ){
        fEventAction->AddPSEnergy( edep );
    }
    
    if(volume->GetName() == "leakbox"){
        G4int LCID = step->GetPreStepPoint()->GetTouchableHandle()->GetCopyNumber(0);
        fEventAction->AddVecLeakCounter(LCID, edep); 

    }

    if ( volume != fDetConstruction->GetWorldPV() &&
         //volume != fDetConstruction->GetLeakCntPV() &&
         volume != fDetConstruction->GetLeakCntlPV() &&
         volume != fDetConstruction->GetLeakCntdPV() &&
         volume->GetName() != "Preshower_scin" &&
         volume->GetName() != "Preshower_pb" &&
         volume->GetName() != "leakbox" &&
         volume != fDetConstruction->GetBackscatterPV() ) { fEventAction->Addenergy(edep); }
   
    if ( step->GetTrack()->GetTrackID() == 1 &&
        step->GetTrack()->GetCurrentStepNumber() == 1){
        //Save primary particle energy and name
        //
        fEventAction->SavePrimaryPDGID(step->GetTrack()->GetDefinition()->GetPDGEncoding());
        fEventAction->SavePrimaryEnergy(step->GetTrack()->GetVertexKineticEnergy());
        fEventAction->SavePrimaryXY(step->GetTrack()->GetPosition().x(),
                                    step->GetTrack()->GetPosition().y());

    }
}

//Define FastSteppingAction() method
//
void DREMTubesSteppingAction::FastSteppingAction( const G4Step* step ) { 
		
    const auto* volume = step->GetPreStepPoint()->GetPhysicalVolume();
    const auto edep = step->GetTotalEnergyDeposit();
    const auto steplength = step->GetStepLength();
    const auto& name = volume->GetName();
    const bool scin = name == "Core_S_fiber" || name == "Clad_S_fiber";
    const bool cher = name == "Core_C_fiber" || name == "Clad_C_fiber";
    if (!scin && !cher) return;

    auto* track = step->GetTrack();
    if (cher) fEventAction->AddCher(edep);

    // Keep the original PMT draw even for SiPM towers, preserving the legacy
    // random sequence. The sensitive detector makes its own independent draw.
    const bool ionizing = scin && track->GetDefinition()->GetPDGCharge() != 0. && steplength > 0.;
    if (ionizing || (cher && DREMTubesSignalHelper::IsTrappedPhoton(step))) {
        const auto touchable = step->GetPreStepPoint()->GetTouchableHandle();
        const auto tower = fDetConstruction->GetTowerID(touchable->GetCopyNumber(3));
        const auto sipm = fDetConstruction->GetSiPMTower(tower);
        const auto distance = fSignalHelper->GetDistanceToSiPM(step);
        if (scin) {
            fEventAction->AddScin(edep);
            const auto visible = fSignalHelper->ApplyBirks(edep, steplength);
            const auto pmt = fSignalHelper->AttenuateSSignal(
                fSignalHelper->SmearSSignalPMT(visible), distance);
            if (sipm < 0) {
                fEventAction->AddVecSPMT(tower, pmt);
            } else {
                const auto pe = fSignalHelper->AttenuateSSignal(
                    fSignalHelper->SmearSSignalSiPM(visible), distance);
                const auto fibre = fDetConstruction->GetSiPMID(touchable->GetCopyNumber(1));
                fEventAction->AddVectorScin(pe, sipm * NoFibersTower + fibre);
            }
        } else {
            const auto pmt = fSignalHelper->AttenuateCSignal(
                fSignalHelper->SmearCSignalPMT(), distance);
            if (sipm < 0) {
                fEventAction->AddVecCPMT(tower, pmt);
            } else {
                const auto pe = fSignalHelper->AttenuateCSignal(
                    fSignalHelper->SmearCSignalSiPM(), distance);
                const auto fibre = fDetConstruction->GetSiPMID(touchable->GetCopyNumber(1));
                fEventAction->AddVectorCher(sipm * NoFibersTower + fibre, pe);
            }
        }
    }

    // Both readouts have now evaluated this step. Terminate accepted and
    // rejected fibre photons here, once, in both modes.
    if (track->GetDefinition() == G4OpticalPhoton::Definition() && track->GetTrackStatus() == fAlive)
        track->SetTrackStatus(fStopAndKill);
}
