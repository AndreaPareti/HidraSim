//**************************************************
// \file DREMTubesCalorimeterSD.cc
// \first implementation of HiDRa DRCal calorimeter sensitive detector
//**************************************************

#include "DREMTubesCalorimeterSD.hh"
#include "DREMTubesGeoPar.hh"
#include "DREMTubesSignalHelper.hh"

#include "G4HCofThisEvent.hh"
#include "G4Event.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4OpticalPhoton.hh"
#include "G4SDManager.hh"
#include "G4Step.hh"
#include "G4StepPoint.hh"
#include "G4SystemOfUnits.hh"
#include "G4TouchableHandle.hh"
#include "G4Tubs.hh"
#include "G4VPhysicalVolume.hh"
#include "Randomize.hh"

#include <algorithm>
#include <cmath>
#include <cstdint>

DREMTubesCalorimeterSD::DREMTubesCalorimeterSD(
    const G4String& name,
    const G4String& hitsCollectionName,
    G4bool stepSmearing)
    : G4VSensitiveDetector(name), fStepSmearing(stepSmearing)
{
    collectionName.insert(hitsCollectionName);
}

void DREMTubesCalorimeterSD::Initialize(G4HCofThisEvent* hitCollection)
{
    fHitsCollection = new DREMTubesCalorimeterHitsCollection(
        SensitiveDetectorName, collectionName[0]);
    fHitLookup.clear();

    // Independent of the transport and legacy RNG, including worker scheduling.
    if (fStepSmearing) {
        auto* manager = G4RunManager::GetRunManager();
        const auto* run = manager ? manager->GetCurrentRun() : nullptr;
        const auto* event = manager ? manager->GetCurrentEvent() : nullptr;
        std::seed_seq seed{SmearingSeed, run ? unsigned(run->GetRunID()) : 0u,
                          event ? unsigned(event->GetEventID()) : 0u};
        fSmearingEngine.seed(seed);
    }

    if (fHitsCollectionID < 0) {
        const G4String fullCollectionName =
            SensitiveDetectorName + "/" + collectionName[0];
        fHitsCollectionID =
            G4SDManager::GetSDMpointer()->GetCollectionID(fullCollectionName);
    }

    hitCollection->AddHitsCollection(fHitsCollectionID, fHitsCollection);
}

G4bool DREMTubesCalorimeterSD::ProcessHits(
    G4Step* step,
    G4TouchableHistory*)
{
    const auto touchable = step->GetPreStepPoint()->GetTouchableHandle();
    const G4String& volumeName = touchable->GetVolume()->GetName();
    const G4bool isScintillation =
        volumeName == "Core_S_fiber" || volumeName == "Clad_S_fiber";
    const G4bool isCherenkov =
        volumeName == "Core_C_fiber" || volumeName == "Clad_C_fiber";

    if (!isScintillation && !isCherenkov) {
        return false;
    }

    const G4double energyDeposit = step->GetTotalEnergyDeposit();
    G4double productionTime = 0.;
    G4double driftTime = 0.;
    G4double distanceToReadout = 0.;
    const G4bool trappedPhoton = isCherenkov &&
        GetCherenkovPhotonTiming(
            step, productionTime, driftTime, distanceToReadout);
    if (energyDeposit <= 0. && !trappedPhoton) {
        return false;
    }

    const G4int fiberID = touchable->GetCopyNumber(1);
    const G4int towerID = touchable->GetCopyNumber(3);
    const std::uint64_t hitKey = MakeHitKey(towerID, fiberID, isCherenkov);

    auto found = fHitLookup.find(hitKey);
    DREMTubesCalorimeterHit* hit = nullptr;

    if (found == fHitLookup.end()) {
        hit = new DREMTubesCalorimeterHit;
        hit->SetTowerID(towerID);
        hit->SetFiberID(fiberID);
        hit->SetCherenkov(isCherenkov);
        fHitsCollection->insert(hit);
        fHitLookup.emplace(hitKey, hit);
    } else {
        hit = found->second;
    }

    if (energyDeposit > 0.) {
        hit->AddEnergyDeposit(energyDeposit);
        if (isScintillation && step->GetTrack()->GetDefinition()->GetPDGCharge() != 0.)
            RecordScintillation(*hit, *step);
    }

    // The independent legacy readout runs next, even when this draw is zero.
    // Only the stepping action terminates fibre photons.
    if (trappedPhoton) {
        const auto mean = DREMTubesSignalHelper::Instance()->GetCherPEPerPhoton();
        const auto count = fStepSmearing ? std::poisson_distribution<int>(mean)(fSmearingEngine) : 1;
        hit->AddPhotonCount(count, productionTime, driftTime, distanceToReadout);
    }
    return true;
}

void DREMTubesCalorimeterSD::RecordScintillation(
    DREMTubesCalorimeterHit& hit, const G4Step& step)
{
    const auto* pre = step.GetPreStepPoint();
    const auto* post = step.GetPostStepPoint();
    const auto touchable = pre->GetTouchableHandle();
    const auto* fiber = dynamic_cast<const G4Tubs*>(touchable->GetSolid());
    if (!fiber) return;

    auto* signal = DREMTubesSignalHelper::Instance();
    const auto length = step.GetStepLength();
    const auto deposit = step.GetTotalEnergyDeposit();
    const auto visible = length > 0. ? signal->ApplyBirks(deposit, length) : deposit;

    // Parameterised scintillation starts at the charged step midpoint.
    const auto midpoint = 0.5 * (pre->GetPosition() + post->GetPosition());
    const auto local = touchable->GetHistory()->GetTopTransform().TransformPoint(midpoint);
    const auto distance = std::max(0., fiber->GetZHalfLength() - local.z());
    const auto drift = distance / ScintillationEffectiveVelocity;
    auto production = 0.5 * (pre->GetGlobalTime() + post->GetGlobalTime());
    // Optional emission delay for future studies (also update timing metadata).
    // production -= ScintillationNominalDecayTime * std::log(1. - G4UniformRand());

    if (fStepSmearing) {
        const auto mean = visible / MeV * signal->GetScinPEPerMeV();
        const auto count = std::poisson_distribution<int>(mean)(fSmearingEngine);
        hit.AddPhotonCount(count, production, drift, distance);
    } else {
        hit.AddScintillationEnergy(visible / MeV, production, drift, distance);
    }
}

G4bool DREMTubesCalorimeterSD::GetCherenkovPhotonTiming(
    G4Step* step,
    G4double& productionTime,
    G4double& driftTime,
    G4double& distanceToReadout)
{
    if (!DREMTubesSignalHelper::IsTrappedPhoton(step)) return false;
    const auto* track = step->GetTrack();
    const auto touchable = step->GetPreStepPoint()->GetTouchableHandle();
    const auto* fiber = dynamic_cast<const G4Tubs*>(touchable->GetSolid());
    if (!fiber) {
        return false;
    }

    const auto& globalToLocal =
        touchable->GetHistory()->GetTopTransform();
    const G4ThreeVector localVertex =
        globalToLocal.TransformPoint(track->GetVertexPosition());
    distanceToReadout = std::max(0., fiber->GetZHalfLength() - localVertex.z());
    // Optional angular drift for future studies. Both directions are accepted.
    // const auto direction = globalToLocal.TransformAxis(track->GetVertexMomentumDirection());
    // const auto axialVelocity = track->GetVelocity() * std::abs(direction.z());
    // if (axialVelocity <= 0.) return false;
    // driftTime = distanceToReadout / axialVelocity;

    // Local time is the elapsed time since this optical track was created.
    productionTime = track->GetGlobalTime() - track->GetLocalTime();
    driftTime = distanceToReadout / CherenkovEffectiveVelocity;
    return true;
}

std::uint64_t DREMTubesCalorimeterSD::MakeHitKey(
    G4int towerID,
    G4int fiberID,
    G4bool isCherenkov)
{
    const auto tower = static_cast<std::uint64_t>(static_cast<std::uint32_t>(towerID));
    const auto fiber = static_cast<std::uint64_t>(static_cast<std::uint32_t>(fiberID));
    const auto type = static_cast<std::uint64_t>(isCherenkov ? 1 : 0);
    return (type << 63) | (tower << 32) | fiber;
}

//**************************************************
