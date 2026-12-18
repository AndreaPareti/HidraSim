//**************************************************
// \file DREMTubesCalorimeterHit.cc
// \brief Implementation of a binned dual-readout PE hit
//**************************************************

#include "DREMTubesCalorimeterHit.hh"
#include "DREMTubesGeoPar.hh"

#include "G4ios.hh"

namespace {

G4int FindTimeBin(G4double time)
{
    if (time < CalorimeterTimeStart) {
        return 0;
    }
    if (time >= CalorimeterTimeEnd) {
        return NofCalorimeterTimeBins + 1;
    }
    return 1 + static_cast<G4int>(
        (time - CalorimeterTimeStart) / CalorimeterTimeBinWidth);
}

G4int FindDistanceBin(G4double distance)
{
    if (distance < CalorimeterDistanceStart) {
        return 0;
    }
    if (distance >= CalorimeterDistanceEnd) {
        return NofCalorimeterDistanceBins + 1;
    }
    return 1 + static_cast<G4int>(
        (distance - CalorimeterDistanceStart) /
        CalorimeterDistanceBinWidth);
}

} // namespace

G4ThreadLocal G4Allocator<DREMTubesCalorimeterHit>* DREMTubesCalorimeterHitAllocator = nullptr;

void DREMTubesCalorimeterHit::AddPhotonCount(
    G4int count,
    G4double productionTime,
    G4double driftTime,
    G4double distanceToReadout)
{
    if (count <= 0) return;
    fPhotonCount += count;

    const G4int productionTimeBin = FindTimeBin(productionTime);

    // Arrival time combines the event-level production time with the
    // parameterised propagation time to the positive-z fibre end.
    const G4double hitTime = productionTime + driftTime;

    const G4int timeBin = FindTimeBin(hitTime);
    const G4int distanceBin = FindDistanceBin(distanceToReadout);

    // Photons sharing all three coordinates are aggregated into one cell.
    fPhotonBinStructure[{productionTimeBin, timeBin, distanceBin}] += count;
}

void DREMTubesCalorimeterHit::Print()
{
    G4cout << "DREMTubes calorimeter hit: tower " << fTowerID
           << ", fiber " << fFiberID
           << ", type " << (fIsCherenkov ? "Cherenkov" : "scintillation")
           << ", generated PE " << fPhotonCount
           << G4endl;
}

//**************************************************
