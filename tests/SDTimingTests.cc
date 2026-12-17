// Exercise the real sensitive detector with known steps and optical boundaries.
#include "DREMTubesCalorimeterSD.hh"
#include "DREMTubesGeoPar.hh"
#include "DREMTubesSignalHelper.hh"
#include "G4Box.hh"
#include "G4DynamicParticle.hh"
#include "G4Electron.hh"
#include "G4HCofThisEvent.hh"
#include "G4LogicalVolume.hh"
#include "G4Material.hh"
#include "G4NavigationHistory.hh"
#include "G4OpBoundaryProcess.hh"
#include "G4OpticalPhoton.hh"
#include "G4PVPlacement.hh"
#include "G4ProcessManager.hh"
#include "G4SDManager.hh"
#include "G4Step.hh"
#include "G4TouchableHistory.hh"
#include "G4Tubs.hh"
#include "Randomize.hh"
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
void Check(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}
class Boundary : public G4OpBoundaryProcess {
public:
    G4OpBoundaryProcessStatus GetStatus() const override { return TotalInternalReflection; }
};
}

int main() {
    try {
        auto* photon = G4OpticalPhoton::Definition();
        photon->SetProcessManager(new G4ProcessManager(photon));
        photon->GetProcessManager()->AddDiscreteProcess(new Boundary);
        auto* sd = new DREMTubesCalorimeterSD("/DREMTubes/CalorimeterSD", "CalorimeterHits");
        G4SDManager::GetSDMpointer()->AddNewDetector(sd);
        G4HCofThisEvent event(G4SDManager::GetSDMpointer()->GetCollectionCapacity());
        sd->Initialize(&event);

        auto* material = new G4Material("test", 1., 1.*g/mole, 1.*g/cm3);
        auto place = [&](const char* name, int copy, G4LogicalVolume* mother, G4VSolid* solid) {
            auto* logical = new G4LogicalVolume(solid, material, name);
            return new G4PVPlacement(nullptr, {}, logical, name, mother, false, copy);
        };
        auto* world = place("world", 0, nullptr, new G4Box("world", 2.*m, 2.*m, 2.*m));
        auto* tower = place("tower", 3, world->GetLogicalVolume(), new G4Box("tower", m, m, m));
        auto* holder = place("holder", 0, tower->GetLogicalVolume(), new G4Box("holder", m, m, m));
        auto* wrapper = place("wrapper", 7, holder->GetLogicalVolume(),
            new G4Tubs("wrapper", 0., mm, 1250.*mm, 0., CLHEP::twopi));
        auto touch = [&](const char* name) {
            auto* core = place(name, 0, wrapper->GetLogicalVolume(),
                new G4Tubs(name, 0., .5*mm, 1250.*mm, 0., CLHEP::twopi));
            G4NavigationHistory history;
            history.SetFirstEntry(world);
            history.NewLevel(tower, kNormal, 3);
            history.NewLevel(holder, kNormal, 0);
            history.NewLevel(wrapper, kNormal, 7);
            history.NewLevel(core, kNormal, 0);
            return G4TouchableHandle(new G4TouchableHistory(history));
        };
        auto deposit = [&](bool cher, double z, double cosine) {
            G4ParticleDefinition* particle = photon;
            if (!cher) particle = G4Electron::Definition();
            G4Track track(new G4DynamicParticle(particle, {1., 0., 0.}, 3.*eV), 10.*ns, {});
            track.SetVertexPosition({0., 0., z});
            track.SetVertexMomentumDirection({std::sqrt(1.-cosine*cosine), 0., cosine});
            // Deliberately different from c/n: simplified timing uses the index.
            track.SetVelocity(200.*mm/ns);
            track.SetLocalTime(1.*ns);
            G4Step step;
            step.SetTrack(&track);
            step.SetStepLength(10.*mm);
            step.SetTotalEnergyDeposit(cher ? 0. : 2.*MeV);
            step.GetPreStepPoint()->SetTouchableHandle(touch(cher ? "Core_C_fiber" : "Core_S_fiber"));
            step.GetPreStepPoint()->SetPosition({0., 0., z-5.*mm});
            step.GetPostStepPoint()->SetPosition({0., 0., z+5.*mm});
            step.GetPreStepPoint()->SetGlobalTime(10.*ns);
            step.GetPostStepPoint()->SetGlobalTime(11.*ns);
            Check(sd->ProcessHits(&step, nullptr), "SD rejected a controlled contribution");
            Check(track.GetTrackStatus() == (cher ? fStopAndKill : fAlive), "unexpected track status");
        };
        G4Random::setTheSeed(12345);
        const auto rng = G4Random::getTheEngine()->put();
        for (double z : {-100.*mm, 1250.*mm}) {
            deposit(false, z, 1.);
            for (double cosine : {-1., -.2, 0., .2, 1.}) deposit(true, z, cosine);
        }
        Check(G4Random::getTheEngine()->put() == rng, "simplified SD timing consumed random numbers");
        const auto id = G4SDManager::GetSDMpointer()->GetCollectionID("CalorimeterHits");
        const auto* hits = static_cast<DREMTubesCalorimeterHitsCollection*>(event.GetHC(id));
        Check(hits && hits->entries() == 2, "incorrect tower/fibre aggregation");
        for (const auto* hit : *hits->GetVector()) {
            Check(hit->GetTowerID() == 3 && hit->GetFiberID() == 7, "incorrect touchable mapping");
            auto checkTime = [&](const auto& cell, bool cher) {
                const auto& key = cell.first;
                const int distanceBin = std::get<2>(key);
                const double distance = distanceBin == 1 ? 0. : 1350.*mm;
                Check(distanceBin == 1 || distanceBin == 136, "incorrect production distance");
                const double production = (cher ? 9. : 10.5)*ns;
                const double expected = production + distance*(cher ? 1.49 : 1.59)/c_light;
                const double recorded = (std::get<1>(key)-.5)*.1*ns;
                const double recordedProduction = (std::get<0>(key)-.5)*.1*ns;
                Check(std::abs(recorded-expected) <= .050001*ns, "arrival differs from t+n*d/c");
                Check(std::abs(recordedProduction-production) <= .050001*ns, "incorrect production time");
            };
            if (hit->IsCherenkov()) {
                Check(hit->GetPhotonCount() == 10, "Cherenkov photon count changed");
                Check(hit->GetPhotonBinStructure().size() == 2, "Cherenkov timing depends on angle");
                for (const auto& cell : hit->GetPhotonBinStructure()) {
                    Check(cell.second == 5, "photon directions were not grouped at the same time");
                    checkTime(cell, true);
                }
            } else {
                Check(hit->GetScintillationBinStructure().size() == 2, "unexpected scintillation time cells");
                double total = 0.;
                for (const auto& cell : hit->GetScintillationBinStructure()) {
                    checkTime(cell, false);
                    total += cell.second;
                }
                const double expected = 2.*DREMTubesSignalHelper::Instance()->ApplyBirks(2.*MeV, 10.*mm);
                Check(std::abs(total-expected) < 1.e-12, "visible energy changed");
            }
        }
        Check(ScintillationDecayTime == 0., "effective delay must be zero");
        G4HCofThisEvent next(G4SDManager::GetSDMpointer()->GetCollectionCapacity());
        sd->Initialize(&next);
        Check(static_cast<DREMTubesCalorimeterHitsCollection*>(next.GetHC(id))->entries() == 0, "event reset failed");
        std::cout << "Direct SD timing, binning, angle independence, energy and RNG checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
