// Write a small Geant4-like ROOT tree with unordered event IDs and an empty event.
// The failure argument can introduce malformed branches or values for rejection tests.

#include <TFile.h>
#include <TTree.h>
#include <vector>
void MakePipelineFixture(const char* path, const char* failure = "") {
    TFile file(path, "RECREATE");
    TTree tree("DREMTubesout", "pipeline fixture");
    int event = 0, nt = 1000, nd = 250;
    double ts = 0, tw = .1, ds = 0, dw = 10;
    float extra = 1.25;
    int fixed[3] = {3, 1, 4};
    bool flag = true;
    std::vector<double> legacy{2, 4};
    std::vector<int> tower, fibre, time, distance, production, photons;
    std::vector<double> visible;
    tree.Branch("EventID", &event);
    tree.Branch("ExtraFloat", &extra);
    tree.Branch("Flag", &flag);
    tree.Branch("FixedArray", fixed, "FixedArray[3]/I");
    tree.Branch("LegacyVector", &legacy);
    const bool oldNames = std::string(failure) == "unit-suffixed";
    tree.Branch(oldNames ? "CaloTimeStart_ns" : "CaloTimeStart", &ts);
    tree.Branch(oldNames ? "CaloTimeBinWidth_ns" : "CaloTimeBinWidth", &tw);
    tree.Branch("CaloTimeNBins", &nt);
    tree.Branch(oldNames ? "CaloDistanceStart_mm" : "CaloDistanceStart", &ds);
    tree.Branch(oldNames ? "CaloDistanceBinWidth_mm" : "CaloDistanceBinWidth", &dw);
    tree.Branch("CaloDistanceNBins", &nd);
    double decay = 1., velocity = 188., entryTime = 0.;
    tree.Branch(oldNames ? "ScintillationDecayTime_ns" : "ScintillationDecayTime", &decay);
    tree.Branch(oldNames ? "ScintillationEffectiveVelocity_mm_per_ns" : "ScintillationEffectiveVelocity",
                &velocity);
    tree.Branch(oldNames ? "PrimaryCalorimeterEntryTime_ns" : "PrimaryCalorimeterEntryTime", &entryTime);
    if (std::string(failure) == "ambiguous")
        tree.Branch("CaloTimeStart_ns", &ts);
    for (auto* type : {"DREMTScin", "DREMTCher"}) {
        std::string p = std::string(type) + ".";
        tree.Branch((p + "TowerID").c_str(), &tower);
        tree.Branch((p + "CellID").c_str(), &fibre);
        tree.Branch((p + "ArrivalTimeBin").c_str(), &time);
        tree.Branch((p + "DistanceBin").c_str(), &distance);
        tree.Branch((p + "ProductionTimeBin").c_str(), &production);
    }
    if (std::string(failure) != "raw-energy") {
        tree.Branch("DREMTScin.nDetectedPE", &photons);
        tree.Branch("DREMTCher.nDetectedPE", &photons);
    } else {
        tree.Branch("DREMTScin.energy", &visible);
        tree.Branch("DREMTCher.energy", &photons);
    }
    for (int id : {7, 2, 99}) {
        event = id;
        extra = id + .25;
        flag = id != 2;
        legacy = {double(id), 4};
        tower = {0, 0, 1};
        fibre = {0, 1, 0};
        time = {50, 1001, 60};
        distance = {1, 250, 100};
        production = {1, 2, 3};
        visible = {10, 5, 20};
        photons = {200, 100, 400};
        if (id == 2) {
            tower.clear();
            fibre.clear();
            time.clear();
            distance.clear();
            production.clear();
            visible.clear();
            photons.clear();
        }
        if (id == 7 && std::string(failure) == "mismatch")
            fibre.pop_back();
        if (id == 7 && std::string(failure) == "negative")
            photons[0] = -1;
        if (id == 7 && std::string(failure) == "channel")
            fibre[0] = 9999;
        tree.Fill();
    }
    tree.Write();
}
