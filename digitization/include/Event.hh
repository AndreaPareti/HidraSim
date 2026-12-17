#pragma once
#include <RtypesCore.h>
#include <vector>

namespace hidra::digitizer {
struct Binning {
    double start{}, width{};
    int count{};
};

// One row per occupied cell, as stored by the Geant4 sensitive detector.
struct Cell {
    int tower, fibre, arrivalBin, distanceBin;
    double amount; // Step PE, or raw visible MeV (S) / trapped photons (C).
};

struct RawEvent {
    Binning time, distance;
    std::vector<Cell> scintillation, cherenkov;
    bool stepSmeared{};
};

struct PMTData {
    std::vector<int> towers;
    std::vector<Long64_t> counts;
    std::vector<double> times;
};

struct FibreData {
    std::vector<int> towers, fibres;
    std::vector<double> x, y;
    // One sparse list of (PE count, absolute time in ns) per active fibre.
    std::vector<std::vector<double>> counts, times;
};

struct Signal {
    PMTData pmt;
    FibreData sipm;
    Long64_t pmtPE{}, sipmPE{}, totalPE{};
};

struct ProcessedEvent {
    Signal scintillation, cherenkov;
};
} // namespace hidra::digitizer
