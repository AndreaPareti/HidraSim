// Define the settings shared by the JSON reader and the detector stages.
// Postprocessing selects the target yields. Sensor settings control the waveform.

#pragma once
#include "SiPMProperties.h"
#include <nlohmann/json.hpp>
#include <cstdint>
#include <string>

namespace hidra::digitizer {
using Json = nlohmann::json;

struct Response {
    double yield;
    bool attenuate;
    double length_mm;
};

struct PostSettings {
    unsigned seed;
    int threshold;
    Response pmtScin, pmtCher, sipmScin, sipmCher;
};

struct SensorSettings {
    double size_mm{};
    double pitch_um{};
    double sampling_ns{};
    double signalLength_ns{};
    double riseTime_ns{};
    double fallTimeFast_ns{};
    double recoveryTime_ns{};
    double snr_dB{};
    double cellToCellGainVariation{};

    bool slowComponentEnabled{};
    double fallTimeSlow_ns{};
    double slowComponentFraction{};

    bool darkCountsEnabled{};
    double darkCountRate_Hz{};
    bool crossTalkEnabled{};
    double crossTalkProbability{};
    bool delayedCrossTalkEnabled{};
    double delayedCrossTalkFraction{};
    double delayedCrossTalkTau_ns{};
    bool afterPulsingEnabled{};
    double afterPulseProbability{};
    double afterPulseTauFast_ns{};
    double afterPulseTauSlow_ns{};
    double afterPulseSlowFraction{};

    std::string hitDistribution{};
};

struct SensorPair {
    std::uint64_t seed;
    double waveformThreshold_PE;
    SensorSettings scintillation, cherenkov;
};

struct OutputSettings {
    bool keepSDInfo;
    bool keepProcessed{false};
    bool debug;
    unsigned waveforms;
};

struct Configuration {
    PostSettings post{};
    SensorPair sensors{};
    OutputSettings output{};
    Json effective;
};

Configuration ReadConfiguration(const std::string& path, const std::string& mode);
sipm::SiPMProperties MakeProperties(const SensorSettings& settings);
sipm::SiPMProperties MakeSinglePEReferenceProperties(const SensorSettings& settings);
} // namespace hidra::digitizer
