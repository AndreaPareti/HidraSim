// Define the measurements extracted from a sampled pulse and their units.
// The helpers also provide the single-PE calibration and a repeatable channel seed.

#pragma once
#include "Configuration.hh"
#include <cstdint>
#include <vector>

namespace hidra::digitizer {
struct Features {
    double integral_PE_ns;
    double charge_PE;
    double peak_PE;
    double toa_ns;
    double tot_ns;
    bool clipped;
};
double SinglePEArea(const SensorSettings& settings, std::uint64_t seed);
Features ExtractFeatures(const std::vector<float>& waveform, double sampling_ns, double singlePEArea_PE_ns,
                         double threshold_PE, double start_ns = 0.);
std::uint64_t ChannelSeed(std::uint64_t seed, std::uint64_t entry, bool cherenkov, int tower, int fibre);
} // namespace hidra::digitizer
