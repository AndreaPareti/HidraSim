// Measure charge and timing from sampled SiPM waveforms.
// Normalize the full integral to the area of one photoelectron and use the first
// threshold crossing and its falling edge to measure pulse timing.

#include "Waveform.hh"
#include "SiPMSensor.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace hidra::digitizer {
namespace {
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
double Integral(const std::vector<float>& w, double dt) {
    return std::accumulate(w.begin(), w.end(), 0.) * dt; // Sample amplitudes [PE] integrated over ns.
}
std::uint64_t Mix(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30U)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27U)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31U);
}
} // namespace
std::uint64_t ChannelSeed(std::uint64_t seed, std::uint64_t entry, bool cher, int tower, int fibre) {
    // Ordered mixing avoids collisions from swapping tower/fibre coordinates.
    auto x = Mix(seed);
    for (auto v : {entry, std::uint64_t(cher), std::uint64_t(tower), std::uint64_t(fibre)})
        x = Mix(x ^ v);
    return x ? x : 1;
}
double SinglePEArea(const SensorSettings& settings, std::uint64_t seed) {
    // An isolated pulse with suppressed noise/correlated effects defines the charge unit.
    sipm::SiPMSensor sensor(MakeSinglePEReferenceProperties(settings));
    sensor.rng().seed(seed);
    sensor.addPhoton(0.);
    sensor.runEvent();
    const auto signal = sensor.signal();
    const double area = Integral(signal.waveform(), signal.sampling());
    if (!std::isfinite(area) || area <= 0.)
        throw std::runtime_error("invalid single-PE reference area");
    return area;
}
Features ExtractFeatures(const std::vector<float>& w, double dt, double area, double threshold,
                         double start) {
    if (!(dt > 0.) || !(area > 0.) || !(threshold > 0.) || !std::isfinite(start) || !std::isfinite(dt) ||
        !std::isfinite(area) || !std::isfinite(threshold))
        throw std::runtime_error("invalid waveform feature settings");
    Features f{Integral(w, dt), 0., w.empty() ? nan : *std::max_element(w.begin(), w.end()), nan, 0., false};
    f.charge_PE = f.integral_PE_ns / area; // Normalize to the single-PE reference pulse area.
    for (std::size_t i = 0; i < w.size(); ++i) {
        if (!std::isfinite(w[i]))
            throw std::runtime_error("nonfinite waveform sample");
    }
    // Charge includes the whole window; search only for the first above-threshold pulse.
    const auto above = std::find_if(w.begin(), w.end(), [=](float v) { return v >= threshold; });
    if (above == w.end())
        return f; // Subthreshold: charge retained, ToA=NaN and ToT=0.
    const auto rising = static_cast<std::size_t>(above - w.begin());
    const bool leftClipped = rising == 0; // No earlier sample exists to locate the rising crossing.
    // Interpolate between the adjacent samples surrounding the rising threshold crossing.
    const double rise =
        leftClipped ? 0. : (rising - 1. + (threshold - w[rising - 1]) / (w[rising] - w[rising - 1])) * dt;
    f.toa_ns = start + rise; // Restore the absolute simulation time.
    for (std::size_t i = rising + 1; i < w.size(); ++i) {
        if (w[i] >= threshold)
            continue;
        // The first falling crossing closes ToT; later separated pulses contribute only to charge.
        const double fall = (i - 1. + (w[i - 1] - threshold) / (w[i - 1] - w[i])) * dt;
        f.tot_ns = leftClipped ? nan : fall - rise; // Boundary-clipped pulses have undefined width.
        f.clipped = leftClipped;
        return f;
    }
    f.tot_ns = nan; // The pulse remains above threshold at the window end.
    f.clipped = true;
    return f;
}
} // namespace hidra::digitizer
