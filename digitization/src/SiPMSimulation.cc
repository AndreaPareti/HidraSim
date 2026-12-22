// Simulate one waveform per active fibre from its PE counts and arrival times.
// Each fibre has its own random stream and a fresh sensor state.
// Return input PE, charge, arrival time and time over threshold for each channel.

#include "SiPMSimulation.hh"
#include "Waveform.hh"
#include "Geometry.hh"
#include <TDirectory.h>
#include <TParameter.h>
#include <numeric>

namespace hidra::digitizer {
using pipeline::Require;
Sensor::Sensor(const SensorSettings& config, const std::string& type, std::uint64_t seed)
    : sensor(MakeProperties(config)), settings(config), area(SinglePEArea(config, seed)),
      inputVsCharge(("Debug" + type + "InputPEVsCharge").c_str(),
                    "Input PE versus charge;input PE;charge [PE]", 250, 0, 2500, 250, 0, 2500),
      chargeRatio(("Debug" + type + "ChargeOverInputPE").c_str(),
                  "Charge / input PE;charge / input PE;fibres", 240, 0, 2.4) {
    inputVsCharge.SetDirectory(nullptr);
    chargeRatio.SetDirectory(nullptr);
}
void Sensor::Process(const FibreData& in, OutputChannels& out, const Configuration& config, Long64_t entry,
                     bool cher, double start) {
    const auto& options = config.output;
    const double threshold = config.sensors.waveformThreshold_PE;
    const auto nFibres = in.fibres.size();
    Require(in.towers.size() == nFibres && in.x.size() == nFibres && in.y.size() == nFibres &&
                in.counts.size() == nFibres && in.times.size() == nFibres,
            "mismatched SiPM collection lengths");

    // Each index identifies one active fibre. Several fibres can share a tower ID.
    for (std::size_t i = 0; i < nFibres; ++i) {
        const auto towerID = in.towers[i];
        const auto fibreID = in.fibres[i];
        const auto& counts = in.counts[i];
        const auto& times = in.times[i];
        Require(counts.size() == times.size(), "mismatched PE and arrival time bins");

        // Expand each time bin into one arrival per detected PE in this fibre.
        Long64_t total = 0, lost = 0;
        std::vector<double> arrivals;
        for (std::size_t j = 0; j < counts.size(); ++j) {
            const double n = counts[j];
            Require(std::isfinite(n) && n >= 0. && std::floor(n) == n &&
                        n <= std::numeric_limits<std::uint32_t>::max(),
                    "invalid integral PE count");
            Require(std::isfinite(times[j]), "nonfinite input arrival time");
            const auto count = static_cast<Long64_t>(n);
            total += count; // Keep all input PEs in nDetectedPE, including out-of-window arrivals.
            Require(total <= std::numeric_limits<std::uint32_t>::max(),
                    "per-fibre PE count exceeds SimSiPM capacity");
            const double shifted = times[j] - start; // Absolute SD ns -> time relative to sensor window.
            // Only arrivals in [start, start + signalLength) reach the simulated sensor.
            if (shifted < 0. || shifted >= settings.signalLength_ns)
                lost += count;
            else
                arrivals.insert(arrivals.end(), static_cast<std::size_t>(count), shifted);
        }
        Require(total > 0, "zero-input SiPM channel would lose processed alignment");
        std::sort(arrivals.begin(), arrivals.end()); // Feed the sensor in chronological order.
        sensor.resetState();                         // Clear cell recovery/history from the preceding fibre.
        // The entry, signal type and channel IDs select a reproducible per-fibre random stream.
        sensor.rng().seed(ChannelSeed(config.sensors.seed, entry, cher, towerID, fibreID));
        // PDE is disabled: upstream processing already converted the signal to detected PE.
        sensor.addPhotons(arrivals);
        sensor.runEvent(); // Simulate avalanches, saturation/recovery and enabled sensor effects.
        const auto signal = sensor.signal(); // Form the pulse-shaped waveform with configured noise.
        // Integrate the full window; ToA/ToT describe the first threshold-crossing pulse.
        const auto f = ExtractFeatures(signal.waveform(), signal.sampling(), area, threshold, start);
        const auto truth = sensor.debug();
        // Preserve PE totals separately from waveform charge, which includes sensor response.
        out.inputPE.push_back(total);
        out.charge.push_back(f.charge_PE);
        out.toa.push_back(f.toa_ns);
        out.tot.push_back(f.tot_ns);
        excluded += lost;
        if (options.debug) { // Copy diagnostics from the same event/signal; standard results are retained.
            out.inWindow.push_back(total - lost);
            out.lost.push_back(lost);
            out.sensorPE.push_back(truth.nPhotoelectrons);
            out.dcr.push_back(truth.nDcr);
            out.xt.push_back(truth.nXt);
            out.dxt.push_back(truth.nDXt);
            out.ap.push_back(truth.nAp);
            out.integral.push_back(f.integral_PE_ns);
            out.peak.push_back(f.peak_PE);
            out.clipped.push_back(f.clipped);
            inputVsCharge.Fill(total, f.charge_PE);
            chargeRatio.Fill(f.charge_PE / total);
            if (out.waveTowers.size() < options.waveforms) {
                out.waveTowers.push_back(towerID);
                out.waveFibres.push_back(fibreID);
                // Offsets mark the boundaries between fibre waveforms in the shared sample array.
                out.samples.insert(out.samples.end(), signal.waveform().begin(), signal.waveform().end());
                out.offsets.push_back(out.samples.size());
            }
        }
        sensor.resetState();
    }
}
void Sensor::Metadata(const std::string& type, TDirectory& parameters) {
    TDirectory::TContext context(&parameters);
    TParameter<double>((type + "SinglePEArea_PE_ns").c_str(), area).Write("", TObject::kOverwrite);
    TParameter<double>((type + "Sampling_ns").c_str(), settings.sampling_ns).Write("", TObject::kOverwrite);
    TParameter<double>((type + "SignalLength_ns").c_str(), settings.signalLength_ns)
        .Write("", TObject::kOverwrite);
    TParameter<Long64_t>((type + "OutOfWindowPE").c_str(), excluded).Write("", TObject::kOverwrite);
}

SiPMSimulation::SiPMSimulation(const Configuration& config)
    : config(config), scin(config.sensors.scintillation, "ScinSiPM", config.sensors.seed),
      cher(config.sensors.cherenkov, "CherSiPM", config.sensors.seed) {}

DigitizedEvent SiPMSimulation::Process(const ProcessedEvent& event, Long64_t entry, const Binning& time) {
    Require(std::isfinite(time.start) && std::isfinite(time.width) && time.width > 0, "invalid time binning");
    DigitizedEvent result;
    result.start = time.start - 0.5 * time.width; // Include underflow bin centre.
    scin.Process(event.scintillation.sipm, result.scin, config, entry, false, result.start);
    cher.Process(event.cherenkov.sipm, result.cher, config, entry, true, result.start);
    // Keep the input PE count and the reconstructed charge separate for calibration.
    result.scinPE = event.scintillation.sipmPE;
    result.cherPE = event.cherenkov.sipmPE;
    result.scinCharge = std::accumulate(result.scin.charge.begin(), result.scin.charge.end(), 0.);
    result.cherCharge = std::accumulate(result.cher.charge.begin(), result.cher.charge.end(), 0.);
    return result;
}

void SiPMSimulation::WriteMetadata(TDirectory& parameters) {
    scin.Metadata("ScinSiPM", parameters);
    cher.Metadata("CherSiPM", parameters);
    if (config.output.debug) {
        scin.inputVsCharge.Write();
        scin.chargeRatio.Write();
        cher.inputVsCharge.Write();
        cher.chargeRatio.Write();
    }
}
} // namespace hidra::digitizer
