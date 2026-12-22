// Read the JSON sections used by the requested stage and check their values.
// Build the response settings and SimSiPM properties, including the isolated
// single-photoelectron reference used to calibrate charge.

#include "Configuration.hh"
#include <cmath>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <set>

namespace hidra::digitizer {
namespace {
// Read each object once. Removing consumed keys makes misspellings visible.
struct Section {
    Json data;
    std::string path;

    Json Take(const std::string& key) {
        if (!data.is_object() || !data.contains(key))
            throw std::runtime_error("missing setting " + path + "." + key);
        auto value = data.at(key);
        data.erase(key);
        return value;
    }
    Section Group(const std::string& key) {
        auto value = Take(key);
        if (!value.is_object())
            throw std::runtime_error(path + "." + key + " must be an object");
        return {value, path + "." + key};
    }
    double Number(const std::string& key) {
        auto value = Take(key);
        if (!value.is_number() || !std::isfinite(value.get<double>()))
            throw std::runtime_error(path + "." + key + " must be a finite number");
        return value.get<double>();
    }
    bool Flag(const std::string& key) {
        auto value = Take(key);
        if (!value.is_boolean())
            throw std::runtime_error(path + "." + key + " must be true or false");
        return value.get<bool>();
    }
    template <typename T> T Integer(const std::string& key, bool allowZero = false) {
        auto value = Take(key);
        if (!value.is_number_unsigned() || (!allowZero && value == 0) ||
            value > std::numeric_limits<T>::max())
            throw std::runtime_error(path + "." + key + " must be an integer in range " +
                                     (allowZero ? "0.." : "1..") +
                                     std::to_string(std::numeric_limits<T>::max()));
        return value.get<T>();
    }
    void Done() const {
        if (!data.empty())
            throw std::runtime_error("unknown setting " + path + "." + data.begin().key());
    }
};

void ValidateProbability(double value, const std::string& name) {
    if (value < 0.0 || value > 1.0)
        throw std::runtime_error("'" + name + "' must be in [0,1]");
}

void ValidateSensor(const hidra::digitizer::SensorSettings& settings, const std::string& prefix) {
    if (!(settings.size_mm > 0.0) || !(settings.pitch_um > 0.0) || !(settings.sampling_ns > 0.0) ||
        !(settings.signalLength_ns > 0.0) || !(settings.riseTime_ns > 0.0) ||
        !(settings.fallTimeFast_ns > 0.0) || !(settings.recoveryTime_ns > 0.0))
        throw std::runtime_error("sensor dimensions and time constants for '" + prefix +
                                 "' must be positive");
    if (settings.size_mm * 1000. / settings.pitch_um < 1.)
        throw std::runtime_error("sensor must contain at least one cell");
    const double cellsPerSide = settings.size_mm * 1000. / settings.pitch_um;
    if (cellsPerSide >= 65536 ||
        settings.signalLength_ns / settings.sampling_ns > std::numeric_limits<unsigned>::max())
        throw std::runtime_error(prefix + " exceeds SimSiPM capacity");
    if (settings.crossTalkEnabled && cellsPerSide < 2)
        throw std::runtime_error(prefix + " cross-talk needs neighbouring cells");
    // SimSiPM recursively generates new avalanches from each correlated hit.
    if ((settings.crossTalkEnabled ? settings.crossTalkProbability : 0.) +
            (settings.afterPulsingEnabled ? settings.afterPulseProbability : 0.) >=
        1.)
        throw std::runtime_error(prefix + " combined mean of secondary avalanches must be below one");
    if (settings.signalLength_ns < 2. * settings.sampling_ns)
        throw std::runtime_error("'" + prefix + ".signal_length_ns' must contain at least two samples");
    if (!(settings.fallTimeSlow_ns > 0.0))
        throw std::runtime_error("slow falling time must be positive");
    if (!(settings.delayedCrossTalkTau_ns > 0.0))
        throw std::runtime_error("delayed cross-talk time must be positive");
    if (!(settings.afterPulseTauFast_ns > 0.0) || !(settings.afterPulseTauSlow_ns > 0.0))
        throw std::runtime_error("afterpulse time constants must be positive");
    if (!(settings.fallTimeFast_ns > settings.riseTime_ns))
        throw std::runtime_error("fast fall time must exceed rise time");
    if (settings.slowComponentEnabled && !(settings.fallTimeSlow_ns > settings.riseTime_ns))
        throw std::runtime_error("slow fall time must exceed rise time");
    if (settings.darkCountRate_Hz < 0 || (settings.darkCountsEnabled && settings.darkCountRate_Hz == 0))
        throw std::runtime_error("'" + prefix + ".dark_count_rate_hz' must be positive");
    if (settings.delayedCrossTalkEnabled && !settings.crossTalkEnabled)
        throw std::runtime_error("delayed cross-talk requires cross-talk for '" + prefix + "'");

    ValidateProbability(settings.cellToCellGainVariation, prefix + ".cell_to_cell_gain_variation");
    ValidateProbability(settings.slowComponentFraction, prefix + ".slow_component_fraction");
    ValidateProbability(settings.crossTalkProbability, prefix + ".cross_talk_probability");
    ValidateProbability(settings.delayedCrossTalkFraction, prefix + ".delayed_cross_talk_fraction");
    ValidateProbability(settings.afterPulseProbability, prefix + ".after_pulse_probability");
    ValidateProbability(settings.afterPulseSlowFraction, prefix + ".after_pulse_slow_fraction");
    if (settings.hitDistribution != "uniform" && settings.hitDistribution != "circle" &&
        settings.hitDistribution != "gaussian")
        throw std::runtime_error("'" + prefix + ".hit_distribution' must be uniform, circle, or gaussian");
}
SensorSettings ReadSensor(Section sensor) {
    SensorSettings s;
    s.size_mm = sensor.Number("size_mm");
    s.pitch_um = sensor.Number("pitch_um");
    s.sampling_ns = sensor.Number("sampling_ns");
    s.signalLength_ns = sensor.Number("signal_length_ns");
    s.riseTime_ns = sensor.Number("rise_time_ns");
    s.fallTimeFast_ns = sensor.Number("fall_time_fast_ns");
    s.recoveryTime_ns = sensor.Number("recovery_time_ns");
    s.snr_dB = sensor.Number("snr_db");
    s.cellToCellGainVariation = sensor.Number("cell_to_cell_gain_variation");
    auto distribution = sensor.Take("hit_distribution");
    if (!distribution.is_string())
        throw std::runtime_error(sensor.path + ".hit_distribution must be a string");
    s.hitDistribution = distribution.get<std::string>();

    auto slow = sensor.Group("slow_component");
    s.slowComponentEnabled = slow.Flag("enabled");
    s.fallTimeSlow_ns = slow.Number("fall_time_ns");
    s.slowComponentFraction = slow.Number("fraction");
    slow.Done();

    auto dark = sensor.Group("dark_counts");
    s.darkCountsEnabled = dark.Flag("enabled");
    s.darkCountRate_Hz = dark.Number("rate_hz");
    dark.Done();

    auto cross = sensor.Group("cross_talk");
    s.crossTalkEnabled = cross.Flag("enabled");
    s.crossTalkProbability = cross.Number("probability");
    cross.Done();

    auto delayed = sensor.Group("delayed_cross_talk");
    s.delayedCrossTalkEnabled = delayed.Flag("enabled");
    s.delayedCrossTalkFraction = delayed.Number("fraction");
    s.delayedCrossTalkTau_ns = delayed.Number("time_constant_ns");
    delayed.Done();

    auto pulse = sensor.Group("after_pulsing");
    s.afterPulsingEnabled = pulse.Flag("enabled");
    s.afterPulseProbability = pulse.Number("probability");
    s.afterPulseTauFast_ns = pulse.Number("fast_time_constant_ns");
    s.afterPulseTauSlow_ns = pulse.Number("slow_time_constant_ns");
    s.afterPulseSlowFraction = pulse.Number("slow_fraction");
    pulse.Done();
    sensor.Done();
    ValidateSensor(s, sensor.path);
    return s;
}

Response ReadResponse(Section signal, const std::string& unit) {
    Response response{signal.Number(unit), signal.Flag("attenuation_enabled"),
                      signal.Number("attenuation_length_mm")};
    signal.Done();
    if (response.yield < 0 || response.length_mm <= 0)
        throw std::runtime_error(signal.path + " requires nonnegative yield and positive attenuation length");
    return response;
}
} // namespace

Configuration ReadConfiguration(const std::string& path, const std::string& mode) {
    std::ifstream input(path);
    if (!input)
        throw std::runtime_error("cannot open configuration " + path);
    Configuration config;
    // Track keys per JSON object so PMTs and SiPMs can use the same setting names.
    std::vector<std::set<std::string>> keys;
    config.effective = Json::parse(input, [&](int, Json::parse_event_t event, Json& value) {
        if (event == Json::parse_event_t::object_start)
            keys.emplace_back();
        if (event == Json::parse_event_t::key && !keys.back().insert(value.get<std::string>()).second)
            throw std::runtime_error("duplicate configuration key " + value.dump());
        if (event == Json::parse_event_t::object_end)
            keys.pop_back();
        return true;
    });
    Section root{config.effective, "config"};
    // Read only the stages requested. Replay inherits the original PE settings from ROOT.
    if (mode != "digitize") {
        auto post = root.Group("postprocess");
        config.post.seed = post.Integer<unsigned>("seed");
        config.post.threshold = post.Integer<int>("pmt_threshold_pe");
        auto pmt = post.Group("pmt");
        auto sipm = post.Group("sipm");
        config.post.pmtScin = ReadResponse(pmt.Group("scintillation"), "pe_per_MeV");
        config.post.pmtCher = ReadResponse(pmt.Group("cherenkov"), "pe_per_photon");
        config.post.sipmScin = ReadResponse(sipm.Group("scintillation"), "pe_per_MeV");
        config.post.sipmCher = ReadResponse(sipm.Group("cherenkov"), "pe_per_photon");
        pmt.Done();
        sipm.Done();
        post.Done();
    } else {
        root.data.erase("postprocess");
        config.effective.erase("postprocess");
    }
    if (mode != "postprocess") {
        auto sensors = root.Group("sipm_simulation");
        config.sensors.seed = sensors.Integer<std::uint64_t>("seed");
        config.sensors.waveformThreshold_PE = sensors.Number("waveform_threshold_pe");
        if (config.sensors.waveformThreshold_PE <= 0)
            throw std::runtime_error("waveform_threshold_pe must be positive");
        config.sensors.scintillation = ReadSensor(sensors.Group("scintillation"));
        config.sensors.cherenkov = ReadSensor(sensors.Group("cherenkov"));
        sensors.Done();
    } else {
        root.data.erase("sipm_simulation");
        config.effective.erase("sipm_simulation");
    }
    auto output = root.Group("output");
    config.output.keepSDInfo = output.Flag("keep_sd_info");
    if (output.data.contains("keep_processed"))
        config.output.keepProcessed = output.Flag("keep_processed");
    config.output.debug = output.Flag("debug");
    config.output.waveforms = output.Integer<unsigned>("waveforms_per_type", true);
    if (config.output.waveforms && !config.output.debug)
        throw std::runtime_error("waveforms_per_type requires debug mode");
    output.Done();
    root.Done();
    return config;
}

sipm::SiPMProperties MakeProperties(const SensorSettings& settings) {
    sipm::SiPMProperties result;
    // The input already counts detected PE. Applying detection efficiency again would lose light.
    result.setPdeType(sipm::SiPMProperties::PdeType::kNoPde);
    result.setDcrOff();
    result.setXtOff();
    result.setDXtOff();
    result.setApOff();
    result.setSlowComponentOff();

    result.setSize(settings.size_mm);
    result.setPitch(settings.pitch_um);
    result.setSignalLength(settings.signalLength_ns);
    result.setSampling(settings.sampling_ns);
    result.setRiseTime(settings.riseTime_ns);
    result.setFallTimeFast(settings.fallTimeFast_ns);
    result.setRecoveryTime(settings.recoveryTime_ns);
    result.setSnr(settings.snr_dB);
    result.setCcgv(settings.cellToCellGainVariation);

    if (settings.slowComponentEnabled) {
        result.setFallTimeSlow(settings.fallTimeSlow_ns);
        result.setSlowComponentFraction(settings.slowComponentFraction);
    }
    if (settings.darkCountsEnabled)
        result.setDcr(settings.darkCountRate_Hz);
    if (settings.crossTalkEnabled)
        result.setXt(settings.crossTalkProbability);
    if (settings.delayedCrossTalkEnabled) {
        result.setDXt(settings.delayedCrossTalkFraction);
        result.setDXtTau(settings.delayedCrossTalkTau_ns);
    }
    if (settings.afterPulsingEnabled) {
        result.setAp(settings.afterPulseProbability);
        result.setTauApFastComponent(settings.afterPulseTauFast_ns);
        result.setTauApSlowComponent(settings.afterPulseTauSlow_ns);
        result.setApSlowFraction(settings.afterPulseSlowFraction);
    }

    if (settings.hitDistribution == "circle")
        result.setHitDistribution(sipm::SiPMProperties::HitDistribution::kCircle);
    else if (settings.hitDistribution == "gaussian")
        result.setHitDistribution(sipm::SiPMProperties::HitDistribution::kGaussian);
    else
        result.setHitDistribution(sipm::SiPMProperties::HitDistribution::kUniform);
    return result;
}

sipm::SiPMProperties MakeSinglePEReferenceProperties(const SensorSettings& settings) {
    SensorSettings reference = settings;
    reference.snr_dB = 300.0;
    reference.cellToCellGainVariation = 0.0;
    reference.darkCountsEnabled = false;
    reference.crossTalkEnabled = false;
    reference.delayedCrossTalkEnabled = false;
    reference.afterPulsingEnabled = false;
    return MakeProperties(reference);
}

} // namespace hidra::digitizer
