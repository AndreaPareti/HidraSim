// Define the two sensor models and the per-channel results of digitization.
// Each model takes time-binned PE from its fibres and returns pulse measurements.

#pragma once
#include "Configuration.hh"
#include "Event.hh"
#include "SiPMSensor.h"
#include <TH1D.h>
#include <TH2D.h>

namespace hidra::digitizer {
struct OutputChannels {
    std::vector<double> charge, toa, tot;
    std::vector<Long64_t> inputPE, inWindow, lost;
    std::vector<unsigned> sensorPE, dcr, xt, dxt, ap;
    std::vector<double> integral, peak;
    std::vector<unsigned char> clipped;
    std::vector<int> waveTowers, waveFibres;
    std::vector<ULong64_t> offsets{0};
    std::vector<float> samples;
};

struct DigitizedEvent {
    OutputChannels scin, cher;
    double start{}, scinCharge{}, cherCharge{};
    Long64_t scinPE{}, cherPE{};
};

struct Sensor {
    sipm::SiPMSensor sensor;
    SensorSettings settings;
    double area;
    Long64_t excluded{0};
    TH2D inputVsCharge;
    TH1D chargeRatio;
    Sensor(const SensorSettings& settings, const std::string& type, std::uint64_t seed);
    void Process(const FibreData& in, OutputChannels& out, const Configuration& config, Long64_t entry,
                 bool cher, double start);
    void Metadata(const std::string& type, TDirectory& parameters);
};

class SiPMSimulation {
  public:
    explicit SiPMSimulation(const Configuration& config);
    DigitizedEvent Process(const ProcessedEvent& event, Long64_t entry, const Binning& time);
    void WriteMetadata(TDirectory& parameters);

  private:
    const Configuration& config;
    Sensor scin, cher;
};
} // namespace hidra::digitizer
