// Connect ROOT branches to the event data used by the pipeline.
// Input reads one entry at a time. Output writes the selected trees and metadata.

#pragma once
#include "Configuration.hh"
#include "Event.hh"
#include "SiPMSimulation.hh"
#include <TFile.h>
#include <TTree.h>
#include <memory>

namespace hidra::digitizer {
struct Input {
    Input(TFile& file, bool saved);
    ~Input();
    void Read(Long64_t entry);
    RawEvent Hits() const;

    TTree* simulation;
    int eventID{};
    Binning time, distance;
    ProcessedEvent processed;

  private:
    // ROOT requires a stable pointer-to-pointer for vector branches.
    template <class T> void BindVector(TTree& tree, const std::string& name, std::vector<T>& values);
    void ConnectSignal(Signal& signal, const std::string& type);
    std::vector<std::shared_ptr<void>> addresses;
    TTree *bins{}, *channels{};
    int binsID{}, channelsID{};
    struct Cells {
        std::vector<int> tower, fibre, arrival, distance, pe;
    };
    Cells scin, cher;
};

struct Output {
    Output(TFile& file, Input& input, const Configuration& config, bool final);
    void WriteEvent();
    void Finish(const Configuration& config, const Json& metadata, SiPMSimulation* sensors,
                TDirectory* inherited);

    ProcessedEvent processed;
    DigitizedEvent digitized;

  private:
    TFile& file;
    std::unique_ptr<TTree> simulation, bins, channels;
};
} // namespace hidra::digitizer

void ValidatePipeline(const char* filename, const char* stage, Long64_t expected, bool keepSD,
                      const char* reference, bool preservePE);
