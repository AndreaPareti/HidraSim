// Read Geant4 hit bins or saved photoelectrons from ROOT trees.
// Copy the selected simulation branches and write aligned detector data per event.
// Store the geometry and response settings alongside the output trees.

#include <TKey.h>
#include <TClass.h>
#include "RootIO.hh"
#include "PipelineSupport.hh"
#include <iostream>

namespace hidra::digitizer {
using namespace hidra::pipeline;
namespace {
template <class T> void Bind(TTree& tree, const std::string& name, T* address) {
    Require(tree.GetBranch(name.c_str()), "missing branch " + name);
    tree.SetBranchStatus(name.c_str(), true);
    Require(tree.SetBranchAddress(name.c_str(), address) >= 0, "wrong branch type for " + name);
}
} // namespace

template <class T> void Input::BindVector(TTree& tree, const std::string& name, std::vector<T>& values) {
    auto address = std::make_shared<std::vector<T>*>(&values);
    Bind(tree, name, address.get());
    addresses.push_back(address);
}

Input::Input(TFile& file, bool saved) : simulation(file.Get<TTree>("DREMTubesout")) {
    Require(simulation, "missing DREMTubesout tree");
    NormalizeSimulationBranchNames(*simulation);
    Bind(*simulation, "EventID", &eventID);
    Bind(*simulation, "CaloTimeStart", &time.start);
    Bind(*simulation, "CaloTimeBinWidth", &time.width);
    if (saved) {
        bins = file.Get<TTree>("processed");
        Require(bins && bins->GetEntries() == simulation->GetEntries(),
                "missing or misaligned processed tree (use the simulation input or enable output.keep_processed)");
        // Compact files keep channel coordinates and PMT data in the digitized tree.
        channels = &ProcessedChannelTree(file, *bins);
        channels->SetBranchStatus("*", false);
        Bind(*bins, "EventID", &binsID);
        if (channels != bins)
            Bind(*channels, "EventID", &channelsID);
        ConnectSignal(processed.scintillation, "Scin");
        ConnectSignal(processed.cherenkov, "Cher");
        return;
    }
    Bind(*simulation, "CaloTimeNBins", &time.count);
    Bind(*simulation, "CaloDistanceStart", &distance.start);
    Bind(*simulation, "CaloDistanceBinWidth", &distance.width);
    Bind(*simulation, "CaloDistanceNBins", &distance.count);
    auto connect = [&](Cells& cells, const std::string& name) {
        Require(simulation->GetBranch((name + ".nDetectedPE").c_str()) &&
                    !simulation->GetBranch((name + ".energy").c_str()),
                "expected unattenuated " + name + ".nDetectedPE from the thinning simulation");
        BindVector(*simulation, name + ".nDetectedPE", cells.pe);
        BindVector(*simulation, name + ".TowerID", cells.tower);
        BindVector(*simulation, name + ".CellID", cells.fibre);
        BindVector(*simulation, name + ".ArrivalTimeBin", cells.arrival);
        BindVector(*simulation, name + ".DistanceBin", cells.distance);
    };
    connect(scin, "DREMTScin");
    connect(cher, "DREMTCher");
}

Input::~Input() {
    simulation->ResetBranchAddresses();
    if (bins)
        bins->ResetBranchAddresses();
    if (channels && channels != bins)
        channels->ResetBranchAddresses();
}

void Input::ConnectSignal(Signal& signal, const std::string& type) {
    Bind(*bins, "Total" + type, &signal.totalPE);
    Bind(*bins, "PMT" + type, &signal.pmtPE);
    Bind(*bins, "SiPM" + type, &signal.sipmPE);
    BindVector(*bins, type + "SiPM.nDetectedPE", signal.sipm.counts);
    BindVector(*bins, type + "SiPM.ToA", signal.sipm.times);
    BindVector(*channels, type + "SiPM.TowerID", signal.sipm.towers);
    BindVector(*channels, type + "SiPM.FiberID", signal.sipm.fibres);
    BindVector(*channels, type + "SiPM.x", signal.sipm.x);
    BindVector(*channels, type + "SiPM.y", signal.sipm.y);
    BindVector(*channels, type + "PMT.TowerID", signal.pmt.towers);
    BindVector(*channels, type + "PMT.nDetectedPE", signal.pmt.counts);
    BindVector(*channels, type + "PMT.ToA", signal.pmt.times);
}

void Input::Read(Long64_t entry) {
    Require(simulation->GetEntry(entry) > 0, "cannot read simulation event");
    if (!bins)
        return;
    Require(bins->GetEntry(entry) > 0 && binsID == eventID, "processed EventID mismatch");
    if (channels != bins)
        Require(channels->GetEntry(entry) > 0 && channelsID == eventID, "digitized EventID mismatch");
}

RawEvent Input::Hits() const {
    // The same index in each ROOT vector describes one occupied detector bin.
    auto read = [](const Cells& cells) {
        const auto n = cells.pe.size();
        Require(cells.tower.size() == n && cells.fibre.size() == n && cells.arrival.size() == n &&
                    cells.distance.size() == n,
                "inconsistent SD collection sizes");
        std::vector<Cell> result;
        result.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            result.push_back({cells.tower[i], cells.fibre[i], cells.arrival[i], cells.distance[i],
                              cells.pe[i]});
        }
        return result;
    };
    return {time, distance, read(scin), read(cher)};
}

namespace {
// Standalone processed files carry the full readout. In final files, the
// digitized tree owns channel coordinates and PMT data to avoid duplication.
void BookSignal(TTree* bins, TTree* digitized, Signal& signal, const std::string& type) {
    auto& totals = bins ? *bins : *digitized;
    totals.Branch(("Total" + type).c_str(), &signal.totalPE);
    totals.Branch(("PMT" + type).c_str(), &signal.pmtPE);
    totals.Branch(("SiPM" + type).c_str(), &signal.sipmPE);
    if (bins) {
        bins->Branch((type + "SiPM.nDetectedPE").c_str(), &signal.sipm.counts);
        bins->Branch((type + "SiPM.ToA").c_str(), &signal.sipm.times);
    }
    TTree& channels = digitized ? *digitized : *bins;
    channels.Branch((type + "PMT.TowerID").c_str(), &signal.pmt.towers);
    channels.Branch((type + "PMT.nDetectedPE").c_str(), &signal.pmt.counts);
    channels.Branch((type + "PMT.ToA").c_str(), &signal.pmt.times);
    channels.Branch((type + "SiPM.TowerID").c_str(), &signal.sipm.towers);
    channels.Branch((type + "SiPM.FiberID").c_str(), &signal.sipm.fibres);
    channels.Branch((type + "SiPM.x").c_str(), &signal.sipm.x);
    channels.Branch((type + "SiPM.y").c_str(), &signal.sipm.y);
}

void BookWaveforms(TTree& t, const std::string& prefix, OutputChannels& out, const OutputSettings& options) {
    t.Branch((prefix + ".nDetectedPE").c_str(), &out.inputPE);
    t.Branch((prefix + ".charge").c_str(), &out.charge);
    t.Branch((prefix + ".ToA").c_str(), &out.toa);
    t.Branch((prefix + ".ToT").c_str(), &out.tot);
    if (!options.debug)
        return;
    const auto debug = "Debug" + prefix;
    t.Branch((debug + ".inWindowPE").c_str(), &out.inWindow);
    t.Branch((debug + ".outOfWindowPE").c_str(), &out.lost);
    t.Branch((debug + ".sensorPE").c_str(), &out.sensorPE);
    t.Branch((debug + ".darkCounts").c_str(), &out.dcr);
    t.Branch((debug + ".crossTalk").c_str(), &out.xt);
    t.Branch((debug + ".delayedCrossTalk").c_str(), &out.dxt);
    t.Branch((debug + ".afterPulses").c_str(), &out.ap);
    t.Branch((debug + ".integral").c_str(), &out.integral);
    t.Branch((debug + ".peak").c_str(), &out.peak);
    t.Branch((debug + ".ToTClipped").c_str(), &out.clipped);
    if (!options.waveforms)
        return;
    t.Branch((debug + ".waveformTowerID").c_str(), &out.waveTowers);
    t.Branch((debug + ".waveformFiberID").c_str(), &out.waveFibres);
    t.Branch((debug + ".waveformOffsets").c_str(), &out.offsets);
    t.Branch((debug + ".waveformSamples").c_str(), &out.samples);
}
} // namespace

Output::Output(TFile& file, Input& input, const Configuration& config, bool final) : file(file) {
    file.cd();
    // Clone only the selected branch definitions. WriteEvent fills them from the current input entry.
    SelectEventBranches(*input.simulation, config.output.keepSDInfo);
    simulation.reset(input.simulation->CloneTree(0));
    Require(bool(simulation), "cannot copy simulation schema");
    input.simulation->SetBranchStatus("*", true); // SD still needed for processing.
    simulation->SetAutoFlush(100);
    if (!final || config.output.keepProcessed) {
        bins = std::make_unique<TTree>("processed", "Detected photoelectrons before sensor response");
        bins->SetAutoFlush(100);
        bins->Branch("EventID", &input.eventID);
    }
    if (final) {
        channels = std::make_unique<TTree>("digitized", "PMT signals and digitized SiPM fibre signals");
        channels->SetAutoFlush(100);
        channels->Branch("EventID", &input.eventID);
    }
    BookSignal(bins.get(), channels.get(), processed.scintillation, "Scin");
    BookSignal(bins.get(), channels.get(), processed.cherenkov, "Cher");
    if (!channels)
        return;
    BookWaveforms(*channels, "ScinSiPM", digitized.scin, config.output);
    BookWaveforms(*channels, "CherSiPM", digitized.cher, config.output);
    if (config.output.debug) {
        channels->Branch("DebugSignalWindowStart", &digitized.start);
        channels->Branch("DebugTotalScinInputPE", &digitized.scinPE);
        channels->Branch("DebugTotalCherInputPE", &digitized.cherPE);
        channels->Branch("DebugTotalScinCharge", &digitized.scinCharge);
        channels->Branch("DebugTotalCherCharge", &digitized.cherCharge);
    }
}

void Output::WriteEvent() {
    Require(simulation->Fill() >= 0 && (!bins || bins->Fill() >= 0) && (!channels || channels->Fill() >= 0),
            "failed to write event");
}

void Output::Finish(const Configuration& config, const Json& metadata, SiPMSimulation* sensors,
                    TDirectory* inherited) {
    file.cd();
    WriteTree(*simulation);
    if (bins)
        WriteTree(*bins);
    if (channels)
        WriteTree(*channels);
    auto* parameters = file.mkdir("parameters");
    Require(parameters, "cannot create parameters directory");
    if (sensors)
        sensors->WriteMetadata(*parameters);
    parameters->cd();
    // Keep the generation yields and the requested response separately for reproducibility.
    TNamed("SimulationMetadata", metadata.dump().c_str()).Write();
    TNamed("PipelineConfiguration", config.effective.dump().c_str()).Write();
    TNamed("PostProcessConfiguration", config.effective.at("postprocess").dump().c_str()).Write();
    TParameter<int>("PipelineSchemaVersion", bins ? kPipelineSchemaVersion : kDigitizedOnlyVersion).Write();
    TNamed("ProcessedTreeLayout", !bins ? "none" : channels ? "compact" : "full").Write();
    TParameter<int>("KeepSDInfo", config.output.keepSDInfo).Write();
    const auto& post = config.effective.at("postprocess");
    if (post.contains("pmt") && post.contains("sipm")) {
        // A shared scalar is meaningful only when both readouts agree.
        TParameter<double>("ProcessRandomSeed", post.at("seed").get<double>()).Write();
        TParameter<int>("PMTTimeThresholdPE", post.at("pmt_threshold_pe").get<int>()).Write();
        for (const std::string type : {"scintillation", "cherenkov"}) {
            const bool scin = type == "scintillation";
            const std::string prefix = scin ? "Scin" : "Cher";
            const auto& pmt = post.at("pmt").at(type);
            const auto& sipm = post.at("sipm").at(type);
            const char* yield = scin ? "pe_per_MeV" : "pe_per_photon";
            if (pmt.at(yield) == sipm.at(yield))
                TParameter<double>(scin ? "ScinPEPerMeV" : "CherPEPerPhoton", pmt.at(yield).get<double>())
                    .Write();
            if (pmt.at("attenuation_enabled") == sipm.at("attenuation_enabled"))
                TParameter<int>((prefix + "AttenuationEnabled").c_str(),
                                pmt.at("attenuation_enabled").get<bool>())
                    .Write();
            if (pmt.at("attenuation_length_mm") == sipm.at("attenuation_length_mm"))
                TParameter<double>((prefix + "AttenuationLength_mm").c_str(),
                                   pmt.at("attenuation_length_mm").get<double>())
                    .Write();
        }
    }
    if (sensors) {
        TNamed("DigitizerConfiguration", config.effective.at("sipm_simulation").dump().c_str()).Write();
        TNamed("SimSiPMGitRevision", SIMSIPM_REVISION).Write();
        TNamed("DigitizerRandomSeed", std::to_string(config.sensors.seed).c_str()).Write();
        TNamed("DigitizerTimeConvention",
               "Absolute simulation ns; window starts at CaloTimeStart - CaloTimeBinWidth/2")
            .Write();
        TNamed("DigitizerToTDefinition",
               "First contiguous interval above threshold; interpolated crossings; NaN if clipped")
            .Write();
        TParameter<int>("DigitizerSchemaVersion", 3).Write();
        TParameter<int>("DigitizerDebug", config.output.debug).Write();
        TParameter<int>("DigitizerWaveformsPerType", config.output.waveforms).Write();
        TParameter<double>("DigitizerThreshold_PE", config.sensors.waveformThreshold_PE).Write();
    }
    if (inherited) {
        // Preserve the newest cycle of any additional scalar provenance.
        for (auto* object : *inherited->GetListOfKeys()) {
            auto* key = static_cast<TKey*>(object);
            if (parameters->GetKey(key->GetName()) || inherited->GetKey(key->GetName()) != key)
                continue;
            auto* type = TClass::GetClass(key->GetClassName());
            if (!type || type->InheritsFrom(TDirectory::Class()) || type->InheritsFrom(TTree::Class()))
                continue;
            std::unique_ptr<TObject> value(key->ReadObj());
            Require(value && value->Write(key->GetName()) > 0, "cannot preserve input metadata");
        }
    }
    Require(!file.TestBit(TFile::kWriteError), "ROOT output write error");
}
} // namespace hidra::digitizer
