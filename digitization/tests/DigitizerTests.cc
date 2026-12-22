// Exercise thinning, waveform measurements and replay with controlled inputs.
// Read back the generated ROOT files and check signal values and error handling.

#include "PostProcess.hh"
#include "Pipeline.hh"
#include "Configuration.hh"
#include "Waveform.hh"
#include "SiPMSensor.h"
#include "PipelineSupport.hh"
#include <TClass.h>
#include <TFile.h>
#include <TH1.h>
#include <TKey.h>
#include <TLeaf.h>
#include <TMemFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TTree.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <regex>
#include <stdexcept>
#include <string>
#include <vector>

using namespace hidra::digitizer;
namespace {
void Check(bool ok, const std::string& what) {
    if (!ok)
        throw std::runtime_error(what);
}
void Near(double a, double b, double tolerance = 1.e-9) {
    Check(std::abs(a - b) <= tolerance, "numeric comparison");
}
void Run(const Arguments& options) {
    std::filesystem::remove(options.output); // Test-owned output in the build tree
    Process(options);
}
void Reject(const Arguments& options, const std::string& message) {
    try {
        Run(options);
    } catch (const std::exception& e) {
        Check(std::string(e.what()).find(message) != std::string::npos,
              std::string("wrong error: ") + e.what());
        return;
    }
    throw std::runtime_error("expected failure: " + message);
}
void Fixture(const std::string& path, const std::string& failure = "") {
    TFile file(path.c_str(), "RECREATE");
    int id = 1, processedID = 1;
    double start = 0., width = .1, value = 17.25;
    float small = 1.25;
    bool flag = true;
    std::vector<double> legacy{1., 2.};
    TTree scalar("DREMTubesout", "fixture");
    scalar.Branch("ExtraScalar", &small);
    scalar.Branch("Value", &value);
    scalar.Branch("EventID", &id);
    scalar.Branch("CaloTimeStart", &start);
    scalar.Branch("CaloTimeBinWidth", &width);
    scalar.Branch("Flag", &flag);
    scalar.Branch("LegacyVector", &legacy);
    TTree input("processed", "fixture");
    input.Branch("EventID", &processedID);
    Long64_t sipmTotal = 9, pmtTotal = 42, total = 51;
    for (const auto* type : {"Scin", "Cher"}) {
        input.Branch((std::string("SiPM") + type).c_str(), &sipmTotal);
        input.Branch((std::string("PMT") + type).c_str(), &pmtTotal);
        input.Branch((std::string("Total") + type).c_str(), &total);
    }
    std::vector<int> towers{3, 3}, fibres{7, 8};
    std::vector<double> x{12., 13.}, y{-2., -3.};
    // Deliberately unsorted arrival times; one fibre is entirely out of window.
    std::vector<std::vector<double>> counts{{2., 3.}, {4.}};
    std::vector<std::vector<double>> times{{15., 5.}, {700.}};
    std::vector<int> pmtIDs{1, 9};
    std::vector<Long64_t> pmtCounts{42, 0};
    std::vector<double> pmtTimes{27.5, std::numeric_limits<double>::quiet_NaN()};
    for (const auto& type : {"Scin", "Cher"}) {
        const std::string p = std::string(type) + "SiPM.";
        input.Branch((p + "TowerID").c_str(), &towers);
        input.Branch((p + "FiberID").c_str(), &fibres);
        input.Branch((p + "x").c_str(), &x);
        input.Branch((p + "y").c_str(), &y);
        if (failure != "missing")
            input.Branch((p + "nDetectedPE").c_str(), &counts);
        input.Branch((p + "ToA").c_str(), &times);
        const auto pmt = std::string(type) + "PMT.";
        input.Branch((pmt + "TowerID").c_str(), &pmtIDs);
        input.Branch((pmt + "nDetectedPE").c_str(), &pmtCounts);
        input.Branch((pmt + "ToA").c_str(), &pmtTimes);
    }
    if (failure == "fractional")
        counts[0][0] = 1.5;
    if (failure == "negative")
        counts[0][0] = -1.;
    if (failure == "nonfinite")
        times[0][0] = std::numeric_limits<double>::quiet_NaN();
    if (failure == "mismatch")
        times[0].pop_back();
    if (failure == "duplicate")
        fibres[1] = 7;
    if (failure == "zero")
        counts[0] = {0., 0.};
    if (failure == "event")
        processedID = 10;
    scalar.Fill();
    input.Fill();
    id = processedID = 2;
    value = -7.;
    small = 3.5;
    flag = false;
    towers.clear();
    fibres.clear();
    x.clear();
    y.clear();
    counts.clear();
    times.clear();
    sipmTotal = pmtTotal = total = 0;
    pmtCounts = {0, 0};
    pmtTimes.assign(2, std::numeric_limits<double>::quiet_NaN());
    scalar.Fill();
    if (failure != "entries")
        input.Fill();
    if (failure != "metadata") {
        auto* parameters = file.mkdir("parameters");
        parameters->cd();
    }
    TParameter<int>("ScinAttenuationEnabled", 0).Write();
    TParameter<int>("PipelineSchemaVersion", failure == "version" ? 99 : 4).Write();
    TParameter<double>("ScinAttenuationLength_mm", 1.).Write();
    TNamed("FixtureProvenance", "old cycle").Write();
    TParameter<int>("ScinAttenuationEnabled", 1).Write();
    TParameter<double>("ScinAttenuationLength_mm", 6500.).Write();
    TNamed("FixtureProvenance", "latest").Write();
    file.cd();
    scalar.Write();
    input.Write();
}
void InspectLayout(TFile& file, bool debug) {
    std::set<std::string> names;
    for (auto* object : *file.GetListOfKeys()) {
        auto* key = static_cast<TKey*>(object);
        Check(names.insert(key->GetName()).second, "single cycle per top-level object");
        auto* type = TClass::GetClass(key->GetClassName());
        Check(type && (type->InheritsFrom(TTree::Class()) || type->InheritsFrom(TDirectory::Class()) ||
                       (debug && type->InheritsFrom(TH1::Class()))),
              "top-level trees, parameters directory, and debug histograms only");
    }
    Check(names.size() == (debug ? 8u : 4u), "top-level object count");
    auto* parameters = file.GetDirectory("parameters");
    Check(parameters, "parameters directory");
    names.clear();
    for (auto* key : *parameters->GetListOfKeys())
        Check(names.insert(key->GetName()).second, "single cycle per parameter");
    Check(parameters->Get<TParameter<int>>("PipelineSchemaVersion")->GetVal() == 5,
          "pipeline layout version");
    Check(std::string(parameters->Get<TNamed>("ProcessedTreeLayout")->GetTitle()) == "compact",
          "compact layout declared");
    Check(parameters->Get<TParameter<int>>("DigitizerSchemaVersion")->GetVal() == 3,
          "digitized branch version");
    Check(parameters->Get<TParameter<int>>("ScinAttenuationEnabled")->GetVal() == 1,
          "latest attenuation provenance");
    Near(parameters->Get<TParameter<double>>("ScinAttenuationLength_mm")->GetVal(), 6500.);
    Check(std::string(parameters->Get<TNamed>("FixtureProvenance")->GetTitle()) == "latest",
          "latest named provenance");
    Check(parameters->Get<TNamed>("SimSiPMGitRevision"), "dependency provenance");
}
void TreeCyclesTest() {
    TMemFile file("cycles.root", "RECREATE");
    TTree tree("processed", "autosave regression");
    int event = 0;
    tree.Branch("EventID", &event);
    tree.SetAutoSave(1); // Save a header for every event without a large fixture.
    for (event = 0; event < 4; ++event)
        Check(tree.Fill() >= 0, "autosave fill");
    Check(file.GetKey("processed")->GetCycle() > 1, "repeated autosaves exercised");
    auto* parameters = file.mkdir("parameters");
    parameters->cd(); // Finalization must use the tree's directory.
    hidra::pipeline::WriteTree(tree);
    hidra::pipeline::WriteTree(tree); // Repeated finalization must also leave one key.
    int cycles = 0;
    for (auto* key : *file.GetListOfKeys())
        if (std::string(key->GetName()) == "processed")
            ++cycles;
    Check(cycles == 1 && !parameters->GetKey("processed"), "one tree at file top level");
    std::unique_ptr<TTree> stored(static_cast<TTree*>(file.GetKey("processed")->ReadObj()));
    Check(stored && stored->GetEntries() == 4, "latest complete tree stored");
    stored->GetEntry(3);
    Near(stored->GetLeaf("EventID")->GetValue(), 3.);
    stored->SetDirectory(nullptr);
    tree.SetDirectory(nullptr);
}
std::vector<std::vector<double>> Inspect(const std::string& path, bool debug, int entries = 2) {
    TFile file(path.c_str(), "READ");
    InspectLayout(file, debug);
    auto* scalar = file.Get<TTree>("DREMTubesout");
    auto* data = file.Get<TTree>("digitized");
    Check(scalar && data && scalar->GetEntries() == entries && data->GetEntries() == entries,
          "aligned tree counts");
    auto* processed = file.Get<TTree>("processed");
    Check(processed && processed->GetEntries() == entries && scalar->GetBranch("LegacyVector"),
          "three trees and original vectors retained");
    Check(&hidra::pipeline::ProcessedChannelTree(file, *processed) == data, "exact compact branch schema");
    const std::regex unitSuffix("_(mm_per_ns|PE_ns|ns|mm|PE)$");
    for (auto* tree : {scalar, processed, data})
        for (auto* branch : *tree->GetListOfBranches())
            Check(!std::regex_search(std::string(branch->GetName()), unitSuffix),
                  "unit suffix in output branch name");
    Check(std::string(scalar->GetLeaf("ExtraScalar")->GetTypeName()) == "Float_t", "scalar type preserved");
    scalar->GetEntry(0);
    Near(scalar->GetLeaf("Value")->GetValue(), 17.25);
    Near(scalar->GetLeaf("ExtraScalar")->GetValue(), 1.25);
    Check(bool(data->GetBranch("DebugScinSiPM.inWindowPE")) == debug, "debug branches conditional");
    std::vector<Long64_t>* pe = nullptr;
    std::vector<Long64_t>* lost = nullptr;
    std::vector<unsigned>* sensorPE = nullptr;
    std::vector<double>* charge = nullptr;
    std::vector<double>* toa = nullptr;
    std::vector<double>* tot = nullptr;
    std::vector<int>* fibre = nullptr;
    std::vector<Long64_t>* pmt = nullptr;
    std::vector<double>* pmtTime = nullptr;
    data->SetBranchAddress("ScinSiPM.nDetectedPE", &pe);
    data->SetBranchAddress("ScinSiPM.charge", &charge);
    data->SetBranchAddress("ScinSiPM.ToA", &toa);
    data->SetBranchAddress("ScinSiPM.ToT", &tot);
    data->SetBranchAddress("ScinSiPM.FiberID", &fibre);
    data->SetBranchAddress("ScinPMT.nDetectedPE", &pmt);
    data->SetBranchAddress("ScinPMT.ToA", &pmtTime);
    if (debug) {
        data->SetBranchAddress("DebugScinSiPM.outOfWindowPE", &lost);
        data->SetBranchAddress("DebugScinSiPM.sensorPE", &sensorPE);
    }
    data->GetEntry(0);
    Check(*pe == std::vector<Long64_t>({5, 4}) && *fibre == std::vector<int>({7, 8}),
          "attenuated input totals and channel identity");
    Check(*pmt == std::vector<Long64_t>({42, 0}) && pmtTime->at(0) == 27.5 && std::isnan(pmtTime->at(1)),
          "PMT arrays unchanged");
    Check(std::isfinite(charge->at(0)) && charge->at(0) > 0. && std::isfinite(toa->at(0)) && tot->at(0) > 0.,
          "valid active fibre");
    Check(std::isnan(toa->at(1)) && tot->at(1) == 0.,
          "entirely out-of-window fibre retained without threshold crossing");
    if (debug)
        Check(*lost == std::vector<Long64_t>({0, 4}) && *sensorPE == std::vector<unsigned>({5, 0}),
              "no second PDE or conversion");
    if (debug) {
        std::vector<ULong64_t>* offsets = nullptr;
        std::vector<float>* samples = nullptr;
        std::vector<int>* waveFibres = nullptr;
        data->SetBranchAddress("DebugScinSiPM.waveformOffsets", &offsets);
        data->SetBranchAddress("DebugScinSiPM.waveformSamples", &samples);
        data->SetBranchAddress("DebugScinSiPM.waveformFiberID", &waveFibres);
        data->GetEntry(0);
        Check(offsets->size() == 2 && offsets->front() == 0 && offsets->back() == samples->size(),
              "valid flattened waveform offsets");
        Check(samples->size() == 5000 && *waveFibres == std::vector<int>({7}),
              "bounded waveform export and channel identity");
        data->ResetBranchAddress(data->GetBranch("DebugScinSiPM.waveformOffsets"));
        data->ResetBranchAddress(data->GetBranch("DebugScinSiPM.waveformSamples"));
        data->ResetBranchAddress(data->GetBranch("DebugScinSiPM.waveformFiberID"));
        delete offsets;
        delete samples;
        delete waveFibres;
    }
    std::vector<std::vector<double>> saved{*charge, *toa, *tot};
    if (entries == 2) {
        data->GetEntry(1);
        Check(pe->empty() && charge->empty(), "empty event resets channels");
        scalar->GetEntry(1);
        Near(scalar->GetLeaf("Value")->GetValue(), -7.);
    }
    data->ResetBranchAddresses();
    delete pe;
    delete lost;
    delete sensorPE;
    delete charge;
    delete toa;
    delete tot;
    delete fibre;
    delete pmt;
    delete pmtTime;
    return saved;
}
void PostProcessTest() {
    auto settings = ReadConfiguration(DIGITIZER_DEFAULT_CONFIG, "run").post;
    hidra::pipeline::Geometry geometry;
    geometry.active = 2;
    geometry.columns = geometry.rows = 2;
    geometry.nx = 2;
    geometry.ny = 1;
    geometry.moduleColumn = {0, 1};
    geometry.moduleRow = {0, 0};
    geometry.sipm = {0};
    geometry.radius = 1;
    geometry.packing = 1.733;
    RawEvent event;
    event.time = {0, 0.1, 1000};
    event.distance = {0, 10, 250};
    event.scintillation = {{0, 0, 0, 0, 10000}, {1, 0, 1001, 251, 10000}};
    event.cherenkov = event.scintillation;
    settings.pmtScin = {10, true, 2500};
    settings.sipmScin = {0, false, 3670};
    settings.sipmCher = {0.5, true, 3809};
    settings.pmtCher = {0, false, 3809};
    PostProcessor processor(settings, geometry, 20., 0.5);
    const auto pe = processor.Process(event);
    Check(pe.scintillation.sipm.counts.empty() && pe.cherenkov.pmtPE == 0,
          "independent PMT and SiPM zero yields");
    Near(pe.scintillation.pmtPE, 5000 * std::exp(-1.), 200);
    Near(pe.cherenkov.sipmPE, 10000);
    Near(pe.scintillation.pmt.times.at(0), 100.05);
    Near(pe.cherenkov.sipm.times.at(0).at(0), -0.05);

    // Two distances contribute to the same arrival time in one SiPM fibre.
    event.cherenkov.push_back({0, 0, 0, 251, 10000});
    const auto merged = processor.Process(event);
    Near(merged.cherenkov.sipmPE, 10000 * (1. + std::exp(-2500. / 3809.)), 400);
    Check(merged.cherenkov.sipm.counts.at(0).size() == 1, "arrival bins were not merged");

    // A fixed input has binomial fluctuations with mean Np and variance Np(1-p).
    event.cherenkov.clear();
    event.scintillation = {{1, 0, 1, 251, 100}};
    double sum = 0., squares = 0.;
    constexpr int trials = 10000;
    for (int i = 0; i < trials; ++i) {
        const double count = processor.Process(event).scintillation.pmtPE;
        sum += count;
        squares += count * count;
    }
    const double p = 0.5 * std::exp(-1.);
    const double mean = sum / trials;
    Near(mean, 100 * p, .25);
    Near(squares / trials - mean * mean, 100 * p * (1 - p), 1.3);
}
void FeaturesTest() {
    const std::vector<float> pulses{0, 0, 1, 1, 0, 0, 2, 2, 0};
    auto f = ExtractFeatures(pulses, 1., 2., .5, 10.);
    Near(f.integral_PE_ns, 6.);
    Near(f.charge_PE, 3.);
    Near(f.toa_ns, 11.5);
    Near(f.tot_ns, 2.);
    Check(!f.clipped, "complete first pulse");
    f = ExtractFeatures({0, 1, 1}, 1, 1, .5);
    Check(f.clipped && std::isnan(f.tot_ns), "right-clipped ToT");
    f = ExtractFeatures({1, 1, 0}, 1, 1, .5);
    Check(f.clipped && std::isnan(f.tot_ns) && f.toa_ns == 0., "left-clipped ToT");
    f = ExtractFeatures({0, .1f, 0}, 1, 1, .5);
    Check(std::isnan(f.toa_ns) && f.tot_ns == 0., "subthreshold timing");
    const auto settings = ReadConfiguration(DIGITIZER_DEFAULT_CONFIG, "run").sensors;
    const double area = SinglePEArea(settings.scintillation, 12345);
    sipm::SiPMSensor sensor(MakeProperties(settings.scintillation));
    sensor.rng().seed(12345);
    sensor.addPhoton(0.);
    sensor.runEvent();
    const auto signal = sensor.signal();
    Near(ExtractFeatures(signal.waveform(), signal.sampling(), area, .5).charge_PE, 1., 1.e-5);
    auto noisy = settings.scintillation;
    noisy.darkCountsEnabled = true;
    noisy.crossTalkEnabled = true;
    noisy.delayedCrossTalkEnabled = true;
    noisy.afterPulsingEnabled = true;
    const auto properties = MakeProperties(noisy);
    Check(properties.hasDcr() && properties.hasXt() && properties.hasDXt() && properties.hasAp(),
          "optional sensor effects configurable");
    Check(!MakeProperties(settings.scintillation).hasDXt(), "upstream delayed cross-talk setter works");
    for (int effect = 0; effect < 4; ++effect) {
        auto configured = settings.scintillation;
        if (effect == 0) {
            configured.darkCountsEnabled = true;
            configured.darkCountRate_Hz = 1.e8;
        }
        if (effect == 1 || effect == 2) {
            configured.crossTalkEnabled = true;
            configured.crossTalkProbability = .5;
        }
        if (effect == 2) {
            configured.delayedCrossTalkEnabled = true;
            configured.delayedCrossTalkFraction = .5;
        }
        if (effect == 3) {
            configured.afterPulsingEnabled = true;
            configured.afterPulseProbability = .5;
        }
        sipm::SiPMSensor test(MakeProperties(configured));
        test.rng().seed(12345);
        test.addPhotons(std::vector<double>(100, 10.));
        test.runEvent();
        const auto truth = test.debug();
        Check((effect == 0   ? truth.nDcr
               : effect == 1 ? truth.nXt
               : effect == 2 ? truth.nDXt
                             : truth.nAp) > 0,
              "configured sensor effect produces truth hits");
        Check((effect == 0 || truth.nDcr == 0) && (effect == 3 || truth.nAp == 0),
              "unselected noise effects stay off");
        const auto response = test.signal();
        Check(std::isfinite(ExtractFeatures(response.waveform(), response.sampling(), area, .5).charge_PE),
              "finite noisy sensor response");
    }
    Check(ChannelSeed(1, 2, false, 3, 4) != ChannelSeed(1, 2, false, 4, 3), "ordered channel seeding");
}
} // namespace
int main(int argc, char** argv) {
    try {
        Check(argc == 2, "test output directory argument required");
        const std::filesystem::path directory = argv[1];
        std::filesystem::create_directories(directory);
        FeaturesTest();
        PostProcessTest();
        TreeCyclesTest();
        Arguments options;
        options.mode = "digitize";
        auto config = hidra::pipeline::ReadJson(DIGITIZER_DEFAULT_CONFIG);
        config["output"]["keep_processed"] = true;
        options.config = (directory / "replay.json").string();
        std::ofstream(options.config) << config;
        options.input = (directory / "input.root").string();
        options.output = (directory / "standard.root").string();
        Fixture(options.input);
        Run(options);
        const auto standard = Inspect(options.output, false);
        // A compact final file remains a complete input for redigitization.
        const auto fullInput = options.input;
        options.input = options.output;
        options.output = (directory / "redigitized.root").string();
        Run(options);
        const auto redigitized = Inspect(options.output, false);
        for (std::size_t field = 0; field < standard.size(); ++field)
            for (std::size_t i = 0; i < standard[field].size(); ++i)
                Check(standard[field][i] == redigitized[field][i] ||
                          (std::isnan(standard[field][i]) && std::isnan(redigitized[field][i])),
                      "redigitized compact response unchanged");
        options.input = fullInput;
        options.output = (directory / "debug.root").string();
        config["output"]["debug"] = true;
        config["output"]["waveforms_per_type"] = 1;
        options.config = (directory / "debug.json").string();
        std::ofstream(options.config) << config;
        Run(options);
        const auto debug = Inspect(options.output, true);
        for (std::size_t field = 0; field < standard.size(); ++field)
            for (std::size_t i = 0; i < standard[field].size(); ++i)
                Check(standard[field][i] == debug[field][i] ||
                          (std::isnan(standard[field][i]) && std::isnan(debug[field][i])),
                      "debug-independent deterministic output");
        options.events = 1;
        options.output = (directory / "subset.root").string();
        Run(options);
        Inspect(options.output, true, 1);
        for (const auto& pair :
             std::vector<std::pair<std::string, std::string>>{{"metadata", "schema version"},
                                                              {"version", "schema version"},
                                                              {"zero", "zero-input SiPM"},
                                                              {"missing", "missing branch"},
                                                              {"fractional", "PE count"},
                                                              {"negative", "PE count"},
                                                              {"nonfinite", "arrival time"},
                                                              {"mismatch", "mismatched PE"},
                                                              {"duplicate", "duplicate channel"},
                                                              {"event", "EventID mismatch"},
                                                              {"entries", "misaligned processed"}}) {
            Fixture(options.input, pair.first);
            Reject(options, pair.second);
        }
        std::cout
            << "PASS waveform features, ROOT schema, input totals, reproducibility, and invalid inputs\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "FAILED: " << error.what() << '\n';
        return 1;
    }
}
