// Read a pipeline test file and its expected metadata and event count.
// Fail if the saved branches, channel sums or event order differ from the fixture.

#include "../include/PipelineSupport.hh"
#include <TLeaf.h>
#include <TKey.h>
#include <set>
#include <regex>
void InspectPipeline(const char* path, bool sd, int count, const char* expectedMetadata = "",
                     bool final = true) {
    using namespace hidra::pipeline;
    TFile f(path);
    std::set<std::string> rootNames;
    for (auto* object : *f.GetListOfKeys())
        Require(rootNames.insert(object->GetName()).second, "duplicate top-level key cycle");
    const std::set<std::string> expectedRoot =
        final ? std::set<std::string>{"DREMTubesout", "processed", "digitized", "parameters"}
              : std::set<std::string>{"DREMTubesout", "processed", "parameters"};
    Require(rootNames == expectedRoot, "top-level ROOT layout");
    auto* parameters = f.GetDirectory("parameters");
    Require(parameters, "parameters directory missing");
    std::set<std::string> parameterNames;
    for (auto* object : *parameters->GetListOfKeys())
        Require(parameterNames.insert(object->GetName()).second, "duplicate parameter key cycle");
    std::set<std::string> expectedParameters{"ScinPEPerMeV",
                                             "CherPEPerPhoton",
                                             "ScinAttenuationEnabled",
                                             "ScinAttenuationLength_mm",
                                             "CherAttenuationEnabled",
                                             "CherAttenuationLength_mm",
                                             "ProcessRandomSeed",
                                             "PMTTimeThresholdPE",
                                             "SimulationMetadata",
                                             "PipelineConfiguration",
                                             "PostProcessConfiguration",
                                             "PipelineSchemaVersion",
                                             "ProcessedTreeLayout",
                                             "KeepSDInfo"};
    if (final) {
        for (const auto* name :
             {"DigitizerConfiguration", "SimSiPMGitRevision", "DigitizerTimeConvention",
              "DigitizerToTDefinition", "DigitizerRandomSeed", "DigitizerSchemaVersion", "DigitizerDebug",
              "DigitizerWaveformsPerType", "DigitizerThreshold_PE", "ScinSiPMSinglePEArea_PE_ns",
              "ScinSiPMSampling_ns", "ScinSiPMSignalLength_ns", "ScinSiPMOutOfWindowPE",
              "CherSiPMSinglePEArea_PE_ns", "CherSiPMSampling_ns", "CherSiPMSignalLength_ns",
              "CherSiPMOutOfWindowPE"})
            expectedParameters.insert(name);
    }
    Require(parameterNames == expectedParameters, "stored parameter names");
    Require(parameters->Get<TParameter<int>>("PipelineSchemaVersion")->GetVal() == 5,
            "pipeline schema version");
    Require(std::string(parameters->Get<TNamed>("ProcessedTreeLayout")->GetTitle()) ==
                (final ? "compact" : "full"),
            "processed layout metadata");
    Require(parameters->Get<TParameter<int>>("KeepSDInfo")->GetVal() == sd, "stored SD retention");
    Require(parameters->Get<TParameter<double>>("ScinPEPerMeV")->GetVal() == 9.5, "stored PE conversion");
    auto* stored = parameters->Get<TNamed>("SimulationMetadata");
    Require(stored, "simulation metadata missing");
    const auto metadata = Json::parse(stored->GetTitle());
    Require(metadata.contains("geometry") && metadata.at("geometry").is_object(),
            "geometry metadata missing");
    if (expectedMetadata && *expectedMetadata)
        Require(metadata == ReadJson(expectedMetadata),
                "simulation metadata changed during processing/digitization");
    auto* original = f.Get<TTree>("DREMTubesout");
    auto* processed = f.Get<TTree>("processed");
    auto* digi = f.Get<TTree>("digitized");
    Require(original && processed && (!final || digi), "pipeline trees");
    auto& channels = ProcessedChannelTree(f, *processed);
    if (!final)
        Require(processed->GetBranch("ScinSiPM.TowerID") && processed->GetBranch("ScinPMT.nDetectedPE"),
                "standalone input retained");
    const std::regex unitSuffix("_(mm_per_ns|PE_ns|ns|mm|PE)$");
    for (auto* tree : {original, processed, digi})
        if (tree) {
            for (auto* branch : *tree->GetListOfBranches())
                Require(!std::regex_search(std::string(branch->GetName()), unitSuffix),
                        "unit suffix in output branch name");
        }
    Require(original->GetEntries() == count && processed->GetEntries() == count &&
                (!final || digi->GetEntries() == count),
            "entry count");
    Require(bool(original->GetBranch("DREMTScin.nDetectedPE")) == sd, "SD retention");
    Require(std::string(original->GetLeaf("ExtraFloat")->GetTypeName()) == "Float_t", "float ROOT type");
    // Processing exposes detector counts; the final tree exposes per-channel response.
    for (auto* tree : {processed, digi}) {
        if (!tree)
            continue;
        std::set<std::string> scalars;
        for (auto* branch : *tree->GetListOfBranches()) {
            const std::string name = branch->GetName();
            if (name.find('.') == std::string::npos)
                scalars.insert(name);
        }
        const std::set<std::string> expected =
            tree == processed ? std::set<std::string>{"EventID",  "TotalScin", "TotalCher", "SiPMScin",
                                                      "SiPMCher", "PMTScin",   "PMTCher"}
                              : std::set<std::string>{"EventID"};
        Require(scalars == expected, "detector scalar schema");
    }
    std::vector<double>* legacy = nullptr;
    original->SetBranchAddress("LegacyVector", &legacy);
    std::vector<std::vector<double>>* scin = nullptr;
    processed->SetBranchAddress("ScinSiPM.nDetectedPE", &scin);
    std::vector<std::vector<double>>* cher = nullptr;
    processed->SetBranchAddress("CherSiPM.nDetectedPE", &cher);
    std::vector<Long64_t>* pmtScin = nullptr;
    channels.SetBranchAddress("ScinPMT.nDetectedPE", &pmtScin);
    std::vector<Long64_t>* pmtCher = nullptr;
    channels.SetBranchAddress("CherPMT.nDetectedPE", &pmtCher);
    std::vector<double>* charge = nullptr;
    if (digi)
        digi->SetBranchAddress("ScinSiPM.charge", &charge);
    const int ids[] = {7, 2, 99};
    const auto sum = [](const auto& values) { return std::accumulate(values.begin(), values.end(), 0.); };
    for (int i = 0; i < count; ++i) {
        original->GetEntry(i);
        processed->GetEntry(i);
        if (digi)
            digi->GetEntry(i);
        Require(original->GetLeaf("EventID")->GetValue() == ids[i], "unordered IDs preserved");
        Require(original->GetLeaf("ExtraFloat")->GetValue() == ids[i] + .25, "float value");
        Require(original->GetLeaf("FixedArray")->GetValue(2) == 4 && legacy->at(0) == ids[i],
                "original arrays/vectors");
        const double s = sum(SumBins(*scin)), c = sum(SumBins(*cher)), ps = sum(*pmtScin), pc = sum(*pmtCher);
        for (const auto& pair : std::vector<std::pair<const char*, double>>{{"SiPMScin", s},
                                                                            {"SiPMCher", c},
                                                                            {"PMTScin", ps},
                                                                            {"PMTCher", pc},
                                                                            {"TotalScin", s + ps},
                                                                            {"TotalCher", c + pc}})
            Require(processed->GetLeaf(pair.first)->GetValue() == pair.second, "PE event total");
        if (charge)
            for (double value : *charge)
                Require(std::isfinite(value), "finite SiPM charge");
        if (i == 1)
            Require(scin->empty() && cher->empty() && (!digi || charge->empty()) && s == 0 && c == 0,
                    "empty event retained");
    }
    original->ResetBranchAddresses();
    processed->ResetBranchAddresses();
    if (digi)
        digi->ResetBranchAddresses();
    delete legacy;
    delete scin;
    delete cher;
    delete pmtScin;
    delete pmtCher;
    delete charge;
}
