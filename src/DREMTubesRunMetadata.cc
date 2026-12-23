// Save the settings used by the simulation beside each ROOT run file.
// Only the master writes metadata. Reading these settings must not generate
// particles, draw random numbers, or change the configuration of a later run.
#include "DREMTubesRunMetadata.hh"
#include "DREMTubesDetectorConstruction.hh"
#include "DREMTubesSignalHelper.hh"

#ifdef DREMTUBES_HAS_GIT_VERSION
#include "DREMTubesGitVersion.hh"
#endif

#include "G4ProductionCuts.hh"
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4UIcommand.hh"
#include "G4UImanager.hh"
#include "G4Version.hh"
#if G4VERSION_NUMBER >= 1120
#include "G4EmParameters.hh"
#include "G4HadronicParameters.hh"
#endif
#include "Randomize.hh"

#include <nlohmann/json.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

namespace {

using Json = nlohmann::json;
namespace fs = std::filesystem;

Json commandLine = Json::array();
Json macroPath = nullptr;
std::string referenceList;

Json GetSoftware()
{
    Json software = {{"git_commit", nullptr}, {"edited_over_last_commit", nullptr}};
#ifdef DREMTUBES_HAS_GIT_VERSION
    if (DREMTUBES_GIT_COMMIT[0] != '\0') software["git_commit"] = DREMTUBES_GIT_COMMIT;
    if (DREMTUBES_EDITED_OVER_LAST_COMMIT >= 0) {
        software["edited_over_last_commit"] = DREMTUBES_EDITED_OVER_LAST_COMMIT != 0;
    }
#endif
    return software;
}

std::vector<std::string> GetCommands()
{
    auto* ui = G4UImanager::GetUIpointer();
    std::vector<std::string> commands;
    for (int index = 0; index < ui->GetNumberOfHistory(); ++index) {
        commands.emplace_back(ui->GetPreviousCommand(index));
    }
    return commands;
}

Json GetRandom(const std::vector<std::string>& commands)
{
    const auto* engine = G4Random::getTheEngine();
    // CLHEP's seed-array pointer has no portable length or lifetime. Keep
    // the actual UI input, including zero seeds, across successive beamOn calls.
    for (auto it = commands.rbegin(); it != commands.rend(); ++it) {
        if (it->find("/random/") == std::string::npos) continue;
        std::istringstream input(*it);
        std::string command;
        input >> command;
        if (command == "/random/resetEngineFrom") {
            return {{"engine", engine->name()}, {"initial_seeds", nullptr}, {"seed_source", command}};
        }
        if (command != "/random/setSeeds") continue;
        std::vector<long> seeds;
        std::string token;
        // Match G4RunMessenger's integer conversion of each individual token.
        while (input >> token && token.front() != '#') {
            seeds.push_back(G4UIcommand::ConvertToLongInt(token.c_str()));
        }
        if (seeds.size() < 2) continue; // Geant4 ignores a single argument.
        return {{"engine", engine->name()}, {"initial_seeds", seeds}, {"seed_source", command}};
    }
    return {{"engine", engine->name()}, {"initial_seeds", {engine->getSeed()}}, {"seed_source", "engine"}};
}

struct Dataset {
    const char* name;
    const char* variable;
    const char* installPath;
};

std::string DatasetVersion(const std::string& name, fs::path directory)
{
    // Match the complete Geant4 directory convention, e.g. G4NDL4.7.1.
    if (!directory.has_filename()) directory = directory.parent_path();
    const auto base = directory.filename().string();
    if (base.compare(0, name.size(), name) != 0) return {};
    const auto version = base.substr(name.size());
    if (version.empty() || version.front() == '.' || version.back() == '.' ||
        version.find("..") != std::string::npos ||
        version.find_first_not_of("0123456789.") != std::string::npos) return {};
    return version;
}

fs::path RuntimeDirectory(const Dataset& dataset)
{
#if G4VERSION_NUMBER >= 1120
    // Prefer paths already selected by the physics configuration. Calling
    // G4FindDataDir on unused datasets would change the process environment.
    const std::string name = dataset.name;
    if (name == "G4EMLOW") return std::string(G4EmParameters::Instance()->GetDirLEDATA());
    if (name == "G4PARTICLEXS") return std::string(G4HadronicParameters::Instance()->GetDirPARTICLEXS());
#endif
    if (const char* path = std::getenv(dataset.variable)) return path;
    if (!dataset.installPath[0]) return {};
    if (const char* root = std::getenv("GEANT4_DATA_DIR")) {
        return fs::path(root) / fs::path(dataset.installPath).filename();
    }
    return dataset.installPath;
}

Json GetDatasets()
{
    static const Dataset datasets[] = {
#ifdef DREMTUBES_HAS_DATASET_LIST
#include "DREMTubesDatasets.inc"
#else
        {"G4EMLOW", "G4LEDATA", ""},
        {"G4PARTICLEXS", "G4PARTICLEXSDATA", ""},
        {"G4NDL", "G4NEUTRONHPDATA", ""},
        {"G4SAIDDATA", "G4SAIDXSDATA", ""},
        {"G4PII", "G4PIIDATA", ""},
#endif
    };
    Json result = Json::object();
    for (const auto& dataset : datasets) {
        const auto path = RuntimeDirectory(dataset);
        std::error_code error;
        if (path.empty() || !fs::is_directory(path, error)) continue;
        const auto version = DatasetVersion(dataset.name, path);
        if (!version.empty()) result[dataset.name] = version;
    }
    return result;
}

Json RangeCuts(const G4ProductionCuts& cuts)
{
    return {
        {"gamma", cuts.GetProductionCut(idxG4GammaCut) / mm},
        {"electron", cuts.GetProductionCut(idxG4ElectronCut) / mm},
        {"positron", cuts.GetProductionCut(idxG4PositronCut) / mm},
        {"proton", cuts.GetProductionCut(idxG4ProtonCut) / mm}
    };
}

Json GetPhysics()
{
    Json result = {
        {"reference_list", referenceList},
        {"datasets", GetDatasets()}
    };
    const auto* regions = G4RegionStore::GetInstance();
    const auto* world = regions->GetRegion("DefaultRegionForTheWorld", false);
    if (!world || !world->GetProductionCuts()) {
        throw std::runtime_error("cannot read Geant4 world production cuts");
    }
    const auto* defaults = world->GetProductionCuts();
    result["production_cuts_mm"] = RangeCuts(*defaults);
    for (const auto* region : *regions) {
        const auto* cuts = region->GetProductionCuts();
        if (region->IsInMassGeometry() && cuts && cuts != defaults) {
            result["region_production_cuts_mm"][region->GetName()] = RangeCuts(*cuts);
        }
    }
    return result;
}

Json GetGeometry(const DREMTubesDetectorConstruction& detector)
{
    return {
        {"n_modules_x", NofmodulesX},
        {"n_modules_y", NofmodulesY},
        {"active_modules", NoModulesActive},
        {"fibers_columns", NofFiberscolumn},
        {"fibers_rows", NofFibersrow},
        {"module_length_mm", moduleZ / mm},
        {"tube_radius_mm", detector.GetTubeRadius() / mm},
        {"materials", detector.GetMaterials()},
        {"packing_factor", detector.GetPackingFactor()},
        {"rotated_modules", irot},
        {"x_shift_mm", detector.GetConstructedXshift() / mm},
        {"y_shift_mm", detector.GetConstructedYshift() / mm},
        {"horizontal_rotation_deg", detector.GetConstructedOrzrot() / deg},
        {"vertical_rotation_deg", detector.GetConstructedVerrot() / deg},
        {"ancillary_volumes", {
            {"preshower", PreShowerIn},
            {"lateral_leakage", LeakageCounterIn && NofLeakCounterLayers > 0},
            {"tail_catcher", LeakageCounterIn},
            {"lateral_truth_leakage", TruthLeakageIn},
            {"downstream_truth_leakage", TruthLeakageIn},
            {"backscatter_truth_leakage", BackscatterIn}
        }},
        {"module_map", modflag},
        {"sipm_modules", SiPMMod}
    };
}

Json GetSignalHelpers()
{
    const auto* helper = DREMTubesSignalHelper::Instance();
    return {
        {"birks_constant_mm_per_MeV", helper->GetBirksConstant() / (mm / MeV)},
        {"scin_pe_per_MeV", helper->GetScinPEPerMeV()},
        {"cher_pe_per_photon", helper->GetCherPEPerPhoton()},
        {"scin_attenuation_length_mm", helper->GetScinAttenuationLength() / mm},
        {"cher_attenuation_length_mm", helper->GetCherAttenuationLength() / mm}
    };
}

} // namespace

void hidra_run_metadata::Initialize(const std::vector<std::string>& arguments, const std::string& macro,
                                    const std::string& physicsList)
{
    commandLine = arguments;
    referenceList = physicsList;
    macroPath = macro.empty() ? Json(nullptr) : Json(macro);
    // The usual short UI history would discard setup commands in long scans.
    // Retain commands in memory; no fixed-name history file is created.
    G4UImanager::GetUIpointer()->SetMaxHistSize(std::numeric_limits<int>::max());
}

void hidra_run_metadata::Write(const G4Run& run, bool savePrimaryDirection, const std::string& rootFile)
{
    const auto* manager = G4RunManager::GetRunManager();
    const auto* detector = dynamic_cast<const DREMTubesDetectorConstruction*>(manager->GetUserDetectorConstruction());
    if (!detector) throw std::runtime_error("cannot read HidraSim run configuration");

    const auto commands = GetCommands();
    const Json metadata = {
        {"schema_version", 1},
        {"software", GetSoftware()},
        {"geant4_version", std::string(G4Version)},
        {"command_line", commandLine},
        {"macro_path", macroPath},
        {"output", {{"save_primary_direction", savePrimaryDirection}}},
        {"run_id", run.GetRunID()},
        {"threads", manager->GetNumberOfThreads()},
        {"requested_events", manager->GetNumberOfEventsToBeProcessed()},
        {"commands_through_run_start", commands},
        {"random", GetRandom(commands)},
        {"geometry", GetGeometry(*detector)},
        {"physics", GetPhysics()},
        {"signal_helper_defaults", GetSignalHelpers()}
    };

    if (rootFile.empty()) throw std::runtime_error("missing ROOT output filename");
    const auto filename = fs::path(rootFile).replace_extension(".metadata.json").string();
    std::ofstream output(filename + ".tmp");
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output << metadata.dump(2) << '\n';
    output.close();
    fs::rename(filename + ".tmp", filename);
    G4cout << "DREMTubes-> Run metadata: " << filename << G4endl;
}
