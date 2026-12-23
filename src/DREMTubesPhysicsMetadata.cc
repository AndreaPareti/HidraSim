// Record the selected physics list, production cuts and Geant4 dataset versions.
#include "DREMTubesPhysicsMetadata.hh"
#include "DREMTubesPhysicsList.hh"

#include "G4EmParameters.hh"
#include "G4HadronicParameters.hh"
#include "G4ProductionCuts.hh"
#include "G4Region.hh"
#include "G4RegionStore.hh"
#include "G4SystemOfUnits.hh"

#include <nlohmann/json.hpp>

#include <cstdlib>
#include <filesystem>
#include <stdexcept>
#include <string>

namespace {
using Json = nlohmann::json;
namespace fs = std::filesystem;

struct Dataset {
    const char* name;
    const char* variable;
    const char* installPath;
};

std::string Version(const std::string& name, fs::path directory)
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
    // Prefer paths already selected by the physics configuration. Calling
    // G4FindDataDir on unused datasets would change the process environment.
    const std::string name = dataset.name;
    if (name == "G4EMLOW") return std::string(G4EmParameters::Instance()->GetDirLEDATA());
    if (name == "G4PARTICLEXS") return std::string(G4HadronicParameters::Instance()->GetDirPARTICLEXS());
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
        const auto version = Version(dataset.name, path);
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
} // namespace

Json hidra_run_metadata::GetPhysics(const DREMTubesPhysicsList& physics)
{
    Json result = {
        {"reference_list", std::string(physics.GetReferenceListName())},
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
