// Inspect the initialized master process managers without sampling interactions.
#include "DREMTubesPhysicsMetadata.hh"
#include "DREMTubesPhysicsList.hh"

#include "G4CrossSectionDataStore.hh"
#include "G4CrossSectionHP.hh"
#include "G4EmParameters.hh"
#include "G4GammaGeneralProcess.hh"
#include "G4GammaNuclearXS.hh"
#include "G4HadronicParameters.hh"
#include "G4HadronicProcess.hh"
#include "G4HadronicProcessType.hh"
#include "G4LivermorePhotoElectricModel.hh"
#include "G4LivermoreRayleighModel.hh"
#include "G4NeutronCaptureXS.hh"
#include "G4NeutronHPCaptureData.hh"
#include "G4NeutronHPElasticData.hh"
#include "G4NeutronHPFissionData.hh"
#include "G4NeutronHPInelasticData.hh"
#include "G4NeutronElasticXS.hh"
#include "G4NeutronGeneralProcess.hh"
#include "G4NeutronInelasticXS.hh"
#include "G4OpticalPhoton.hh"
#include "G4ParticleInelasticXS.hh"
#include "G4ParticleTable.hh"
#include "G4ProcessManager.hh"
#include "G4SeltzerBergerModel.hh"
#include "G4VEnergyLossProcess.hh"
#include "G4VEmProcess.hh"
#include "G4VMultipleScattering.hh"

#include <nlohmann/json.hpp>

#include <cstdlib>
#include <filesystem>
#include <string>

namespace {
using Json = nlohmann::json;
namespace fs = std::filesystem;

struct Dataset {
    const char* name;
    const char* variable;
    const char* installPath;
};

Json Version(const std::string& name, fs::path directory)
{
    // Match the complete Geant4 directory convention, e.g. G4NDL4.7.1.
    if (!directory.has_filename()) directory = directory.parent_path();
    const auto base = directory.filename().string();
    if (base.compare(0, name.size(), name) != 0) return nullptr;
    const auto version = base.substr(name.size());
    if (version.empty() || version.front() == '.' || version.back() == '.' ||
        version.find("..") != std::string::npos ||
        version.find_first_not_of("0123456789.") != std::string::npos) return nullptr;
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
        const bool available = !path.empty() && fs::is_directory(path, error);
        result[dataset.name] = {
            {"environment_variable", dataset.variable},
            {"expected_version", Version(dataset.name, dataset.installPath)},
            {"available", available},
            {"version", available ? Version(dataset.name, path) : Json(nullptr)}
        };
    }
    return result;
}

Json Provider(const G4VCrossSectionDataSet& data, const G4ParticleDefinition& particle)
{
    // A provider name alone need not identify a data library. Only link
    // implementations whose source is known. The release covers built-in code.
    Json dataset = nullptr;
    if (dynamic_cast<const G4NeutronElasticXS*>(&data) ||
        dynamic_cast<const G4NeutronInelasticXS*>(&data) ||
        dynamic_cast<const G4NeutronCaptureXS*>(&data) ||
        dynamic_cast<const G4ParticleInelasticXS*>(&data) ||
        dynamic_cast<const G4GammaNuclearXS*>(&data)) {
        dataset = "G4PARTICLEXS";
    } else if (particle.GetParticleName() == "neutron" &&
               (dynamic_cast<const G4CrossSectionHP*>(&data) ||
                dynamic_cast<const G4NeutronHPElasticData*>(&data) ||
                dynamic_cast<const G4NeutronHPInelasticData*>(&data) ||
                dynamic_cast<const G4NeutronHPCaptureData*>(&data) ||
                dynamic_cast<const G4NeutronHPFissionData*>(&data))) {
        dataset = "G4NDL";
    }
    return {{"name", std::string(data.GetName())}, {"dataset", dataset}};
}

template<class Process>
void AddEmModels(const Process& process, Json& result)
{
    const auto count = process.NumberOfModels();
    for (int i = 0; i < static_cast<int>(count); ++i) {
        if (const auto* model = process.GetModelByIndex(i)) {
            Json dataset = nullptr;
            if (dynamic_cast<const G4LivermorePhotoElectricModel*>(model) ||
                dynamic_cast<const G4LivermoreRayleighModel*>(model) ||
                dynamic_cast<const G4SeltzerBergerModel*>(model)) {
                dataset = "G4EMLOW";
            }
            result["models"].push_back(std::string(model->GetName()));
            result["providers"].push_back({{"name", std::string(model->GetName())}, {"dataset", dataset}});
        }
    }
}

Json DescribeProcess(G4VProcess& process, const G4ParticleDefinition& particle)
{
    Json result = {
        {"name", std::string(process.GetProcessName())},
        {"type", std::string(G4VProcess::GetProcessTypeName(process.GetProcessType()))}
    };
    if (auto* hadronic = dynamic_cast<G4HadronicProcess*>(&process)) {
        Json providers = Json::array();
        // Keep registration order. Geant4 gives later entries higher priority.
        if (const auto* store = hadronic->GetCrossSectionDataStore()) {
            for (const auto* data : store->GetDataSetList()) {
                if (data) providers.push_back(Provider(*data, particle));
            }
        }
        result["providers"] = providers;
        for (const auto* model : hadronic->GetHadronicInteractionList()) {
            if (model) result["models"].push_back(std::string(model->GetModelName()));
        }
    } else if (auto* gamma = dynamic_cast<G4GammaGeneralProcess*>(&process)) {
        for (const char* name : {"phot", "compt", "conv", "Rayl"}) {
            if (auto* child = gamma->GetEmProcess(name)) {
                result["subprocesses"].push_back(DescribeProcess(*child, particle));
            }
        }
        if (auto* child = gamma->GetGammaNuclear()) {
            result["subprocesses"].push_back(DescribeProcess(*child, particle));
        }
    } else if (auto* neutron = dynamic_cast<G4NeutronGeneralProcess*>(&process)) {
        for (auto type : {fHadronElastic, fHadronInelastic, fCapture}) {
            if (auto* child = neutron->GetHadronicProcess(type)) {
                result["subprocesses"].push_back(DescribeProcess(*child, particle));
            }
        }
    } else if (auto* em = dynamic_cast<G4VEmProcess*>(&process)) {
        AddEmModels(*em, result);
    } else if (auto* loss = dynamic_cast<G4VEnergyLossProcess*>(&process)) {
        AddEmModels(*loss, result);
    } else if (auto* msc = dynamic_cast<G4VMultipleScattering*>(&process)) {
        AddEmModels(*msc, result);
    }
    return result;
}

Json GetCrossSections()
{
    Json particles = Json::object();
    auto* iterator = G4ParticleTable::GetParticleTable()->GetIterator();
    iterator->reset();
    while ((*iterator)()) {
        const auto* particle = iterator->value();
        const auto* manager = particle->GetProcessManager();
        if (!manager) continue;
        Json processes = Json::array();
        for (int i = 0; i < manager->GetProcessListLength(); ++i) {
            if (!manager->GetProcessActivation(i)) continue;
            auto* process = (*manager->GetProcessList())[i];
            const auto type = process->GetProcessType();
            // Optical processes already have their own activation inventory.
            if (type == fElectromagnetic || type == fHadronic || type == fPhotolepton_hadron) {
                processes.push_back(DescribeProcess(*process, *particle));
            }
        }
        if (!processes.empty()) {
            particles[std::string(particle->GetParticleName())] = {
                {"pdg_id", particle->GetPDGEncoding()}, {"processes", processes}
            };
        }
    }
    return particles;
}
} // namespace

Json hidra_run_metadata::GetPhysics(const DREMTubesPhysicsList& physics)
{
    // Report registered processes, rather than a separate configuration flag
    // that may not describe the process manager used by Geant4.
    const auto* manager = G4OpticalPhoton::Definition()->GetProcessManager();
    Json opticalProcesses = Json::array();
    if (manager) {
        const auto* processes = manager->GetProcessList();
        for (int index = 0; index < processes->size(); ++index) {
            const auto* process = (*processes)[index];
            if (process->GetProcessType() != fOptical) continue;
            opticalProcesses.push_back({
                {"name", std::string(process->GetProcessName())},
                {"active", manager->GetProcessActivation(index)}
            });
        }
    }
    return {
        {"reference_list", std::string(physics.GetReferenceListName())},
        {"optical_photon_processes", opticalProcesses},
        {"cross_sections", GetCrossSections()},
        {"datasets", GetDatasets()}
    };
}
