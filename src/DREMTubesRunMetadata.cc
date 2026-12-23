// Save the settings used by the simulation beside each ROOT run file.
// Only the master writes metadata. Reading these settings must not generate
// particles, draw random numbers, or change the configuration of a later run.
#include "DREMTubesRunMetadata.hh"
#include "DREMTubesDetectorConstruction.hh"
#include "DREMTubesPhysicsList.hh"
#include "DREMTubesPhysicsMetadata.hh"
#include "DREMTubesSignalHelper.hh"

#ifdef DREMTUBES_HAS_GIT_VERSION
#include "DREMTubesGitVersion.hh"
#endif

#include "G4GeneralParticleSourceData.hh"
#include "G4ParticleDefinition.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4UIcommand.hh"
#include "G4UImanager.hh"
#include "G4Version.hh"
#include "Randomize.hh"

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

using Json = nlohmann::json;

Json commandLine = Json::array();
Json macroPath = nullptr;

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

Json GetCommands()
{
    auto* ui = G4UImanager::GetUIpointer();
    Json commands = Json::array();
    for (int index = 0; index < ui->GetNumberOfHistory(); ++index) {
        commands.push_back(std::string(ui->GetPreviousCommand(index)));
    }
    return commands;
}

Json GetRandom(const Json& commands)
{
    const auto* engine = G4Random::getTheEngine();
    Json random = {{"engine", engine->name()}, {"initial_seeds", {engine->getSeed()}},
                   {"seed_source", "engine"}};
    // CLHEP's seed-array pointer has no portable length or lifetime. Keep
    // the actual UI input, including zero seeds, across successive beamOn calls.
    for (auto it = commands.rbegin(); it != commands.rend(); ++it) {
        const auto& line = it->get_ref<const std::string&>();
        if (line.find("/random/") == std::string::npos) continue;
        std::istringstream input(line);
        std::string command;
        input >> command;
        if (command == "/random/resetEngineFrom") {
            random["initial_seeds"] = nullptr;
            random["seed_source"] = command;
            break;
        }
        if (command != "/random/setSeeds") continue;
        std::vector<long> seeds;
        std::string token;
        // Match G4RunMessenger's integer conversion of each individual token.
        while (input >> token && token.front() != '#') {
            seeds.push_back(G4UIcommand::ConvertToLongInt(token.c_str()));
        }
        if (seeds.size() < 2) continue; // Geant4 ignores a single argument.
        random["initial_seeds"] = seeds;
        random["seed_source"] = command;
        break;
    }
    return random;
}

Json XYZ(const G4ThreeVector& v)
{
    return {v.x(), v.y(), v.z()};
}

Json GetSource(const G4SingleParticleSource& source)
{
    const auto* particle = source.GetParticleDefinition();
    if (!particle) throw std::runtime_error("GPS source has no particle definition");
    auto* energy = source.GetEneDist();
    auto* angle = source.GetAngDist();
    const auto* pos = source.GetPosDist();
    const auto& type = energy->GetEnergyDisType();
    const auto angular = angle->GetDistType();
    const auto& position = pos->GetPosDisType();
    Json config = {
        {"particle", std::string(particle->GetParticleName())},
        {"pdg_id", particle->GetPDGEncoding()},
        {"particles_per_vertex", source.GetNumberOfParticles()},
        {"energy_distribution", std::string(type)},
        {"angular_distribution", std::string(angular)},
        {"position_distribution", std::string(position)},
        {"centre_mm", XYZ(pos->GetCentreCoords() / mm)}
    };
    if (type == "Mono" || type == "Gauss") config["energy_GeV"] = energy->GetMonoEnergy() / GeV;
    if (type == "Gauss") config["sigma_GeV"] = energy->GetSE() / GeV;
    if (angular == "planar") config["direction"] = XYZ(angle->GetDirection());
    if (angular == "iso" || angular == "cos") {
        config["theta_deg"] = {angle->GetMinTheta() / deg, angle->GetMaxTheta() / deg};
        config["phi_deg"] = {angle->GetMinPhi() / deg, angle->GetMaxPhi() / deg};
    }
    if (position != "Point") {
        const auto& shape = pos->GetPosDisShape();
        if (pos->GetRotx() != G4ThreeVector(1, 0, 0) || pos->GetRoty() != G4ThreeVector(0, 1, 0)) {
            config["position_axes"] = {XYZ(pos->GetRotx()), XYZ(pos->GetRoty())};
        }
        config["shape"] = std::string(shape);
        if (shape == "Circle" || shape == "Annulus" || shape == "Sphere" || shape == "Cylinder") {
            config["radius_mm"] = pos->GetRadius() / mm;
            if (shape == "Annulus") config["inner_radius_mm"] = pos->GetRadius0() / mm;
            if (shape == "Cylinder") config["half_length_mm"] = pos->GetHalfZ() / mm;
        } else {
            config["half_width_mm"] = {pos->GetHalfX() / mm, pos->GetHalfY() / mm};
            if (position == "Volume" || position == "Surface") {
                config["half_width_mm"].push_back(pos->GetHalfZ() / mm);
            }
        }
    }
    return config;
}

Json GetBeam()
{
    // GPS data is shared. At master run start workers are idle. The indexed
    // getter also selects the source, so restore it before serializing anything.
    auto* gps = G4GeneralParticleSourceData::Instance();
    const int count = gps->GetSourceVectorSize();
    const auto* selected = gps->GetCurrentSource();
    std::vector<const G4SingleParticleSource*> sources(count, selected);
    if (count > 1) {
        int restore = -1;
        for (int i = 0; i < count; ++i) {
            sources[i] = gps->GetCurrentSource(i);
            if (sources[i] == selected) restore = i;
        }
        if (restore >= 0) gps->GetCurrentSource(restore);
    }

    Json beam = {{"sources", Json::array()}, {"multiple_vertex", gps->GetMultipleVertex()},
                 {"flat_sampling", gps->GetFlatSampling()}};
    for (int i = 0; i < count; ++i) {
        auto source = GetSource(*sources[i]);
        source["intensity"] = gps->GetIntensity(i);
        beam["sources"].push_back(std::move(source));
    }
    return beam;
}

Json GetCounters()
{
    Json included = Json::array();
    Json excluded = Json::array();
    auto record = [&](const char* name, bool enabled) {
        (enabled ? included : excluded).push_back(name);
    };
    const int lateralCount = 4 * NofLeakCounterLayers;
    record("preshower", PreShowerIn);
    record("lateral_leakage", LeakageCounterIn && lateralCount > 0);
    record("tail_catcher", LeakageCounterIn);
    record("lateral_truth_leakage", TruthLeakageIn);
    record("downstream_truth_leakage", TruthLeakageIn);
    record("backscatter", BackscatterIn);

    // VecLeakCounter keeps its configured layout even without physical counters.
    return {
        {"included", included},
        {"excluded", excluded},
        {"lateral_leakage", {
            {"layers", NofLeakCounterLayers},
            {"counters_per_layer", 4},
            {"total_counters", LeakageCounterIn ? lateralCount : 0},
            {"ordering", {"up", "right", "down", "left"}}
        }},
        {"tail_catcher", {{"vector_index", lateralCount}}},
        {"backscatter", {
            {"volume", "truthLeakFront"},
            {"output_variable", "BackscatterEnergy"},
            {"direction", "upstream"},
            {"quantity", "kinetic_energy"},
            {"unit", "MeV"}
        }}
    };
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
        {"preshower_enabled", PreShowerIn},
        {"leakage_counter_enabled", LeakageCounterIn},
        {"truth_leakage_enabled", TruthLeakageIn},
        {"backscatter_enabled", BackscatterIn},
        {"counters", GetCounters()},
        {"leakage_counter_layers", NofLeakCounterLayers},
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

void hidra_run_metadata::Initialize(const std::vector<std::string>& arguments, const std::string& macro)
{
    commandLine = arguments;
    macroPath = macro.empty() ? Json(nullptr) : Json(macro);
    // The usual short UI history would discard setup commands in long scans.
    // Retain commands in memory; no fixed-name history file is created.
    G4UImanager::GetUIpointer()->SetMaxHistSize(std::numeric_limits<int>::max());
}

void hidra_run_metadata::Write(const G4Run& run, bool savePrimaryDirection)
{
    const auto* manager = G4RunManager::GetRunManager();
    const auto* detector = dynamic_cast<const DREMTubesDetectorConstruction*>(manager->GetUserDetectorConstruction());
    const auto* physics = dynamic_cast<const DREMTubesPhysicsList*>(manager->GetUserPhysicsList());
    if (!detector || !physics) throw std::runtime_error("cannot read HidraSim run configuration");

    Json metadata = {
        {"schema_version", 1},
        {"software", GetSoftware()},
        {"geant4_version", std::string(G4Version)},
        {"command_line", commandLine},
        {"macro_path", macroPath},
        {"output", {{"save_primary_direction", savePrimaryDirection}}},
        {"run_id", run.GetRunID()},
        {"threads", manager->GetNumberOfThreads()},
        {"requested_events", manager->GetNumberOfEventsToBeProcessed()},
        {"commands_through_run_start", GetCommands()},
        {"beam", GetBeam()},
        {"geometry", GetGeometry(*detector)},
        {"physics", GetPhysics(*physics)},
        {"signal_helper_defaults", GetSignalHelpers()}
    };
    metadata["random"] = GetRandom(metadata.at("commands_through_run_start"));

    const std::string filename = "DREMTubesout_Run" + std::to_string(run.GetRunID()) + ".metadata.json";
    std::ofstream output(filename + ".tmp");
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output << metadata.dump(2) << '\n';
    output.close();
    std::filesystem::rename(filename + ".tmp", filename);
    G4cout << "DREMTubes-> Run metadata: " << filename << G4endl;
}
