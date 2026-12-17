// Save the settings used by the simulation beside each ROOT run file.
// Only the master writes metadata. Reading these settings must not generate
// particles, draw random numbers, or change the configuration of a later run.
#include "DREMTubesRunMetadata.hh"
#include "DREMTubesDetectorConstruction.hh"
#include "DREMTubesPhysicsList.hh"
#include "DREMTubesSignalHelper.hh"
#include "DREMTubesCalorimeterSD.hh"

#ifdef DREMTUBES_HAS_GIT_VERSION
#include "DREMTubesGitVersion.hh"
#endif

#include "G4OpticalPhoton.hh"
#include "G4ProcessManager.hh"
#include "G4Run.hh"
#include "G4RunManager.hh"
#include "G4SystemOfUnits.hh"
#include "G4UImanager.hh"
#include "G4Version.hh"

#include <nlohmann/json.hpp>

#include <filesystem>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {

using Json = nlohmann::json;
Json commandLine = Json::array();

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
        {"leakage_counter_layers", NofLeakCounterLayers},
        {"module_map", modflag},
        {"sipm_modules", SiPMMod}
    };
}

Json GetPhysics(const DREMTubesPhysicsList& physics)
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
        {"optical_photon_processes", opticalProcesses}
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

void hidra_run_metadata::Initialize(int argc, char** argv)
{
    for (int index = 0; index < argc; ++index) commandLine.push_back(argv[index]);
    // The usual short UI history would discard setup commands in long scans.
    // Retain commands in memory; no fixed-name history file is created.
    G4UImanager::GetUIpointer()->SetMaxHistSize(std::numeric_limits<int>::max());
}

void hidra_run_metadata::Write(const G4Run& run)
{
    const auto* manager = G4RunManager::GetRunManager();
    const auto* detector = dynamic_cast<const DREMTubesDetectorConstruction*>(manager->GetUserDetectorConstruction());
    const auto* physics = dynamic_cast<const DREMTubesPhysicsList*>(manager->GetUserPhysicsList());
    if (!detector || !physics) throw std::runtime_error("cannot read HidraSim run configuration");

    const Json metadata = {
        {"schema_version", 1},
        {"software", GetSoftware()},
        {"geant4_version", std::string(G4Version)},
        {"command_line", commandLine},
        {"binning", {
            {"time_start_ns", CalorimeterTimeStart / ns},
            {"time_bin_width_ns", CalorimeterTimeBinWidth / ns},
            {"time_bins", NofCalorimeterTimeBins},
            {"distance_start_mm", CalorimeterDistanceStart / mm},
            {"distance_bin_width_mm", CalorimeterDistanceBinWidth / mm},
            {"distance_bins", NofCalorimeterDistanceBins}
        }},
        {"timing", {
            {"propagation_model", "axial_refractive_index"},
            {"scintillation_refractive_index", ScintillationRefractiveIndex},
            {"cherenkov_refractive_index", CherenkovRefractiveIndex},
            {"scintillation_emission_delay_enabled", ScintillationDecayTime > 0.},
            {"scintillation_decay_time_ns", ScintillationDecayTime / ns},
            {"scintillation_nominal_decay_time_ns", ScintillationNominalDecayTime / ns},
            {"cherenkov_angular_correction_enabled", false}
        }},
        {"run_id", run.GetRunID()},
        {"threads", manager->GetNumberOfThreads()},
        {"requested_events", manager->GetNumberOfEventsToBeProcessed()},
        {"commands_through_run_start", GetCommands()},
        {"geometry", GetGeometry(*detector)},
        {"physics", GetPhysics(*physics)},
        {"signal_helper_defaults", GetSignalHelpers()},
        {"readout", {
            {"smearing", detector->StepSmearing() ? "step" : "offline"},
            {"step_seed", detector->StepSmearing() ? Json(DREMTubesCalorimeterSD::SmearingSeed) : Json(nullptr)},
            {"sd_attenuation_applied", false},
            {"legacy_attenuation_applied", true}
        }}
    };

    const std::string filename = "DREMTubesout_Run" + std::to_string(run.GetRunID()) + ".metadata.json";
    std::ofstream output(filename + ".tmp");
    output.exceptions(std::ios::failbit | std::ios::badbit);
    output << metadata.dump(2) << '\n';
    output.close();
    std::filesystem::rename(filename + ".tmp", filename);
    G4cout << "DREMTubes-> Run metadata: " << filename << G4endl;
}
