#include "Pipeline.hh"
#include "RootIO.hh"
#include "PostProcess.hh"
#include "PipelineSupport.hh"
#include <TROOT.h>
#include <iostream>
#include <optional>

using namespace hidra::digitizer;
using namespace hidra::pipeline;

namespace {
Json Stored(TFile& input, const char* name) {
    auto* value = input.Get<TNamed>(name);
    Require(value, std::string("missing ") + name);
    return Json::parse(value->GetTitle());
}

} // namespace
namespace hidra::digitizer {
void Process(const Arguments& args) {
    TFile source(args.input.c_str(), "READ");
    Require(!source.IsZombie(), "cannot open " + args.input);
    if (args.mode == "validate") {
        const bool final = source.Get<TTree>("digitized");
        auto* keep = source.Get<TParameter<int>>("parameters/KeepSDInfo");
        ValidatePipeline(args.input.c_str(), final ? "digitized" : "processed", -1, keep && keep->GetVal(),
                         "", false);
        return;
    }
    Require(!args.output.empty() && !args.config.empty(), "--config and --output are required");
    CheckPaths(args.input, args.output);
    auto config = ReadConfiguration(args.config, args.mode);
    const bool saved = args.mode == "digitize";
    const bool final = args.mode != "postprocess";
    Input input(source, saved);
    const auto entries = args.events < 0 ? input.simulation->GetEntries()
                                         : std::min(args.events, input.simulation->GetEntries());

    Json metadata;
    std::optional<Geometry> geometry;
    std::optional<PostProcessor> post;
    std::optional<SiPMSimulation> sensors;
    if (saved) {
        std::cout << "Using saved photoelectrons and inherited PostProcess settings. Only sensor and output "
                     "settings are applied.\n";
        // Older full-layout files may have only scalar metadata.
        metadata = source.Get("parameters/SimulationMetadata")
                       ? Stored(source, "parameters/SimulationMetadata")
                       : Json::object();
        config.effective["postprocess"] = source.Get("parameters/PostProcessConfiguration")
                                              ? Stored(source, "parameters/PostProcessConfiguration")
                                              : Json(nullptr);
    } else {
        metadata =
            args.metadata.empty() ? Stored(source, "parameters/SimulationMetadata") : ReadJson(args.metadata);
        const double scin = GenerationYield(metadata, "scin_pe_per_MeV");
        const double cher = GenerationYield(metadata, "cher_pe_per_photon");
        geometry = Geometry::Load(metadata);
        post.emplace(config.post, *geometry, scin, cher);
    }
    if (!final)
        config.output.keepProcessed = true;
    config.effective["output"]["keep_processed"] = config.output.keepProcessed;
    if (final)
        sensors.emplace(config);
    std::cout << args.mode << " " << entries << " events from " << args.input << std::endl;
    TFile destination(args.output.c_str(), "CREATE");
    Require(!destination.IsZombie(), "cannot create " + args.output);
    {
        Output output(destination, input, config, final);
        for (Long64_t entry = 0; entry < entries; ++entry) {
            try {
                input.Read(entry);
                if (post)
                    output.processed = post->Process(input.Hits());
                else
                    output.processed = input.processed;
                if (sensors)
                    output.digitized = sensors->Process(output.processed, entry, input.time);
                output.WriteEvent();
            } catch (const std::exception& error) {
                throw std::runtime_error("entry " + std::to_string(entry) + ": " + error.what());
            }
            if ((entry + 1) % 100 == 0)
                std::cout << entry + 1 << "/" << entries << std::endl;
        }
        output.Finish(config, metadata, sensors ? &*sensors : nullptr,
                      saved ? source.GetDirectory("parameters") : nullptr);
    }
    destination.Close();
    Require(!destination.TestBit(TFile::kWriteError), "ROOT file write failed");
    ValidatePipeline(args.output.c_str(), final ? "digitized" : "processed", args.events,
                     config.output.keepSDInfo, args.input.c_str(), saved);
    // The launcher stores this exact snapshot alongside its execution record.
    Json record = {{"simulation", metadata},
                   {"configuration", config.effective},
                   {"entries", entries},
                   {"root_version", gROOT->GetVersion()},
                   {"simsipm_revision", SIMSIPM_REVISION}};
    std::cout << "HIDRA_RECORD " << record.dump() << std::endl;
}
} // namespace hidra::digitizer
