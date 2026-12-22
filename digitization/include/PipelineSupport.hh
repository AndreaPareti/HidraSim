// Share the ROOT layout and metadata rules across processing and validation.
// These helpers read generation yields, select retained branches and locate saved PE.

#ifndef HIDRA_PIPELINE_SUPPORT_HH
#define HIDRA_PIPELINE_SUPPORT_HH
#include "Geometry.hh"
#include <TFile.h>
#include <TTree.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TBranch.h>
#include <TLeaf.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace hidra::pipeline {
using Json = nlohmann::json;
// Only the sensitive detector defines the unattenuated PE population.
inline double GenerationYield(const Json& metadata, const std::string& key) {
    const std::string error = "expected a positive readout." + key + " from the thinning simulation";
    Require(metadata.contains("readout"), error);
    const auto& readout = metadata.at("readout");
    Require(readout.contains(key) && readout.at(key).is_number(), error);
    const double value = readout.at(key);
    Require(std::isfinite(value) && value > 0., error);
    return value;
}

inline constexpr int kPipelineSchemaVersion = 5;
inline constexpr int kDigitizedOnlyVersion = 6;
inline const std::set<std::string>& CompactProcessedBranches() {
    static const std::set<std::string> names{"EventID",      "TotalScin",
                                             "TotalCher",    "SiPMScin",
                                             "SiPMCher",     "PMTScin",
                                             "PMTCher",      "ScinSiPM.nDetectedPE",
                                             "ScinSiPM.ToA", "CherSiPM.nDetectedPE",
                                             "CherSiPM.ToA"};
    return names;
}
// Version 4 has a self-contained processed tree. Version 5 declares whether
// channel identities/PMT inputs live in processed (full) or digitized (compact).
inline bool CompactProcessed(TFile& file) {
    auto* version = file.Get<TParameter<int>>("parameters/PipelineSchemaVersion");
    Require(version && (version->GetVal() == 4 || version->GetVal() == kPipelineSchemaVersion),
            "unsupported/missing pipeline schema version");
    auto* layout = file.Get<TNamed>("parameters/ProcessedTreeLayout");
    if (version->GetVal() == 4) {
        Require(!layout || std::string(layout->GetTitle()) == "full", "invalid version-4 processed layout");
        return false;
    }
    Require(layout, "missing ProcessedTreeLayout");
    const std::string name = layout->GetTitle();
    Require(name == "full" || name == "compact", "invalid ProcessedTreeLayout");
    return name == "compact";
}
inline TTree& ProcessedChannelTree(TFile& file, TTree& processed) {
    if (!CompactProcessed(file))
        return processed;
    std::set<std::string> actual;
    for (auto* branch : *processed.GetListOfBranches())
        actual.insert(branch->GetName());
    Require(actual == CompactProcessedBranches(), "invalid compact processed branches");
    auto* channels = file.Get<TTree>("digitized");
    Require(channels && channels->GetEntries() == processed.GetEntries(),
            "compact processed requires an entry-aligned digitized tree");
    return *channels;
}
inline void NormalizeSimulationBranchNames(TTree& tree) {
    // Adapt existing simulation inputs in memory only. Cloned outputs use the
    // current names; the source file is opened READ and is never rewritten.
    const std::array<std::pair<const char*, const char*>, 7> names{
        {{"CaloTimeStart_ns", "CaloTimeStart"},
         {"CaloTimeBinWidth_ns", "CaloTimeBinWidth"},
         {"CaloDistanceStart_mm", "CaloDistanceStart"},
         {"CaloDistanceBinWidth_mm", "CaloDistanceBinWidth"},
         {"ScintillationDecayTime_ns", "ScintillationDecayTime"},
         {"ScintillationEffectiveVelocity_mm_per_ns", "ScintillationEffectiveVelocity"},
         {"PrimaryCalorimeterEntryTime_ns", "PrimaryCalorimeterEntryTime"}}};
    for (const auto& entry : names) {
        auto* branch = tree.GetBranch(entry.first);
        if (!branch)
            continue;
        Require(!tree.GetBranch(entry.second),
                "ambiguous simulation branches: " + std::string(entry.first) + " and " + entry.second);
        const std::string oldName = entry.first, newName = entry.second;
        const auto title = [&](const char* value) {
            const std::string text = value;
            return text == oldName || text.rfind(oldName + "/", 0) == 0
                       ? newName + text.substr(oldName.size())
                       : text;
        };
        branch->SetTitle(title(branch->GetTitle()).c_str());
        for (auto* object : *branch->GetListOfLeaves()) {
            auto* leaf = static_cast<TLeaf*>(object);
            if (oldName == leaf->GetName()) {
                leaf->SetTitle(title(leaf->GetTitle()).c_str());
                leaf->SetName(entry.second);
            }
        }
        branch->SetName(entry.second);
    }
}
inline void WriteTree(TTree& tree) {
    Require(tree.GetDirectory(), "output tree has no directory");
    TDirectory::TContext context(tree.GetDirectory());
    // Replace the last autosaved header instead of retaining a backup cycle.
    Require(tree.Write("", TObject::kOverwrite) > 0,
            "failed to write ROOT tree: " + std::string(tree.GetName()));
}
inline Json ReadJson(const std::string& path) {
    std::ifstream stream(path);
    Require(bool(stream), "cannot read JSON file: " + path);
    Json value;
    stream >> value;
    return value;
}
inline bool IsSD(const std::string& name) {
    return name.rfind("DREMTScin.", 0) == 0 || name.rfind("DREMTCher.", 0) == 0;
}
inline void SelectEventBranches(TTree& tree, bool keepSD) {
    tree.SetBranchStatus("*", true);
    bool scin = false, cher = false;
    for (auto* branch : *tree.GetListOfBranches()) {
        const std::string name = branch->GetName();
        scin |= name.rfind("DREMTScin.", 0) == 0;
        cher |= name.rfind("DREMTCher.", 0) == 0;
        if (IsSD(name))
            tree.SetBranchStatus(name.c_str(), keepSD);
    }
    Require(!keepSD || (scin && cher), "keep_sd_info requested but input lacks SD collections");
}
inline void CheckPaths(const std::string& input, const std::string& output) {
    Require(std::filesystem::weakly_canonical(input) != std::filesystem::weakly_canonical(output),
            "input and output must be different files");
    Require(!std::filesystem::exists(output) || !std::filesystem::equivalent(input, output),
            "input and output refer to the same file");
}
inline std::vector<double> SumBins(const std::vector<std::vector<double>>& bins) {
    std::vector<double> sums;
    sums.reserve(bins.size());
    for (const auto& fibre : bins)
        sums.push_back(std::accumulate(fibre.begin(), fibre.end(), 0.));
    return sums;
}
} // namespace hidra::pipeline
#endif
