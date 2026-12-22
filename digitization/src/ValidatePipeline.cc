// Read back a processed or digitized ROOT file and check event alignment,
// channel identities and PE totals. When replaying saved PE, compare the inputs
// with the source file. A mismatch stops the pipeline before publication.

#include "PipelineSupport.hh"
#include "RootIO.hh"
#include <set>
#include <memory>
#include <iostream>
#include <TLeaf.h>

namespace {
using namespace hidra::pipeline;
struct CollectionCheck {
    std::vector<int>* towers{nullptr};
    std::vector<int>* fibres{nullptr};
    std::vector<double>* charges{nullptr};
    std::vector<double>* times{nullptr};
    std::vector<Long64_t>* pmt{nullptr};
    std::vector<Long64_t>* totalPE{nullptr};
    std::vector<std::vector<double>>* bins{nullptr};
    std::vector<std::vector<double>>* binTimes{nullptr};
    std::vector<double>* x{nullptr};
    std::vector<double>* y{nullptr};
    std::vector<double>* tot{nullptr};
    ~CollectionCheck() {
        delete towers;
        delete fibres;
        delete charges;
        delete times;
        delete pmt;
        delete totalPE;
        delete bins;
        delete binTimes;
        delete x;
        delete y;
        delete tot;
    }
    bool sipm{false}, digitized{false};
    template <class T> void Bind(TTree& t, const std::string& name, T* address) {
        Require(t.GetBranch(name.c_str()) && t.SetBranchAddress(name.c_str(), address) >= 0,
                "missing/wrong branch " + name);
    }
    void Connect(TTree& t, const std::string& name, bool digi, bool compact = false) {
        sipm = name.find("SiPM") != std::string::npos;
        digitized = digi;
        if (compact) {
            Require(sipm && !digi, "only SiPM distributions belong in compact processed");
            Bind(t, name + ".nDetectedPE", &bins);
            Bind(t, name + ".ToA", &binTimes);
            return;
        }
        Bind(t, name + ".TowerID", &towers);
        if (sipm) {
            Bind(t, name + ".FiberID", &fibres);
            Bind(t, name + ".x", &x);
            Bind(t, name + ".y", &y);
            if (digi) {
                Bind(t, name + ".charge", &charges);
                Bind(t, name + ".nDetectedPE", &totalPE);
                Bind(t, name + ".ToA", &times);
                Bind(t, name + ".ToT", &tot);
            } else {
                Bind(t, name + ".nDetectedPE", &bins);
                Bind(t, name + ".ToA", &binTimes);
            }
        } else {
            Bind(t, name + ".nDetectedPE", &pmt);
            Bind(t, name + ".ToA", &times);
        }
    }
    void Validate(const CollectionCheck* identity = nullptr) const {
        const auto& ids = identity ? *identity : *this;
        Require(ids.towers, "null tower array");
        const auto n = ids.towers->size();
        std::set<std::pair<int, int>> unique;
        if (sipm)
            Require(ids.fibres && ids.x && ids.y && ids.fibres->size() == n && ids.x->size() == n &&
                        ids.y->size() == n,
                    "SiPM vector size mismatch");
        if (sipm && !digitized)
            Require(bins && binTimes && bins->size() == n && binTimes->size() == n,
                    "PE/time outer size mismatch");
        if (sipm && digitized)
            Require(charges && totalPE && times && tot && charges->size() == n && totalPE->size() == n &&
                        times->size() == n && tot->size() == n,
                    "digitized vector size mismatch");
        if (!sipm)
            Require(pmt && times && pmt->size() == n && times->size() == n, "PMT vector size mismatch");
        for (std::size_t i = 0; i < n; ++i) {
            Require(ids.towers->at(i) >= 0 && (!sipm || ids.fibres->at(i) >= 0) &&
                        unique.emplace(ids.towers->at(i), sipm ? ids.fibres->at(i) : -1).second,
                    "invalid/duplicate channel");
            double signal = 0;
            if (sipm)
                Require(std::isfinite(ids.x->at(i)) && std::isfinite(ids.y->at(i)), "nonfinite coordinates");
            if (sipm && !digitized) {
                Require(bins->at(i).size() == binTimes->at(i).size(), "PE/time inner size mismatch");
                for (std::size_t j = 0; j < bins->at(i).size(); ++j) {
                    const double pe = bins->at(i)[j];
                    Require(std::isfinite(pe) && pe >= 0 && std::floor(pe) == pe &&
                                std::isfinite(binTimes->at(i)[j]),
                            "invalid processed PE/time");
                    signal += pe;
                }
                Require(signal > 0, "zero-input SiPM channel");
            } else if (sipm) {
                signal = charges->at(i);
                Require(totalPE->at(i) > 0, "nonpositive input PE");
                Require(std::isfinite(times->at(i)) || std::isnan(times->at(i)), "infinite SiPM time");
                Require(std::isnan(tot->at(i)) || (std::isfinite(tot->at(i)) && tot->at(i) >= 0),
                        "invalid SiPM ToT");
                Require(!std::isnan(times->at(i)) || tot->at(i) == 0, "subthreshold ToT must be zero");
            } else {
                signal = pmt->at(i);
                Require(signal >= 0, "negative PMT count");
            }
            if (!sipm)
                Require(std::isfinite(times->at(i)) || std::isnan(times->at(i)), "infinite PMT time");
            Require(std::isfinite(signal), "nonfinite signal");
        }
    }
};
bool SameTimes(const std::vector<double>& a, const std::vector<double>& b) {
    if (a.size() != b.size())
        return false;
    for (std::size_t i = 0; i < a.size(); ++i)
        if (a[i] != b[i] && !(std::isnan(a[i]) && std::isnan(b[i])))
            return false;
    return true;
}
struct ReadoutCheck {
    TTree* processed{};
    TTree* digi{};
    bool compact{};
    int processedID{}, digitizedID{};
    std::array<CollectionCheck, 4> p, d;
    std::array<Long64_t, 6> totals{};
    std::unique_ptr<Geometry> geometry;
    void Connect(TFile& file, bool final) {
        processed = file.Get<TTree>("processed");
        digi = final ? file.Get<TTree>("digitized") : nullptr;
        Require(final ? digi != nullptr : processed != nullptr, "missing readout trees");
        if (processed) {
            compact = &ProcessedChannelTree(file, *processed) != processed;
            Require(!compact || final, "compact processed requires digitized validation");
            Require(processed->SetBranchAddress("EventID", &processedID) >= 0, "missing processed EventID");
        } else {
            auto* version = file.Get<TParameter<int>>("parameters/PipelineSchemaVersion");
            auto* layout = file.Get<TNamed>("parameters/ProcessedTreeLayout");
            Require(version && version->GetVal() == kDigitizedOnlyVersion && layout &&
                        std::string(layout->GetTitle()) == "none", "missing processed tree");
            compact = true;
        }
        if (digi)
            Require(digi->SetBranchAddress("EventID", &digitizedID) >= 0, "missing digitized EventID");
        // Indices 0 and 1 are SiPM fibres. Indices 2 and 3 are PMT towers.
        const std::array<std::string, 4> names{{"ScinSiPM", "CherSiPM", "ScinPMT", "CherPMT"}};
        for (int c = 0; c < 4; ++c) {
            if (processed && (c < 2 || !compact))
                p[c].Connect(*processed, names[c], false, compact);
            if (digi)
                d[c].Connect(*digi, names[c], true);
        }
        const std::array<std::string, 6> sums{
            {"SiPMScin", "SiPMCher", "PMTScin", "PMTCher", "TotalScin", "TotalCher"}};
        for (int c = 0; c < 6; ++c)
            Require((processed ? processed : digi)->SetBranchAddress(sums[c].c_str(), &totals[c]) >= 0,
                    "missing/wrong event total " + sums[c]);
        if (auto* stored = file.Get<TNamed>("parameters/SimulationMetadata")) {
            const auto metadata = Json::parse(stored->GetTitle());
            if (metadata.contains("geometry"))
                geometry = std::make_unique<Geometry>(Geometry::Load(metadata));
        }
    }
    const CollectionCheck& Channels(int c) const {
        return compact ? d[c] : p[c];
    }
    void Read(Long64_t entry, int eventID) {
        if (processed)
            Require(processed->GetEntry(entry) > 0 && processedID == eventID, "processed EventID mismatch");
        if (digi)
            Require(digi->GetEntry(entry) > 0 && digitizedID == eventID, "digitized EventID mismatch");
        std::array<Long64_t, 4> sums{};
        for (int c = 0; c < 4; ++c) {
            if (digi)
                d[c].Validate();
            if (processed && (c < 2 || !compact))
                p[c].Validate(compact ? &d[c] : nullptr);
            const auto& ids = Channels(c);
            if (geometry) {
                for (std::size_t j = 0; j < ids.towers->size(); ++j) {
                    int tower = ids.towers->at(j);
                    bool sipm = std::find(geometry->sipm.begin(), geometry->sipm.end(), tower) !=
                                geometry->sipm.end();
                    Require(tower >= 0 && tower < geometry->active && sipm == (c < 2),
                            "channel readout disagrees with geometry");
                    if (c < 2)
                        Require(ids.fibres->at(j) < geometry->columns * geometry->rows / 2,
                                "fibre outside geometry");
                }
                if (c >= 2)
                    Require(ids.towers->size() == std::size_t(geometry->active) - geometry->sipm.size(),
                            "missing PMT towers");
            }
            // Use per-fibre totals when the final file omits the individual arrival bins.
            if (c < 2 && !processed) {
                sums[c] = std::accumulate(ids.totalPE->begin(), ids.totalPE->end(), Long64_t{0});
            } else if (c < 2) {
                const auto pe = SumBins(*p[c].bins);
                for (std::size_t j = 0; j < pe.size(); ++j) {
                    sums[c] += static_cast<Long64_t>(pe[j]);
                    if (digi)
                        Require(pe[j] == d[c].totalPE->at(j), "digitized input PE mismatch");
                }
            } else
                sums[c] = std::accumulate(ids.pmt->begin(), ids.pmt->end(), Long64_t{0});
            if (digi && !compact) {
                Require(*p[c].towers == *d[c].towers, "processed/digitized tower mismatch");
                if (c < 2)
                    Require(*p[c].fibres == *d[c].fibres && *p[c].x == *d[c].x && *p[c].y == *d[c].y,
                            "processed/digitized fibre mismatch");
                else
                    Require(*p[c].pmt == *d[c].pmt && SameTimes(*p[c].times, *d[c].times),
                            "PMT values changed");
            }
        }
        // Rebuild each event total from its channels to catch missing or duplicated PE.
        Require(totals == std::array<Long64_t, 6>{{sums[0], sums[1], sums[2], sums[3], sums[0] + sums[2],
                                                   sums[1] + sums[3]}},
                "processed event totals disagree with channel sums");
    }
    void Compare(const ReadoutCheck& reference) const {
        Require(totals == reference.totals, "reference PE totals changed");
        for (int c = 0; c < 4; ++c) {
            const auto& a = Channels(c);
            const auto& b = reference.Channels(c);
            Require(*a.towers == *b.towers, "reference channel towers changed");
            if (c < 2) {
                Require(*a.fibres == *b.fibres && *a.x == *b.x && *a.y == *b.y,
                        "reference channel identity/coordinates changed");
                if (processed) {
                    Require(*p[c].bins == *reference.p[c].bins && *p[c].binTimes == *reference.p[c].binTimes,
                            "reference PE/time distributions changed");
                } else {
                    const auto pe = SumBins(*reference.p[c].bins);
                    Require(std::equal(pe.begin(), pe.end(), d[c].totalPE->begin(), d[c].totalPE->end()),
                            "reference input PE changed");
                }
            } else
                Require(*a.pmt == *b.pmt && SameTimes(*a.times, *b.times), "reference PMT values changed");
        }
    }
    ~ReadoutCheck() {
        if (processed)
            processed->ResetBranchAddresses();
        if (digi)
            digi->ResetBranchAddresses();
    }
};
} // namespace
void ValidatePipeline(const char* filename, const char* stage, Long64_t expected, bool keepSD,
                      const char* reference, bool preservePE) {
    using namespace hidra::pipeline;
    TFile file(filename, "READ");
    Require(!file.IsZombie(), "cannot open pipeline output");
    auto* original = file.Get<TTree>("DREMTubesout");
    auto* processed = file.Get<TTree>("processed");
    auto* digi = file.Get<TTree>("digitized");
    const bool final = std::string(stage) == "digitized";
    Require(original && (final ? digi : processed), "missing pipeline trees");
    const auto n = original->GetEntries();
    Require((!processed || processed->GetEntries() == n) && (!final || digi->GetEntries() == n), "tree entry counts differ");
    bool hasScin = false, hasCher = false;
    for (auto* b : *original->GetListOfBranches()) {
        const std::string name = b->GetName();
        hasScin |= name.rfind("DREMTScin.", 0) == 0;
        hasCher |= name.rfind("DREMTCher.", 0) == 0;
        Require(keepSD || !IsSD(name), "SD data retained without keep_sd_info");
    }
    Require(!keepSD || (hasScin && hasCher), "requested SD data missing");
    std::unique_ptr<TFile> source;
    TTree* sourceTree = nullptr;
    if (reference && *reference) {
        source = std::make_unique<TFile>(reference, "READ");
        sourceTree = source->Get<TTree>("DREMTubesout");
        Require(sourceTree && sourceTree->GetEntries() >= n, "invalid reference event tree");
        NormalizeSimulationBranchNames(*sourceTree);
        const auto selected =
            expected < 0 ? sourceTree->GetEntries() : std::min<Long64_t>(expected, sourceTree->GetEntries());
        Require(n == selected, "unexpected output entry count");
        for (auto* b : *sourceTree->GetListOfBranches()) {
            if (!keepSD && IsSD(b->GetName()))
                continue;
            auto* out = original->GetBranch(b->GetName());
            Require(out && std::string(out->GetTitle()) == b->GetTitle(),
                    "original branch missing/type changed: " + std::string(b->GetName()));
        }
    }
    int eventID = 0;
    Require(original->SetBranchAddress("EventID", &eventID) >= 0, "missing original EventID");
    ReadoutCheck readout;
    readout.Connect(file, final);
    std::unique_ptr<ReadoutCheck> referenceReadout;
    // Postprocessing may intentionally resample SD from an existing final file.
    // Only digitization promises to preserve the reference PE/time inputs.
    if (preservePE && final && source && source->Get<TTree>("processed")) {
        referenceReadout = std::make_unique<ReadoutCheck>();
        referenceReadout->Connect(*source, source->Get<TTree>("digitized") != nullptr);
    }
    for (Long64_t i = 0; i < n; ++i) {
        Require(original->GetEntry(i) > 0, "failed original read");
        if (sourceTree) {
            Require(sourceTree->GetEntry(i) > 0, "failed reference read");
            Require(sourceTree->GetLeaf("EventID")->GetValue() == eventID, "reference EventID mismatch");
        }
        readout.Read(i, eventID);
        if (referenceReadout) {
            referenceReadout->Read(i, eventID);
            readout.Compare(*referenceReadout);
        }
    }
    std::cout << "Validated " << n << " aligned entries in " << filename << std::endl;
    original->ResetBranchAddresses();
}
