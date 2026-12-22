// Reconstruct PE from the calorimeter SD and compare with the independent
// SteppingAction readout. Run with ROOT alone, before sensor digitization.
// root -l -b -q 'analysis/PostProcess.C("DREMTubesout_Run0.root")'

#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TNamed.h>
#include <TRandom3.h>
#include <TTree.h>
#include <TTreeReader.h>
#include <TTreeReaderValue.h>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace hidra_post {
using Json = nlohmann::json;
using std::string;
using std::vector;
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

void Require(bool ok, std::string_view message) {
    if (!ok) throw std::runtime_error("PostProcess: " + string(message));
}

struct Geometry {
    int nx, ny, columns, rows, active;
    double radius, packing;
    bool rotated;
    vector<int> slot;
    vector<bool> sipm;
    size_t sipmChannels;

    explicit Geometry(const Json& g)
        : nx(g.at("n_modules_x")), ny(g.at("n_modules_y")), columns(g.at("fibers_columns")),
          rows(g.at("fibers_rows")), active(g.at("active_modules")), radius(g.at("tube_radius_mm")),
          packing(g.at("packing_factor")), rotated(g.at("rotated_modules")) {
        const auto map = g.at("module_map").get<vector<int>>();
        Require(nx > 0 && ny > 0 && active > 0 && columns > 0 && rows > 0 && rows % 2 == 0 &&
                columns <= std::numeric_limits<int>::max() / rows && radius > 0 && packing > 0 &&
                g.at("module_length_mm").get<double>() > 0 &&
                map.size() == size_t(nx) * ny && size_t(active) <= map.size(), "invalid geometry");
        slot.assign(active, -1);
        for (size_t i = 0; i < map.size(); ++i) {
            const int id = map[i];
            if (id == -1) continue;
            Require(id >= 0 && id < active && slot[id] < 0, "invalid or duplicate tower in module_map");
            slot[id] = i;
        }
        Require(std::find(slot.begin(), slot.end(), -1) == slot.end(), "missing tower in module_map");
        sipm.assign(active, false);
        const auto ids = g.at("sipm_modules").get<vector<int>>();
        for (int id : ids) {
            Require(id >= 0 && id < active && !sipm[id], "invalid or duplicate SiPM tower");
            sipm[id] = true;
        }
        sipmChannels = ids.size() * Fibres();
    }

    int Fibres() const { return columns * rows / 2; }

    // Detector plane in mm, before platform shifts and tilts. Preserve the
    // order of operations used for the staggered fibre rows in the pipeline.
    std::pair<double, double> Position(int tower, int fibre, bool cher) const {
        const int col = fibre / (rows / 2);
        const int row = 2 * (fibre % (rows / 2)) + (cher ? 1 : 0);
        const double pitchX = 2 * radius * columns, pitchY = packing * radius * rows;
        const double width = (2. * columns + 1) * radius;
        const double height = (rows - 1.) * packing * radius + 4 * radius * (packing / 3.);
        const double x = (rotated ? pitchY : pitchX) * ((nx - 1.) / 2 - slot[tower] % nx);
        const double y = (rotated ? pitchX : pitchY) * (slot[tower] / nx - (ny - 1.) / 2);
        const double stagger = cher ? radius : 0.;
        const double margin = radius * (2 * (packing / 3.) - 1.);
        if (rotated) {
            const double localX = width / 2 - radius - 2 * radius * col - stagger;
            const double localY = -height / 2 + radius + packing * radius * row + margin;
            return {x - localY, y + localX};
        }
        return {x + width / 2 - radius - 2 * radius * col - stagger,
                y - height / 2 + radius + packing * radius * row + margin};
    }
};

struct Response {
    double generated, target, length;
    Response(const Json& metadata, const string& yield, const string& attenuation)
        : generated(metadata.at("readout").at(yield)),
          target(metadata.at("signal_helper_defaults").at(yield)),
          length(metadata.at("signal_helper_defaults").at(attenuation)) {
        Require(generated > 0 && target >= 0 && target <= generated && length > 0,
                "invalid " + yield + " or attenuation length (target must not exceed generated yield)");
    }
};

struct Axis {
    double start, width;
    int count;
    void Check() const {
        Require(std::isfinite(start) && std::isfinite(width) && width > 0 &&
                count > 0 && count < std::numeric_limits<int>::max(), "invalid SD binning");
    }
    double Time(int bin) const { return start + (bin - 0.5) * width; }
    double Distance(int bin) const {
        return std::max(0., start + std::clamp(bin - 0.5, 0., double(count)) * width);
    }
};

struct Cells {
    TTreeReaderValue<vector<int>> tower, fibre, arrival, distance, pe;
    Cells(TTreeReader& reader, const string& prefix)
        : tower(reader, (prefix + ".TowerID").c_str()), fibre(reader, (prefix + ".CellID").c_str()),
          arrival(reader, (prefix + ".ArrivalTimeBin").c_str()),
          distance(reader, (prefix + ".DistanceBin").c_str()),
          pe(reader, (prefix + ".nDetectedPE").c_str()) {}
};

struct Signal {
    Long64_t total{}, pmt{}, sipm{};
    vector<int> towers, fibres, pmtTowers;
    vector<double> x, y, pmtTimes;
    vector<Long64_t> pmtCounts;
    vector<vector<double>> counts, times;

    void Book(TTree& tree, const string& type) {
        tree.Branch(("Total" + type).c_str(), &total);
        tree.Branch(("PMT" + type).c_str(), &pmt);
        tree.Branch(("SiPM" + type).c_str(), &sipm);
        tree.Branch((type + "SiPM.nDetectedPE").c_str(), &counts);
        tree.Branch((type + "SiPM.ToA").c_str(), &times);
        tree.Branch((type + "PMT.TowerID").c_str(), &pmtTowers);
        tree.Branch((type + "PMT.nDetectedPE").c_str(), &pmtCounts);
        tree.Branch((type + "PMT.ToA").c_str(), &pmtTimes);
        tree.Branch((type + "SiPM.TowerID").c_str(), &towers);
        tree.Branch((type + "SiPM.FiberID").c_str(), &fibres);
        tree.Branch((type + "SiPM.x").c_str(), &x);
        tree.Branch((type + "SiPM.y").c_str(), &y);
    }
};

Signal Reconstruct(Cells& cells, const Axis& time, const Axis& distance, const Geometry& geometry,
                   const Response& response, bool cher, TRandom3& random) {
    const auto n = cells.pe->size();
    Require(cells.tower->size() == n && cells.fibre->size() == n && cells.arrival->size() == n &&
            cells.distance->size() == n, "inconsistent SD collection sizes");
    using TimeBins = std::map<int, Long64_t>;
    std::map<std::pair<int, int>, TimeBins> fibres;
    vector<TimeBins> towers(geometry.active);
    Signal result;

    // Draw once per stored cell, in input order. Birks quenching and light
    // propagation were already applied by the SD. Merge only after thinning.
    for (size_t i = 0; i < n; ++i) {
        const int tower = (*cells.tower)[i], fibre = (*cells.fibre)[i], pe = (*cells.pe)[i];
        const int t = (*cells.arrival)[i], d = (*cells.distance)[i];
        Require(tower >= 0 && tower < geometry.active && fibre >= 0 && fibre < geometry.Fibres(),
                "invalid SD tower or fibre");
        Require(t >= 0 && t <= time.count + 1 && d >= 0 && d <= distance.count + 1 && pe > 0,
                "invalid SD bin or PE count");
        const double p = (response.target / response.generated) * std::exp(-distance.Distance(d) / response.length);
        const int kept = p == 1. ? pe : p == 0. ? 0 : random.Binomial(pe, p);
        if (!kept) continue;
        if (geometry.sipm[tower]) {
            fibres[{tower, fibre}][t] += kept;
            result.sipm += kept;
        } else {
            towers[tower][t] += kept;
            result.pmt += kept;
        }
    }

    for (const auto& [channel, bins] : fibres) {
        const auto [tower, fibre] = channel;
        const auto [x, y] = geometry.Position(tower, fibre, cher);
        result.towers.push_back(tower);
        result.fibres.push_back(fibre);
        result.x.push_back(x);
        result.y.push_back(y);
        result.counts.emplace_back();
        result.times.emplace_back();
        for (const auto& [bin, pe] : bins) {
            result.counts.back().push_back(pe);
            result.times.back().push_back(time.Time(bin));
        }
    }
    // With a 1 PE threshold the first occupied bin is the crossing time.
    for (int tower = 0; tower < geometry.active; ++tower) {
        if (geometry.sipm[tower]) continue;
        const auto& bins = towers[tower];
        Long64_t total = 0;
        for (const auto& bin : bins) total += bin.second;
        result.pmtTowers.push_back(tower);
        result.pmtCounts.push_back(total);
        result.pmtTimes.push_back(bins.empty() ? missing : time.Time(bins.begin()->first));
    }
    result.total = result.pmt + result.sipm;
    return result;
}

struct Comparison {
    string name;
    double step{}, sd{};
    double low{std::numeric_limits<double>::max()}, high{}, maxDiff{};

    void Book(TTree& tree, const string& label) {
        name = label;
        tree.Branch(("Step" + name).c_str(), &step);
        tree.Branch(("SD" + name).c_str(), &sd);
    }

    void Set(double legacy, double reconstructed) {
        step = legacy;
        sd = reconstructed;
        low = std::min({low, step, sd});
        high = std::max({high, step, sd});
        maxDiff = std::max(maxDiff, std::abs(sd - step));
    }

    void Plot(TTree& tree) {
        const double margin = std::max(0.5, (high - low) * 0.05);
        const double lo = low - margin, hi = high + margin;
        const int bins = int(std::min(100., hi - lo));
        const double extent = maxDiff + 0.5;
        TH1D legacy((name + "_step").c_str(), (name + ";Photoelectrons;Events").c_str(), bins, lo, hi);
        TH1D reco((name + "_sd").c_str(), (name + ";Photoelectrons;Events").c_str(), bins, lo, hi);
        TH1D residual((name + "_residual").c_str(), (name + ";SD - SteppingAction [PE];Events").c_str(),
                      int(std::min(101., 2 * extent)), -extent, extent);
        TH2D correlation((name + "_correlation").c_str(), (name + ";SteppingAction [PE];SD [PE]").c_str(),
                         bins, lo, hi, bins, lo, hi);
        const auto n = tree.GetEntries();
        for (Long64_t i = 0; i < n; ++i) {
            Require(tree.GetEntry(i) > 0, "cannot read comparison entry");
            legacy.Fill(step);
            reco.Fill(sd);
            correlation.Fill(step, sd);
            residual.Fill(sd - step);
        }

        // ROOT's RMS uses N. For paired SEM use sample SD / sqrt(N).
        const double sem = n > 1 ? residual.GetRMS() / std::sqrt(n - 1.) : missing;
        const double shift = legacy.GetMean() > 0 ? 100 * residual.GetMean() / legacy.GetMean() : missing;
        std::printf("%-10s %10.3f %10.3f %10.3f %10.3f %+10.3f %10.3f %+9.3f\n", name.c_str(),
                    legacy.GetMean(), legacy.GetRMS(), reco.GetMean(), reco.GetRMS(),
                    residual.GetMean(), sem, shift);

        for (TH1* h : std::array<TH1*, 4>{&legacy, &reco, &residual, &correlation})
            h->SetStats(false);
        legacy.SetLineColor(kBlue + 1);
        reco.SetLineColor(kOrange + 7);
        legacy.SetLineWidth(2);
        reco.SetLineWidth(2);
        legacy.SetMinimum(0.);
        legacy.SetMaximum(1.25 * std::max(legacy.GetMaximum(), reco.GetMaximum()));
        TCanvas canvas((name + "_overlay").c_str(), name.c_str(), 800, 550);
        legacy.Draw("hist");
        reco.Draw("hist same");
        TLegend legend(0.63, 0.75, 0.89, 0.89);
        legend.AddEntry(&legacy, "SteppingAction", "l");
        legend.AddEntry(&reco, "Sensitive detector", "l");
        legend.Draw();
        Require(canvas.Write() > 0 && legacy.Write() > 0 && reco.Write() > 0 &&
                residual.Write() > 0 && correlation.Write() > 0, "cannot write plots");
    }
};

double Sum(const vector<double>& values, size_t expected) {
    Require(values.size() == expected, "SteppingAction vector size disagrees with geometry");
    double total = 0;
    for (double pe : values) {
        Require(std::isfinite(pe) && pe >= 0 && std::floor(pe) == pe, "invalid SteppingAction PE count");
        total += pe;
    }
    return total;
}

void Process(TTree& source, TFile& file, const Geometry& geometry, const Response& scin,
             const Response& cher, unsigned seed) {
    TTreeReader reader(&source);
    TTreeReaderValue<int> id(reader, "EventID"), nt(reader, "CaloTimeNBins"), nd(reader, "CaloDistanceNBins");
    TTreeReaderValue<double> t0(reader, "CaloTimeStart"), dt(reader, "CaloTimeBinWidth"),
                             d0(reader, "CaloDistanceStart"), dd(reader, "CaloDistanceBinWidth");
    Cells s(reader, "DREMTScin"), c(reader, "DREMTCher");
    TTreeReaderValue<vector<double>> sipmS(reader, "VectorSignals"), sipmC(reader, "VectorSignalsCher"),
                                     pmtS(reader, "VecSPMT"), pmtC(reader, "VecCPMT");

    TRandom3 random(seed);
    int eventID;
    Signal lightS, lightC;
    std::array<Comparison, 6> pairs;
    file.cd();
    TTree processed("processed", "Detected photoelectrons before sensor response");
    TTree comparison("comparison", "SteppingAction and SD photoelectrons for the same shower");
    processed.Branch("EventID", &eventID);
    processed.SetAutoFlush(100);
    lightS.Book(processed, "Scin");
    lightC.Book(processed, "Cher");
    Require(processed.GetNbranches() == 25, "missing processed branches (check ROOT vector dictionaries)");
    comparison.Branch("EventID", &eventID);
    const string labels[] = {"SiPMScin", "PMTScin", "TotalScin", "SiPMCher", "PMTCher", "TotalCher"};
    for (size_t i = 0; i < pairs.size(); ++i) pairs[i].Book(comparison, labels[i]);

    while (reader.Next()) {
        eventID = *id;
        const Axis time{*t0, *dt, *nt}, distance{*d0, *dd, *nd};
        time.Check();
        distance.Check();
        lightS = Reconstruct(s, time, distance, geometry, scin, false, random);
        lightC = Reconstruct(c, time, distance, geometry, cher, true, random);
        pairs[0].Set(Sum(*sipmS, geometry.sipmChannels), lightS.sipm);
        pairs[1].Set(Sum(*pmtS, geometry.active), lightS.pmt);
        pairs[2].Set(pairs[0].step + pairs[1].step, lightS.total);
        pairs[3].Set(Sum(*sipmC, geometry.sipmChannels), lightC.sipm);
        pairs[4].Set(Sum(*pmtC, geometry.active), lightC.pmt);
        pairs[5].Set(pairs[3].step + pairs[4].step, lightC.total);
        Require(processed.Fill() >= 0 && comparison.Fill() >= 0, "cannot write event");
    }
    Require(processed.GetEntries() == source.GetEntries(), "failed to read simulation input");
    Require(processed.Write() > 0 && comparison.Write() > 0, "failed to write output trees");
    Require(file.mkdir("plots") && file.cd("plots"), "cannot create plots directory");
    std::cout << source.GetEntries() << " paired events, counts in PE. Delta = SD - Step\n"
              << "Signal      Step mean   Step RMS    SD mean     SD RMS      Delta  Delta SEM   Shift %\n";
    for (auto& pair : pairs) pair.Plot(comparison);
}
} // namespace hidra_post

void PostProcess(const char* input, const char* output = "", unsigned seed = 12345) {
    using namespace hidra_post;
    namespace fs = std::filesystem;
    Require(seed != 0, "choose a nonzero seed for reproducibility");
    const fs::path path(input);
    const auto sidecar = fs::path(path).replace_extension(".metadata.json");
    std::ifstream stream(sidecar);
    Require(bool(stream), "cannot open " + sidecar.string());
    const Json metadata = Json::parse(stream);
    const Geometry geometry(metadata.at("geometry"));
    const Response scin(metadata, "scin_pe_per_MeV", "scin_attenuation_length_mm");
    const Response cher(metadata, "cher_pe_per_photon", "cher_attenuation_length_mm");
    const Json response = {
        {"scintillation", {{"pe_per_MeV", scin.target}, {"attenuation_enabled", true},
                           {"attenuation_length_mm", scin.length}}},
        {"cherenkov", {{"pe_per_photon", cher.target}, {"attenuation_enabled", true},
                       {"attenuation_length_mm", cher.length}}}};
    const Json settings = {{"seed", seed}, {"pmt_threshold_pe", 1}, {"pmt", response}, {"sipm", response}};

    TDirectory::TContext context;
    TFile source(input, "READ");
    auto* tree = source.Get<TTree>("DREMTubesout");
    Require(tree && tree->GetEntries() > 0, "missing or empty DREMTubesout tree");
    string stem = path.stem().string();
    if (stem.find("DREMTubesout_") == 0) stem.erase(0, string("DREMTubesout_").size());
    const string destination = *output ? output : "processed_" + stem + ".root";
    TFile file(destination.c_str(), "CREATE");
    Require(!file.IsZombie(), "cannot create " + destination + " (choose an unused filename)");
    try {
        Process(*tree, file, geometry, scin, cher, seed);
        Require(file.mkdir("parameters") && file.cd("parameters"), "cannot create parameters directory");
        Require(TNamed("SimulationMetadata", metadata.dump().c_str()).Write() > 0 &&
                TNamed("PostProcessConfiguration", settings.dump().c_str()).Write() > 0,
                "cannot write parameters");
        file.Close();
        Require(!file.TestBit(TFile::kWriteError), "output write failed");
    } catch (...) {
        file.Close();
        fs::remove(destination);
        throw;
    }
    std::cout << "Wrote " << destination << std::endl;
}
