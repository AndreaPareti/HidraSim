// Compare legacy signals and processed PE for the same events and modules.
// Compute expected counts independently from the stored Geant4 bins.
// Write ROOT histograms and plots and return numerical results to the Python driver.

#include "include/PipelineSupport.hh"
#include <TCanvas.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TStyle.h>
#include <TPad.h>
#include <TText.h>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <set>
#include <sstream>

namespace hidra::cross_validation {
using namespace hidra::pipeline;
constexpr double kCI95 = 1.959963984540054;
const std::array<std::string, 2> kSignals{{"scintillation", "cherenkov"}};
inline Json Number(double x) { return std::isfinite(x) ? Json(x) : Json(nullptr); }
inline double Undefined() { return std::numeric_limits<double>::quiet_NaN(); }

template<class T> void Bind(TTree& tree, const std::string& name, T* address) {
    tree.SetBranchStatus(name.c_str(), true);
    Require(tree.GetBranch(name.c_str()) && tree.SetBranchAddress(name.c_str(), address) >= 0,
            "missing/wrong branch: " + name);
}
template<class T> struct Vector {
    std::vector<T>* value{nullptr};
    Vector(TTree& tree, const std::string& name) { Bind(tree, name, &value); }
    ~Vector() { delete value; }
    Vector(const Vector&) = delete;
    const std::vector<T>& Get() const { Require(value, "null input vector"); return *value; }
};
struct Legacy {
    Vector<double> scin, cher, pmtS, pmtC;
    Legacy(TTree& tree): scin(tree,"VectorSignals"), cher(tree,"VectorSignalsCher"),
                        pmtS(tree,"VecSPMT"), pmtC(tree,"VecCPMT") {}
    std::vector<double> Modules(int signal, const Geometry& geometry) const {
        const auto& sipm = signal == 0 ? scin.Get() : cher.Get();
        const auto& pmt = signal == 0 ? pmtS.Get() : pmtC.Get();
        const auto fibres = geometry.columns * geometry.rows / 2;
        Require(pmt.size() == std::size_t(geometry.active) && sipm.size() == geometry.sipm.size()*fibres,
                "legacy readout dimensions disagree with metadata geometry");
        for (const auto* values : {&sipm, &pmt})
            for (double value : *values) Require(std::isfinite(value) && value >= 0 && std::floor(value) == value,
                                                "invalid legacy PE count");
        auto modules = pmt;
        for (std::size_t index = 0; index < geometry.sipm.size(); ++index) {
            const int tower = geometry.sipm[index]; // Order is the legacy flattened-vector order.
            Require(pmt[tower] == 0., "legacy PMT signal in a SiPM module");
            modules[tower] = std::accumulate(sipm.begin()+index*fibres, sipm.begin()+(index+1)*fibres, 0.);
        }
        return modules;
    }
};
struct Boundary {
    std::array<Long64_t,4> cells{};
    std::array<double,4> pe{};
    double edgeLow{}, edgeHigh{}, variance{};
    void Add(const Boundary& other) {
        for (int i=0;i<4;++i) {cells[i]+=other.cells[i];pe[i]+=other.pe[i];}
        variance+=other.variance;
        edgeLow+=other.edgeLow;edgeHigh+=other.edgeHigh;
    }
    Json Report() const {
        Json result;
        const std::array<std::string,4> keys{{"distance_underflow","distance_overflow","arrival_underflow","arrival_overflow"}};
        for (int i=0;i<4;++i) result[keys[i]]={{"cells",cells[i]},{"expected",pe[i]}};
        result["regular_bin_edge_variation"]={{"lower_expected",edgeLow},{"upper_expected",edgeHigh}};
        return result;
    }
};
struct StoredPE {
    Vector<int> towers, fibres, distances, times;
    Vector<int> signals;
    StoredPE(TTree& tree,const std::string& prefix): towers(tree,prefix+".TowerID"),fibres(tree,prefix+".CellID"),
        distances(tree,prefix+".DistanceBin"),times(tree,prefix+".ArrivalTimeBin"),signals(tree,prefix+".nDetectedPE") {}
    std::vector<double> Expected(const Geometry& geometry, double start, double width, int bins, int timeBins,
                                 double thinning, double length, std::vector<Boundary>& boundary) const {
        const auto& values=signals.Get();
        Require(towers.Get().size()==values.size() && fibres.Get().size()==values.size() &&
                distances.Get().size()==values.size() && times.Get().size()==values.size(), "SD vector size mismatch");
        std::vector<double> expected(geometry.active,0.);
        for (std::size_t i=0;i<values.size();++i) {
            const int tower=towers.Get()[i], fibre=fibres.Get()[i], bin=distances.Get()[i], time=times.Get()[i];
            const int value=values[i];
            Require(tower>=0 && tower<geometry.active && fibre>=0 && fibre<geometry.columns*geometry.rows/2,
                    "invalid SD module/fibre identity");
            Require(bin>=0 && bin<=bins+1 && time>=0 && time<=timeBins+1 && value>0,
                    "invalid SD signal or bin index");
            // Independent calculation from the documented bin convention, with
            // physical range edges representing under/overflow cells.
            const double low=std::max(0.,start+(bin-1)*width), high=std::max(0.,start+bin*width);
            const double distance=bin==0 ? std::max(0.,start) : bin==bins+1 ? std::max(0.,start+bins*width) :
                                  std::max(0.,start+(bin-.5)*width);
            const double survival=thinning*std::exp(-distance/length);
            const double mu=value*survival;
            Require(std::isfinite(mu), "nonfinite SD expectation");
            expected[tower]+=mu;
            auto& counters=boundary[tower];
            // For a fixed stored count N, the surviving count has variance N p (1 - p).
            counters.variance+=mu*(1.-survival);
            const std::array<bool,4> flow{{bin==0,bin==bins+1,time==0,time==timeBins+1}};
            for(int j=0;j<4;++j) if(flow[j]) {++counters.cells[j];counters.pe[j]+=mu;}
            // This is a bin-centre sensitivity calculation, not a bound on the
            // difference between SD and legacy production-point conventions.
            counters.edgeLow+=bin>0 && bin<=bins ? value*thinning*std::exp(-high/length) : mu;
            counters.edgeHigh+=bin>0 && bin<=bins ? value*thinning*std::exp(-low/length) : mu;
        }
        return expected;
    }
};
struct Processed {
    Vector<int> sipmTowers, fibres, pmtTowers;
    Vector<std::vector<double>> bins;
    Vector<Long64_t> pmt;
    Long64_t total{}, sipmTotal{}, pmtTotal{};
    Processed(TTree& tree,const std::string& prefix): sipmTowers(tree,prefix+"SiPM.TowerID"),
        fibres(tree,prefix+"SiPM.FiberID"),pmtTowers(tree,prefix+"PMT.TowerID"),
        bins(tree,prefix+"SiPM.nDetectedPE"),pmt(tree,prefix+"PMT.nDetectedPE") {
        Bind(tree,"Total"+prefix,&total);Bind(tree,"SiPM"+prefix,&sipmTotal);Bind(tree,"PMT"+prefix,&pmtTotal);
    }
    std::vector<double> Modules(const Geometry& geometry) const {
        const std::set<int> sipmIDs(geometry.sipm.begin(),geometry.sipm.end());
        const auto& towers=sipmTowers.Get();
        Require(towers.size()==fibres.Get().size() && towers.size()==bins.Get().size() &&
                pmtTowers.Get().size()==pmt.Get().size(), "processed vector size mismatch");
        std::set<std::pair<int,int>> identities;
        std::vector<double> modules(geometry.active,0.);
        double sumSiPM=0.,sumPMT=0.;
        for(std::size_t i=0;i<towers.size();++i) {
            const int tower=towers[i],fibre=fibres.Get()[i];
            Require(sipmIDs.count(tower) && fibre>=0 && fibre<geometry.columns*geometry.rows/2 &&
                    identities.emplace(tower,fibre).second, "wrong/duplicate processed SiPM identity");
            for(double value:bins.Get()[i]) {
                Require(value>0 && std::floor(value)==value,"invalid processed PE count");
                modules[tower]+=value;sumSiPM+=value;
            }
        }
        std::set<int> seenPMT;
        for(std::size_t i=0;i<pmt.Get().size();++i) {
            const int tower=pmtTowers.Get()[i];
            Require(tower>=0 && tower<geometry.active && !sipmIDs.count(tower) && seenPMT.insert(tower).second,
                    "wrong/duplicate processed PMT identity");
            Require(pmt.Get()[i]>=0,"negative processed PMT signal");
            modules[tower]+=pmt.Get()[i];sumPMT+=pmt.Get()[i];
        }
        Require(seenPMT.size()+sipmIDs.size()==std::size_t(geometry.active), "processed PMT modules missing");
        Require(sumSiPM==sipmTotal && sumPMT==pmtTotal && sumSiPM+sumPMT==total,
                "processed channel/module/event PE conservation failed");
        return modules;
    }
};
struct Samples {
    std::vector<double> legacy, processed, expected;
    Boundary boundary;
    void Add(double l,double p,double e) {legacy.push_back(l);processed.push_back(p);expected.push_back(e);}
    static Json Stats(const std::vector<double>& values) {
        const double n=values.size();
        const double sum=std::accumulate(values.begin(),values.end(),0.);
        const double mean=n ? sum/n : Undefined();
        double m2=0.;for(double v:values)m2+=(v-mean)*(v-mean);
        return {{"total",sum},{"mean",Number(mean)},{"rms",Number(n ? std::sqrt(m2/n) : Undefined())},
                {"mean_sem",Number(n>1 ? std::sqrt(m2/(n*(n-1))) : Undefined())}};
    }
    static Json Comparison(const std::vector<double>& a,const std::vector<double>& b) {
        const double n=a.size(), sa=std::accumulate(a.begin(),a.end(),0.), sb=std::accumulate(b.begin(),b.end(),0.);
        const double ma=n ? sa/n : Undefined(), mb=n ? sb/n : Undefined(), difference=ma-mb;
        const double ratio=sb>0 ? sa/sb : Undefined();
        double dd=0., rr=0., aa=0.,bb=0.,ab=0.;
        for(std::size_t i=0;i<a.size();++i) {
            dd+=std::pow(a[i]-b[i]-difference,2);
            if(sb>0)rr+=std::pow(a[i]-ratio*b[i],2);
            aa+=std::pow(a[i]-ma,2);bb+=std::pow(b[i]-mb,2);ab+=(a[i]-ma)*(b[i]-mb);
        }
        const double sem=n>1 ? std::sqrt(dd/(n*(n-1))) : Undefined();
        // Paired delta method: Var(mean A - r mean B) / mean(B)^2.
        // Do not assign zero uncertainty to an unobserved positive-count tail.
        const double ratioSEM=n>1 && sa>0 && sb>0 ? std::sqrt(rr/(n*(n-1)))/mb : Undefined();
        Json differenceCI=nullptr,ratioCI=nullptr,excludesZero=nullptr;
        if(std::isfinite(sem)) {
            differenceCI=Json::array({difference-kCI95*sem,difference+kCI95*sem});
            excludesZero=std::abs(difference)>kCI95*sem;
        }
        if(std::isfinite(ratioSEM))ratioCI=Json::array({ratio-kCI95*ratioSEM,ratio+kCI95*ratioSEM});
        return {{"mean_difference",Number(difference)},{"difference_sem",Number(sem)},
                {"difference_ci95",differenceCI},{"zero_outside_pointwise_ci95",excludesZero},
                {"ratio",Number(ratio)},{"ratio_sem",Number(ratioSEM)},{"ratio_ci95",ratioCI},
                {"correlation",Number(aa>0 && bb>0 ? ab/std::sqrt(aa*bb) : Undefined())}};
    }
    Json Report() const {
        const double expectedTotal=std::accumulate(expected.begin(),expected.end(),0.);
        const double legacyTotal=std::accumulate(legacy.begin(),legacy.end(),0.);
        const double processedTotal=std::accumulate(processed.begin(),processed.end(),0.);
        Long64_t illuminated=0;
        for(std::size_t i=0;i<legacy.size();++i)if(legacy[i]>0 || processed[i]>0 || expected[i]>0)++illuminated;
        return {{"events",legacy.size()},{"illuminated_events",illuminated},
                {"status",!illuminated ? "no_signal" : legacy.size()<2 ? "insufficient_statistics" :
                           legacyTotal==0 ? "zero_legacy_signal" : processedTotal==0 ? "zero_processed_signal" : "measured"},
                {"legacy",Stats(legacy)},{"processed",Stats(processed)},{"sd_expectation",Stats(expected)},
                {"processed_vs_legacy",Comparison(processed,legacy)},
                {"expectation_vs_legacy",Comparison(expected,legacy)},
                {"processed_vs_expectation",Comparison(processed,expected)},
                {"binomial_variance",boundary.variance},
                {"processed_binomial_pull",Number(boundary.variance>0 ?
                    (processedTotal-expectedTotal)/std::sqrt(boundary.variance) : Undefined())},
                {"binning",boundary.Report()}};
    }
};

inline double Maximum(const Samples& sample) {
    double maximum=1.;
    for(auto* v:{&sample.legacy,&sample.processed,&sample.expected})
        for(double x:*v)maximum=std::max(maximum,x*1.05+1.);
    return maximum;
}
struct Histograms {
    TH1D legacy,processed,expected,residual;
    TH2D correlation;
    Histograms(const Samples& sample):
        legacy("legacy","Legacy;Module signal (PE);Events",80,0.,Maximum(sample)),
        processed("processed","Postprocessed;Module signal (PE);Events",80,0.,Maximum(sample)),
        expected("sd_expectation","SD expectation;Module signal (PE);Events",80,0.,Maximum(sample)),
        residual("difference","Paired difference;Processed - legacy (PE);Events",100,-Maximum(sample),Maximum(sample)),
        correlation("correlation","Paired response;Legacy (PE);Processed (PE)",60,0.,Maximum(sample),60,0.,Maximum(sample)) {
        for(auto* h:{&legacy,&processed,&expected,&residual})h->SetDirectory(nullptr);
        correlation.SetDirectory(nullptr);
        for(std::size_t i=0;i<sample.legacy.size();++i) {
            legacy.Fill(sample.legacy[i]);processed.Fill(sample.processed[i]);expected.Fill(sample.expected[i]);
            residual.Fill(sample.processed[i]-sample.legacy[i]);correlation.Fill(sample.legacy[i],sample.processed[i]);
        }
        legacy.SetLineColor(kBlack);processed.SetLineColor(kBlue+1);expected.SetLineColor(kGreen+2);
        expected.SetLineStyle(2);
        for(auto* h:{&legacy,&processed,&expected})h->SetLineWidth(2);
    }
    void Write(TDirectory& directory) {
        TDirectory::TContext context(&directory);
        for(auto* h:{&legacy,&processed,&expected,&residual})Require(h->Write()>0,"histogram write failed");
        Require(correlation.Write()>0,"correlation write failed");
    }
    void Draw(const std::string& title) {
        legacy.SetTitle(title.c_str());
        legacy.SetMaximum(1.25*std::max({1.,legacy.GetMaximum(),processed.GetMaximum(),expected.GetMaximum()}));
        legacy.DrawCopy("HIST");processed.DrawCopy("HIST SAME");expected.DrawCopy("HIST SAME");
        TLegend legend(.56,.69,.89,.89);legend.SetBorderSize(0);legend.SetFillStyle(0);
        legend.AddEntry(&legacy,"Legacy","l");legend.AddEntry(&processed,"Postprocessed","l");
        legend.AddEntry(&expected,"SD expectation","l");legend.DrawClone();
    }
};

inline void ModulePanel(const Json& modules, int signal, int panel, int active) {
    const auto& key=kSignals[signal];
    std::array<TGraphErrors,4> graphs;
    graphs[0].SetLineColor(kBlack);graphs[0].SetMarkerColor(kBlack);graphs[0].SetMarkerStyle(24);
    graphs[1].SetLineColor(kGreen+2);graphs[1].SetMarkerColor(kGreen+2);graphs[1].SetMarkerStyle(25);
    graphs[2].SetLineColor(kBlue+1);graphs[2].SetMarkerColor(kBlue+1);graphs[2].SetMarkerStyle(20);
    graphs[3].SetLineColor(kOrange+7);graphs[3].SetMarkerColor(kOrange+7);graphs[3].SetMarkerStyle(22);
    double top=1.,bottom=0.;
    if(panel==1){bottom=.5;top=1.5;}
    for(const auto& module:modules) {
        const int id=module.at("module_id");const auto& values=module.at(key);
        for(int series=0;series<3;++series) {
            Json value=nullptr,error=nullptr;
            if(panel==1) {
                if(series==0)continue;
                const auto& comparison=values.at(series==1 ? "expectation_vs_legacy" : "processed_vs_legacy");
                value=comparison.at("ratio");error=comparison.at("ratio_sem");
            } else {
                const auto& stats=values.at(series==0 ? "legacy" : series==1 ? "sd_expectation" : "processed");
                value=stats.at(panel==0 ? "mean" : "rms");
                if(panel==0)error=stats.at("mean_sem");
            }
            if(value.is_null())continue;
            const double y=value.get<double>(),dy=error.is_null() ? 0. : error.get<double>()*(panel==1 ? kCI95 : 1.);
            auto& graph=graphs[series==2 && module.at("readout")=="SiPM" ? 3 : series];
            const int p=graph.GetN();graph.SetPoint(p,id,y);graph.SetPointError(p,0.,dy);
            top=std::max(top,y+dy);if(panel==1)bottom=std::min(bottom,y-dy);
        }
    }
    const std::string quantity=panel==0 ? "Mean response;Module ID;Mean signal (PE), SEM" :
                               panel==1 ? "Response ratio;Module ID;Ratio to legacy, pointwise 95% CI" :
                                          "Response width;Module ID;RMS (PE)";
    const auto title=(signal==0 ? "Scintillation: " : "Cherenkov: ")+quantity;
    if(panel==1) {const double span=std::max(.1,top-bottom);bottom-=.12*span;top+=.35*span;}
    else top*=1.35;
    gPad->DrawFrame(-.5,bottom,active-.5,top,title.c_str());
    if(panel==1){TLine line(-.5,1.,active-.5,1.);line.SetLineStyle(2);line.DrawClone();}
    for(auto& graph:graphs)if(graph.GetN())graph.DrawClone("P SAME");
    TLegend legend(.12,.77,.89,.91);legend.SetNColumns(2);legend.SetBorderSize(0);legend.SetFillStyle(0);
    if(panel!=1)legend.AddEntry(&graphs[0],"Legacy","p");
    legend.AddEntry(&graphs[1],panel==1 ? "SD expectation / legacy" : "SD expectation","p");
    legend.AddEntry(&graphs[2],panel==1 ? "Processed / legacy, PMT" : "Processed, PMT","p");
    legend.AddEntry(&graphs[3],panel==1 ? "Processed / legacy, SiPM" : "Processed, SiPM","p");
    legend.DrawClone();
}
} // namespace hidra::cross_validation

void CheckCrossValidationInput(const char* path) {
    using namespace hidra::pipeline;
    TFile file(path,"READ");Require(!file.IsZombie(),"cannot open source ROOT file");
    auto* tree=file.Get<TTree>("DREMTubesout");Require(tree,"missing DREMTubesout");
    NormalizeSimulationBranchNames(*tree);
    for(const auto* name:{"EventID","VectorSignals","VectorSignalsCher","VecSPMT","VecCPMT",
                        "CaloDistanceStart","CaloDistanceBinWidth","CaloDistanceNBins","CaloTimeNBins"})
        Require(tree->GetBranch(name),std::string("missing required branch: ")+name);
    for(const auto* prefix:{"DREMTScin","DREMTCher"})
        for(const auto* field:{"TowerID","CellID","DistanceBin","ArrivalTimeBin","nDetectedPE"})
            Require(tree->GetBranch((std::string(prefix)+"."+field).c_str()),
                    "comparison requires the unattenuated SD PE collections");
}

hidra::pipeline::Json CrossValidateAttenuation(const char* sourcePath,const char* processedPath,const char* recordPath,
                                              const char* rootPath,const char* pdfPath,const char* pngPath) {
    using namespace hidra::cross_validation;
    const auto record=ReadJson(recordPath);
    const auto& metadata=record.at("simulation");
    const auto geometry=Geometry::Load(metadata);
    const auto& defaults=metadata.at("signal_helper_defaults");
    const std::array<double,2> lengths{{defaults.at("scin_attenuation_length_mm"),defaults.at("cher_attenuation_length_mm")}};
    for(double length:lengths)Require(std::isfinite(length)&&length>0,"invalid recorded attenuation length");
    CheckCrossValidationInput(sourcePath);
    CheckPaths(sourcePath,rootPath);CheckPaths(processedPath,rootPath);
    TFile input(sourcePath,"READ"),processedFile(processedPath,"READ");
    Require(!processedFile.IsZombie(),"cannot open matched processed file");
    auto* raw=input.Get<TTree>("DREMTubesout");auto* processed=processedFile.Get<TTree>("processed");
    auto* copied=processedFile.Get<TTree>("DREMTubesout");Require(processed&&copied,"missing processed trees");
    NormalizeSimulationBranchNames(*raw);
    auto* configuration=processedFile.Get<TNamed>("parameters/PostProcessConfiguration");
    auto* storedMetadata=processedFile.Get<TNamed>("parameters/SimulationMetadata");
    Require(configuration&&storedMetadata,"missing postprocessing provenance");
    const auto settings=Json::parse(configuration->GetTitle());
    Require(Json::parse(storedMetadata->GetTitle())==metadata,"processed simulation metadata changed");
    const auto& reference = record.at("postprocessing").at("settings");
    const double kYieldS = reference.at("scin_pe_per_MeV");
    const double kYieldC = reference.at("cher_pe_per_photon");
    for (const auto* readout : {"pmt", "sipm"}) {
        const auto& scin = settings.at(readout).at("scintillation");
        const auto& cher = settings.at(readout).at("cherenkov");
        Require(scin.at("attenuation_enabled").get<bool>() && cher.at("attenuation_enabled").get<bool>() &&
                scin.at("attenuation_length_mm") == lengths[0] && cher.at("attenuation_length_mm") == lengths[1] &&
                scin.at("pe_per_MeV") == kYieldS && cher.at("pe_per_photon") == kYieldC,
                "processed attenuation/yields do not match the legacy cross-validation settings");
    }
    const Long64_t requested=record.at("postprocessing").at("settings").at("events");
    auto n=requested<0 ? raw->GetEntries() : std::min(requested,raw->GetEntries());
    Require(processed->GetEntries()==n && copied->GetEntries()==n,"entry counts differ");
    for(auto* tree:{raw,processed,copied})tree->SetBranchStatus("*",false);
    int event=0,processedID=0,copiedID=0,timeBins=0,distanceBins=0;
    double distanceStart=0.,distanceWidth=0.;
    Bind(*raw,"EventID",&event);Bind(*processed,"EventID",&processedID);Bind(*copied,"EventID",&copiedID);
    Bind(*raw,"CaloDistanceStart",&distanceStart);Bind(*raw,"CaloDistanceBinWidth",&distanceWidth);
    Bind(*raw,"CaloDistanceNBins",&distanceBins);Bind(*raw,"CaloTimeNBins",&timeBins);
    Legacy legacy(*raw),copiedLegacy(*copied);
    StoredPE scin(*raw,"DREMTScin"), cher(*raw,"DREMTCher");
    // Match the legacy light yield before comparing responses at the legacy attenuation lengths.
    const double thinningS=kYieldS/GenerationYield(metadata,"scin_pe_per_MeV");
    const double thinningC=kYieldC/GenerationYield(metadata,"cher_pe_per_photon");
    Processed processedS(*processed,"Scin"),processedC(*processed,"Cher");
    std::array<std::vector<Samples>,2> samples{{std::vector<Samples>(geometry.active+1),std::vector<Samples>(geometry.active+1)}};
    TFile output(rootPath,"RECREATE");Require(!output.IsZombie(),"cannot create comparison ROOT file");
    TTree events("module_events","Entry-aligned module PE totals; vector index is physical module ID");
    events.Branch("EventID",&event);
    std::array<std::vector<double>,2> legacyValues,processedValues,expectedValues;
    for(int s=0;s<2;++s) {
        const auto name=s==0 ? std::string("Scin") : std::string("Cher");
        events.Branch((name+".legacy").c_str(),&legacyValues[s]);
        events.Branch((name+".processed").c_str(),&processedValues[s]);
        events.Branch((name+".expected").c_str(),&expectedValues[s]);
    }
    for(Long64_t entry=0;entry<n;++entry) {
        Require(raw->GetEntry(entry)>0 && processed->GetEntry(entry)>0 && copied->GetEntry(entry)>0,"failed comparison entry read");
        Require(event==processedID && event==copiedID,"EventID alignment failed");
        Require(std::isfinite(distanceStart)&&std::isfinite(distanceWidth)&&distanceWidth>0&&distanceBins>0&&timeBins>0,
                "invalid event binning");
        if(metadata.contains("binning")) {
            const auto& binning=metadata.at("binning");
            Require(distanceStart==binning.at("distance_start_mm").get<double>() &&
                    distanceWidth==binning.at("distance_bin_width_mm").get<double>() &&
                    distanceBins==binning.at("distance_bins").get<int>() && timeBins==binning.at("time_bins").get<int>(),
                    "event binning disagrees with simulation metadata");
        }
        for(int s=0;s<2;++s) {
            legacyValues[s]=legacy.Modules(s,geometry);
            Require(legacyValues[s]==copiedLegacy.Modules(s,geometry),"legacy module signals changed during postprocessing");
            processedValues[s]=s==0 ? processedS.Modules(geometry) : processedC.Modules(geometry);
            std::vector<Boundary> boundaries(geometry.active);
            expectedValues[s]=s==0 ? scin.Expected(geometry,distanceStart,distanceWidth,distanceBins,timeBins,thinningS,lengths[s],boundaries) :
                                    cher.Expected(geometry,distanceStart,distanceWidth,distanceBins,timeBins,thinningC,lengths[s],boundaries);
            for(int module=0;module<geometry.active;++module) {
                samples[s][module].Add(legacyValues[s][module],processedValues[s][module],expectedValues[s][module]);
                samples[s][module].boundary.Add(boundaries[module]);
                samples[s].back().boundary.Add(boundaries[module]);
            }
            samples[s].back().Add(std::accumulate(legacyValues[s].begin(),legacyValues[s].end(),0.),
                                 std::accumulate(processedValues[s].begin(),processedValues[s].end(),0.),
                                 std::accumulate(expectedValues[s].begin(),expectedValues[s].end(),0.));
        }
        Require(events.Fill()>=0,"comparison tree fill failed");
    }
    Json report={{"assessment","diagnostic"},{"structural_checks","passed"},{"events",n},
                 {"units","photoelectrons before waveform digitization"},{"modules",Json::array()},
                 {"confidence_intervals","Pointwise normal 95% intervals; descriptive, not a simultaneous test or equivalence gate"},
                 {"notes",Json::array({
                     "Independent Poisson draws and thinning do not reproduce the same event-by-event random realization.",
                     "The expectation conditions on the stored Geant4 PE. The pull uses the summed binomial variance of the offline draws.",
                     "Scintillation SD distances use step midpoints; legacy attenuation uses pre-step positions.",
                     "Cherenkov SD distances use production vertices; legacy attenuation uses pre-step positions.",
                     "Distance cells use bin centres and boundary edges; regular_bin_edge_variation is a sensitivity estimate only.",
                     "All arrival bins, including underflow and overflow, contribute; exact times outside the range are not recoverable.",
                     "This comparison tests integrated module PE response for this sample, not all physics observables.",
                     "Empty modules and insufficient statistics do not establish agreement; pointwise CI flags are not multiplicity-corrected."
                 })}};
    const std::set<int> sipmIDs(geometry.sipm.begin(),geometry.sipm.end());
    TTree summary("module_summary","Per-module response and paired uncertainties");
    int moduleID=0,signalID=0;bool isSiPM=false;
    double totalLegacy=0,totalProcessed=0,totalExpected=0,meanDifference=0,differenceSEM=0,ratio=0,ratioSEM=0;
    summary.Branch("ModuleID",&moduleID);summary.Branch("SignalID",&signalID);summary.Branch("IsSiPM",&isSiPM);
    summary.Branch("Events",&n);summary.Branch("LegacyTotal",&totalLegacy);summary.Branch("ProcessedTotal",&totalProcessed);
    summary.Branch("ExpectedTotal",&totalExpected);summary.Branch("MeanDifference",&meanDifference);
    summary.Branch("DifferenceSEM",&differenceSEM);summary.Branch("ProcessedLegacyRatio",&ratio);summary.Branch("RatioSEM",&ratioSEM);
    for(moduleID=0;moduleID<geometry.active;++moduleID) {
        isSiPM=sipmIDs.count(moduleID);
        Json row={{"module_id",moduleID},{"readout",isSiPM ? "SiPM" : "PMT"}};
        for(signalID=0;signalID<2;++signalID) {
            const auto values=samples[signalID][moduleID].Report();row[kSignals[signalID]]=values;
            totalLegacy=values.at("legacy").at("total");totalProcessed=values.at("processed").at("total");
            totalExpected=values.at("sd_expectation").at("total");
            const auto& compared=values.at("processed_vs_legacy");
            auto number=[&](const char* key){return compared.at(key).is_null() ? Undefined() : compared.at(key).get<double>();};
            meanDifference=number("mean_difference");differenceSEM=number("difference_sem");
            ratio=number("ratio");ratioSEM=number("ratio_sem");Require(summary.Fill()>=0,"summary tree fill failed");
        }
        report["modules"].push_back(row);
    }
    for(int s=0;s<2;++s)report["totals"][kSignals[s]]=samples[s].back().Report();
    output.cd();WriteTree(events);WriteTree(summary);
    TNamed("SimulationMetadata",metadata.dump().c_str()).Write();
    TNamed("CrossValidationResults",report.dump().c_str()).Write();
    std::array<std::vector<std::unique_ptr<Histograms>>,2> histograms;
    for(int s=0;s<2;++s) {
        auto* directory=output.mkdir(kSignals[s].c_str());Require(directory,"cannot create signal directory");
        for(int module=0;module<=geometry.active;++module) {
            auto histogram=std::make_unique<Histograms>(samples[s][module]);
            auto* destination=directory->mkdir(module==geometry.active ? "calorimeter" : ("Module"+std::to_string(module)).c_str());
            Require(destination,"cannot create module histogram directory");histogram->Write(*destination);
            histograms[s].push_back(std::move(histogram));
        }
    }
    gStyle->SetOptStat(0);gStyle->SetTitleFontSize(.045);
    TCanvas canvas("attenuation_comparison","Attenuation cross-validation",1600,1200);
    canvas.Divide(2,3);
    for(int i=1;i<=6;++i) {
        auto* pad=static_cast<TPad*>(canvas.GetPad(i));
        const double x=pad->GetXlowNDC(),y=pad->GetYlowNDC(),w=pad->GetWNDC(),h=pad->GetHNDC();
        pad->SetPad(x,.94*y,x+w,.94*(y+h));
    }
    for(int panel=0;panel<3;++panel)for(int s=0;s<2;++s){canvas.cd(panel*2+s+1);ModulePanel(report["modules"],s,panel,geometry.active);}
    canvas.cd();TText heading;heading.SetTextFont(42);heading.SetTextSize(.024);
    const auto sampleName=std::filesystem::path(sourcePath).filename().string();
    heading.DrawTextNDC(.04,.978,("Attenuation cross-validation: "+sampleName+", N="+std::to_string(n)).c_str());
    std::ostringstream settingsText;
    settingsText << "Recorded attenuation: S=" << lengths[0] << " mm, C=" << lengths[1]
                 << " mm. Paired ratio intervals are pointwise; undefined intervals indicate insufficient observations.";
    heading.SetTextSize(.017);heading.DrawTextNDC(.04,.952,settingsText.str().c_str());
    canvas.Print(pngPath);canvas.Print((std::string(pdfPath)+"[").c_str());canvas.Print(pdfPath);
    canvas.Clear();canvas.Divide(2,2);
    for(int s=0;s<2;++s) {
        canvas.cd(s*2+1);histograms[s].back()->Draw(kSignals[s]+": calorimeter response;Signal (PE);Events");
        canvas.cd(s*2+2);histograms[s].back()->residual.DrawCopy("HIST");
    }
    canvas.Print(pdfPath);
    canvas.Clear();canvas.Divide(2,2);
    for(int s=0;s<2;++s)for(int readout=0;readout<2;++readout) {
        canvas.cd(s*2+readout+1);int selected=-1;double largest=-1.;
        for(int module=0;module<geometry.active;++module)if(bool(sipmIDs.count(module))==bool(readout)) {
            const double total=std::accumulate(samples[s][module].expected.begin(),samples[s][module].expected.end(),0.);
            if(total>largest){largest=total;selected=module;}
        }
        if(selected>=0)histograms[s][selected]->Draw(kSignals[s]+": "+(readout ? "SiPM" : "PMT")+" module "+std::to_string(selected)+";Signal (PE);Events");
    }
    canvas.Print(pdfPath);
    canvas.Clear();canvas.cd();TText text;text.SetTextFont(42);text.SetTextSize(.026);
    double y=.95;
    auto paragraph=[&](const std::string& line) {
        std::istringstream words(line);std::string word,current;
        while(words>>word) {
            if(current.size()+word.size()>100) {text.DrawTextNDC(.06,y,current.c_str());y-=.035;current.clear();}
            current+=(current.empty() ? "" : " ")+word;
        }
        if(!current.empty()){text.DrawTextNDC(.06,y,current.c_str());y-=.035;}
        y-=.012;
    };
    paragraph("Scope and interpretation: "+sampleName+", N="+std::to_string(n));
    text.SetTextSize(.021);
    paragraph(settingsText.str());
    for(int s=0;s<2;++s) {
        const auto& comparison=report["totals"][kSignals[s]]["processed_vs_legacy"];
        std::ostringstream result;result<<kSignals[s]<<": total processed / legacy = ";
        if(comparison["ratio"].is_null())result<<"undefined";
        else result<<std::setprecision(6)<<comparison["ratio"].get<double>();
        if(!comparison["ratio_ci95"].is_null())result<<", paired 95% CI "<<comparison["ratio_ci95"].dump();
        paragraph(result.str());
    }
    for(const auto& note:report["notes"])paragraph(note.get<std::string>());
    canvas.Print(pdfPath);canvas.Print((std::string(pdfPath)+"]").c_str());
    Require(!output.TestBit(TFile::kWriteError),"comparison ROOT write error");
    events.SetDirectory(nullptr);summary.SetDirectory(nullptr);output.Close();
    for(auto* tree:{raw,processed,copied})tree->ResetBranchAddresses();
    TFile check(rootPath,"READ");auto* saved=check.Get<TTree>("module_events");
    Require(saved && saved->GetEntries()==n,"comparison artifact verification failed");
    return report;
}
