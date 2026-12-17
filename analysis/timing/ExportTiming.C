// Export all time-selected channels from one final digitized file. No separate
// raw/processed ROOT files, sidecars, or fixed event count are required.
#include "../../digitization/include/PipelineSupport.hh"
#include <TSystem.h>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>

namespace TimingExport {
using namespace hidra::pipeline;
struct Channels {
    std::vector<int>* towers=nullptr;
    std::vector<int>* fibres=nullptr;
    std::vector<Long64_t>* counts=nullptr;
    std::vector<double>* x=nullptr;
    std::vector<double>* y=nullptr;
    std::vector<double>* toa=nullptr;
    std::vector<double>* tot=nullptr;
    std::vector<double>* charge=nullptr;
    ~Channels() { delete towers;delete fibres;delete counts;delete x;delete y;delete toa;delete tot;delete charge; }
    template<class T> void Bind(TTree& tree, const std::string& name, T* value) {
        tree.SetBranchStatus(name.c_str(),true);
        Require(tree.SetBranchAddress(name.c_str(),value)>=0,"missing/wrong channel branch "+name);
    }
    void Connect(TTree& tree, const std::string& prefix, bool sipm) {
        Bind(tree,prefix+"TowerID",&towers);Bind(tree,prefix+"nDetectedPE",&counts);
        Bind(tree,prefix+"ToA",&toa);
        if(sipm) {
            Bind(tree,prefix+"FiberID",&fibres);Bind(tree,prefix+"x",&x);Bind(tree,prefix+"y",&y);
            Bind(tree,prefix+"ToT",&tot);Bind(tree,prefix+"charge",&charge);
        }
    }
    void Validate(bool sipm) const {
        Require(towers&&counts&&toa,"null channel collection");
        const auto size=towers->size();
        Require(counts->size()==size&&toa->size()==size,"unaligned channel vectors");
        if(sipm)Require(fibres&&x&&y&&tot&&charge&&fibres->size()==size&&x->size()==size&&
                       y->size()==size&&tot->size()==size&&charge->size()==size,"unaligned SiPM vectors");
    }
};
inline Json Nullable(double value) { return std::isfinite(value)?Json(value):Json(nullptr); }
}

void ExportTiming(const char* digitizedPath, const char* outputPath,
                  Long64_t maxEvents=20, double toaMin=16., double toaMax=24.) {
    using namespace TimingExport;
    try {
        Require(maxEvents==-1||maxEvents>0,"events must be positive or -1 for all events");
        Require(std::isfinite(toaMin)&&std::isfinite(toaMax)&&toaMin<=toaMax,"invalid ToA window");
        CheckPaths(digitizedPath,outputPath);
        TFile input(digitizedPath,"READ");
        Require(!input.IsZombie(),"cannot open digitized ROOT file");
        auto* digitized=input.Get<TTree>("digitized");
        auto* scalars=input.Get<TTree>("DREMTubesout");
        auto* stored=input.Get<TNamed>("parameters/SimulationMetadata");
        Require(digitized&&scalars&&stored,"expected digitized, DREMTubesout and embedded SimulationMetadata");
        Require(digitized->GetEntries()==scalars->GetEntries(),"event trees have different entry counts");
        const Json metadata=Json::parse(stored->GetTitle());
        const auto geometry=Geometry::Load(metadata);
        std::map<int,std::pair<double,double>> centres;
        const double pitchX=geometry.rotated?geometry.packing*geometry.radius*geometry.rows:2.*geometry.radius*geometry.columns;
        const double pitchY=geometry.rotated?2.*geometry.radius*geometry.columns:geometry.packing*geometry.radius*geometry.rows;
        for(std::size_t slot=0;slot<geometry.map.size();++slot)if(geometry.map[slot]>=0)
            centres[geometry.map[slot]]={pitchX*((geometry.nx-1.)/2.-slot%geometry.nx),
                                        pitchY*(int(slot)/geometry.nx-(geometry.ny-1.)/2.)};
        int event=0,scalarEvent=0,pdg=0;
        double energy=0.;
        digitized->SetBranchStatus("*",false);
        scalars->SetBranchStatus("*",false);
        auto bind=[](TTree& tree,const char* name,auto* value) {
            tree.SetBranchStatus(name,true);
            Require(tree.SetBranchAddress(name,value)>=0,std::string("missing/wrong branch ")+name);
        };
        bind(*digitized,"EventID",&event);
        // Select real event IDs in sorted order, independent of MT entry order.
        std::map<int,Long64_t> entries;
        for(Long64_t entry=0;entry<digitized->GetEntries();++entry) {
            Require(digitized->GetEntry(entry)>0,"cannot read event ID");
            Require(entries.emplace(event,entry).second,"duplicate EventID");
        }
        bind(*scalars,"EventID",&scalarEvent);
        bind(*scalars,"PrimaryPDGID",&pdg);
        bind(*scalars,"PrimaryParticleEnergy",&energy);
        Channels channels[2][2];
        for(int type=0;type<2;++type)for(int readout=0;readout<2;++readout) {
            const std::string prefix=std::string(type==0?"Scin":"Cher")+(readout==0?"SiPM.":"PMT.");
            channels[type][readout].Connect(*digitized,prefix,readout==0);
        }
        Json document={{"schema_version",1},{"source_file",std::filesystem::absolute(digitizedPath).string()},
            {"toa_min_ns",toaMin},{"toa_max_ns",toaMax},{"selection","finite channel ToA, inclusive window; positive input PE; no ranking cut"},
            {"simulation",metadata},{"events",Json::array()}};
        Json attenuation=Json::object();
        for(const auto& item:std::vector<std::pair<std::string,std::string>>{{"scintillation","ScinAttenuationEnabled"},{"cherenkov","CherAttenuationEnabled"}}) {
            auto* parameter=input.Get<TParameter<int>>(("parameters/"+item.second).c_str());
            attenuation[item.first]=parameter?Json(bool(parameter->GetVal())):Json(nullptr);
        }
        document["attenuation"]=attenuation;
        Long64_t count=0,total=0;
        for(const auto& item:entries) {
            if(maxEvents!=-1&&count>=maxEvents)break;
            Require(digitized->GetEntry(item.second)>0&&scalars->GetEntry(item.second)>0,"cannot read selected event");
            Require(event==item.first&&scalarEvent==event,"EventID alignment lost");
            Require(std::isfinite(energy)&&energy>0,"invalid primary energy");
            Json output={{"entry",item.second},{"event",event},{"pdg",pdg},{"kinetic_energy_MeV",energy},{"channels",Json::array()}};
            for(int type=0;type<2;++type)for(int readout=0;readout<2;++readout) {
                const bool sipm=readout==0;
                const auto& group=channels[type][readout];group.Validate(sipm);
                std::set<std::pair<int,int>> unique;
                for(std::size_t i=0;i<group.towers->size();++i) {
                    const int tower=group.towers->at(i),fibre=sipm?group.fibres->at(i):-1;
                    Require(centres.count(tower)&&unique.emplace(tower,fibre).second,"invalid/duplicate channel ID");
                    Require(!sipm||(fibre>=0&&fibre<geometry.rows*geometry.columns/2),"invalid fibre ID");
                    Require(group.counts->at(i)>=0,"negative input PE");
                    const double time=group.toa->at(i);
                    if(!std::isfinite(time)||time<toaMin||time>toaMax||group.counts->at(i)==0)continue;
                    const double x=sipm?group.x->at(i):centres.at(tower).first;
                    const double y=sipm?group.y->at(i):centres.at(tower).second;
                    Require(std::isfinite(x)&&std::isfinite(y),"nonfinite channel position");
                    output["channels"].push_back({{"type",type},{"readout",readout},{"tower",tower},{"fibre",fibre},
                        {"x",x},{"y",y},{"toa",time},{"input",group.counts->at(i)},
                        {"charge",sipm?Nullable(group.charge->at(i)):Json(nullptr)},
                        {"tot",sipm?Nullable(group.tot->at(i)):Json(nullptr)}});
                    ++total;
                }
            }
            document["events"].push_back(output);++count;
        }
        digitized->ResetBranchAddresses();scalars->ResetBranchAddresses();
        const std::filesystem::path destination(outputPath);
        if(!destination.parent_path().empty())std::filesystem::create_directories(destination.parent_path());
        const auto temporary=destination.string()+".tmp";
        std::ofstream out(temporary);out.exceptions(std::ios::failbit|std::ios::badbit);
        out<<document.dump(2)<<'\n';out.close();std::filesystem::rename(temporary,destination);
        std::cout<<"Exported "<<total<<" channels from "<<count<<" events; "<<toaMin<<" <= ToA <= "<<toaMax<<" ns\n";
    } catch(const std::exception& error) {
        std::cerr<<"Timing export failed: "<<error.what()<<'\n';gSystem->Exit(1);
    }
}
