// Write synthetic SD counts and independent legacy signals to a ROOT file.
// Include empty events, a nonsequential tower map and times outside the window
// to test the attenuation comparison and its diagnostics.

#include "../include/PipelineSupport.hh"
#include <TRandom3.h>
#include <fstream>
#include <sstream>
void MakeCrossValidationFixture(const char* path,const char* mode="",int events=80) {
    using namespace hidra::pipeline;
    TFile file(path,"RECREATE");TTree tree("DREMTubesout","attenuation fixture");
    int id=0,nt=1000,nd=250;double ts=0.,tw=.1,ds=0.,dw=10.;
    tree.Branch("EventID",&id);tree.Branch("CaloTimeStart",&ts);tree.Branch("CaloTimeBinWidth",&tw);
    tree.Branch("CaloTimeNBins",&nt);tree.Branch("CaloDistanceStart",&ds);
    tree.Branch("CaloDistanceBinWidth",&dw);tree.Branch("CaloDistanceNBins",&nd);
    std::vector<int> tower,fibre,distance,arrival,production,scinPE,cherPE;
    std::vector<double> vectorS,vectorC,pmtS,pmtC;
    for(auto* prefix:{"DREMTScin","DREMTCher"}) {
        std::string p=std::string(prefix)+".";
        tree.Branch((p+"TowerID").c_str(),&tower);tree.Branch((p+"CellID").c_str(),&fibre);
        tree.Branch((p+"DistanceBin").c_str(),&distance);tree.Branch((p+"ArrivalTimeBin").c_str(),&arrival);
        tree.Branch((p+"ProductionTimeBin").c_str(),&production);
    }
    tree.Branch("DREMTScin.nDetectedPE",&scinPE);tree.Branch("DREMTCher.nDetectedPE",&cherPE);
    tree.Branch("VectorSignals",&vectorS);tree.Branch("VectorSignalsCher",&vectorC);
    tree.Branch("VecSPMT",&pmtS);tree.Branch("VecCPMT",&pmtC);
    TRandom3 random(81273);
    for(int e=0;e<events;++e) {
        id=e%2 ? 1000-e : e; // Out-of-order IDs, deliberately not array indices.
        tower={2,0,1,2};fibre={0,1,0,1};distance={0,1,250,251};arrival={0,1001,500,700};production={0,1,400,600};
        scinPE={200*(1+e%5),400*(1+e%3),600,100};cherPE={50,100*(1+e%3),200,25};
        vectorS.assign(8,0.);vectorC.assign(8,0.);pmtS.assign(3,0.);pmtC.assign(3,0.);
        if(e==1) {tower.clear();fibre.clear();distance.clear();arrival.clear();production.clear();scinPE.clear();cherPE.clear();}
        for(std::size_t i=0;i<tower.size();++i) {
            const double d=distance[i]==0 ? 0. : distance[i]==251 ? 2500. : (distance[i]-.5)*10.;
            const double factor=std::string(mode)=="wrong-attenuation" ? 2. : 1.;
            const double s=random.PoissonD(scinPE[i]*9.5/20.*std::exp(-d/(1234.*factor)));
            const double c=random.PoissonD(cherPE[i]*.153/.5*std::exp(-d/(2345.*factor)));
            // Metadata SiPM order is {2,0}; four fibres per module.
            if(tower[i]==1) {pmtS[1]+=s;pmtC[1]+=c;}
            else {const int index=(tower[i]==2 ? 0 : 4)+fibre[i];vectorS[index]+=s;vectorC[index]+=c;}
        }
        if(std::string(mode)=="swapped-map")for(int i=0;i<4;++i){std::swap(vectorS[i],vectorS[i+4]);std::swap(vectorC[i],vectorC[i+4]);}
        if(std::string(mode)=="bad-vector")vectorS.pop_back();
        tree.Fill();
    }
    if(std::string(mode)=="embedded") {
        const auto metadata=ReadJson(std::filesystem::path(path).replace_extension(".metadata.json").string());
        auto* parameters=file.mkdir("parameters");parameters->cd();
        TNamed("SimulationMetadata",metadata.dump().c_str()).Write();file.cd();
    }
    tree.Write();tree.SetDirectory(nullptr);
}
