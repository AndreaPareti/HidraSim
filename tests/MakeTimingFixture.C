#include "../digitization/include/PipelineSupport.hh"
#include <limits>

void MakeTimingFixture(const char* path, const char* failure="") {
    using namespace hidra::pipeline;
    TFile file(path,"RECREATE");
    TTree original("DREMTubesout","simulation scalars"), digitized("digitized","digitized channels");
    int event=0,pdg=-11;
    double energy=10000.;
    original.Branch("EventID",&event);original.Branch("PrimaryPDGID",&pdg);
    original.Branch("PrimaryParticleEnergy",&energy);digitized.Branch("EventID",&event);
    std::vector<int> towers,fibres,pmtTower{1};
    std::vector<Long64_t> counts,pmtCounts;
    std::vector<double> x,y,toa,tot,charge,pmtTime;
    for(const auto* name:{"Scin","Cher"}) {
        const auto prefix=std::string(name)+"SiPM.";
        digitized.Branch((prefix+"TowerID").c_str(),&towers);
        digitized.Branch((prefix+"FiberID").c_str(),&fibres);
        digitized.Branch((prefix+"nDetectedPE").c_str(),&counts);
        digitized.Branch((prefix+"x").c_str(),&x);digitized.Branch((prefix+"y").c_str(),&y);
        digitized.Branch((prefix+"ToA").c_str(),&toa);digitized.Branch((prefix+"ToT").c_str(),&tot);
        digitized.Branch((prefix+"charge").c_str(),&charge);
        const auto pmt=std::string(name)+"PMT.";
        digitized.Branch((pmt+"TowerID").c_str(),&pmtTower);
        digitized.Branch((pmt+"nDetectedPE").c_str(),&pmtCounts);
        digitized.Branch((pmt+"ToA").c_str(),&pmtTime);
    }
    const double nan=std::numeric_limits<double>::quiet_NaN();
    for(int id:{7,2,99}) {
        event=std::string(failure)=="duplicate"&&id==2?7:id;
        towers.assign(8,0);fibres={0,1,2,3,4,5,6,7};counts={10,10,10,10,10,10,10,0};
        x={1,2,3,4,5,6,7,8};y.assign(8,0.);
        toa={15.99,16.,20.,24.,24.01,nan,std::numeric_limits<double>::infinity(),19.};
        tot={2,2,nan,2,2,2,2,2};charge.assign(8,10.);pmtCounts={7};pmtTime={18.};
        if(id==2){towers.clear();fibres.clear();counts.clear();x.clear();y.clear();toa.clear();tot.clear();charge.clear();pmtCounts={0};pmtTime={nan};}
        if(std::string(failure)=="mismatch"&&id==7)toa.pop_back();
        original.Fill();digitized.Fill();
    }
    original.Write();digitized.Write();
    file.mkdir("parameters")->cd();
    Json geometry={{"n_modules_x",2},{"n_modules_y",1},{"active_modules",2},{"fibers_columns",4},
        {"fibers_rows",4},{"tube_radius_mm",1.},{"packing_factor",1.733},{"module_length_mm",2500.},
        {"rotated_modules",false},{"module_map",{0,1}},{"sipm_modules",{0}},
        {"vertical_rotation_deg",0.},{"horizontal_rotation_deg",0.}};
    Json metadata={{"geometry",geometry},{"commands_through_run_start",{
        "/gps/direction 0 0 1","/gps/pos/type Plane","/gps/pos/centre 0 0 -3500 mm"}},
        {"timing",{{"propagation_model","axial_refractive_index"},{"scintillation_refractive_index",1.59},
                   {"cherenkov_refractive_index",1.49}}}};
    if(std::string(failure)!="missing_metadata")TNamed("SimulationMetadata",metadata.dump().c_str()).Write();
    TParameter<int>("ScinAttenuationEnabled",0).Write();TParameter<int>("CherAttenuationEnabled",0).Write();
    // Deliberately no processed tree: timing/displays depend only on final data.
}
