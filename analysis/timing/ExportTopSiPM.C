#include <TFile.h>
#include <TTree.h>
#include <TSystem.h>
#include "../../digitization/include/PipelineSupport.hh"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace TopSiPM {
struct Processed {
 std::vector<int>* tower=nullptr; std::vector<int>* fibre=nullptr;
 std::vector<std::vector<double>>* times=nullptr; std::vector<std::vector<double>>* counts=nullptr;
};
struct Digitized {
 std::vector<int>* tower=nullptr;std::vector<int>* fibre=nullptr;
 std::vector<Long64_t>* counts=nullptr;
 std::vector<double>* charge=nullptr;std::vector<double>* toa=nullptr;std::vector<double>* tot=nullptr;
};
struct Candidate {int type;std::size_t index;std::size_t processedIndex;Long64_t pe;int tower;int fibre;};
void check(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
template<class T>void BindBranch(TTree* tree,const std::string& name,T* value){
 tree->SetBranchStatus(name.c_str(),true);check(tree->SetBranchAddress(name.c_str(),value)>=0, name.c_str());
}
void number(std::ostream& out,double value){if(std::isfinite(value))out<<value;else out<<"null";}
}

void ExportTopSiPM(const char* processedPath,const char* digitizedPath,const char* outputPath,const char* selectedIDs){
 using namespace TopSiPM;
 try{
  std::set<int> wanted,seen;std::stringstream ids(selectedIDs);std::string token;
  while(std::getline(ids,token,','))wanted.insert(std::stoi(token));
  TFile pFile(processedPath),dFile(digitizedPath);
  check(!pFile.IsZombie()&&!dFile.IsZombie(),"cannot open input files");
  auto*p=pFile.Get<TTree>("processed");auto*d=dFile.Get<TTree>("digitized");auto*s=dFile.Get<TTree>("DREMTubesout");
  check(p&&d&&s,"missing input trees");
  auto& pChannels=hidra::pipeline::ProcessedChannelTree(pFile,*p);
  check(p->GetEntries()==d->GetEntries()&&s->GetEntries()==d->GetEntries(),"event counts disagree");
  p->SetBranchStatus("*",false);d->SetBranchStatus("*",false);s->SetBranchStatus("*",false);
  if(&pChannels!=p)pChannels.SetBranchStatus("*",false);
  int pID=0,dID=0,sID=0,pChannelsID=0,nbins=0;double start=0.,width=0.;
  BindBranch(p,"EventID",&pID);BindBranch(d,"EventID",&dID);BindBranch(s,"EventID",&sID);
  if(&pChannels!=p)BindBranch(&pChannels,"EventID",&pChannelsID);
  BindBranch(s,"CaloTimeStart",&start);BindBranch(s,"CaloTimeBinWidth",&width);BindBranch(s,"CaloTimeNBins",&nbins);
  Processed process[2];Digitized digi[2];
  for(int type=0;type<2;++type){
   const std::string prefix=type==0?"ScinSiPM.":"CherSiPM.";
   auto&a=process[type];auto&b=digi[type];
   BindBranch(&pChannels,prefix+"TowerID",&a.tower);BindBranch(&pChannels,prefix+"FiberID",&a.fibre);
   BindBranch(p,prefix+"ToA",&a.times);BindBranch(p,prefix+"nDetectedPE",&a.counts);
   BindBranch(d,prefix+"TowerID",&b.tower);BindBranch(d,prefix+"FiberID",&b.fibre);
   BindBranch(d,prefix+"nDetectedPE",&b.counts);BindBranch(d,prefix+"charge",&b.charge);
   BindBranch(d,prefix+"ToA",&b.toa);BindBranch(d,prefix+"ToT",&b.tot);
  }
  std::ofstream out(outputPath);check(bool(out),"cannot write output JSON");out<<std::setprecision(17);
  out<<"{\"ranking\":\"total input PE, scintillation and Cherenkov channels combined; ties: type, tower, fibre\",\"events\":[";
  bool firstEvent=true;Long64_t checked=0,selected=0;
  for(Long64_t entry=0;entry<d->GetEntries();++entry){
   check(d->GetEntry(entry)>0,"cannot read digitized event");
   if(!wanted.count(dID))continue;
   check(seen.insert(dID).second,"duplicate selected EventID");
   check(p->GetEntry(entry)>0&&s->GetEntry(entry)>0,"cannot read selected event");
   if(&pChannels!=p)check(pChannels.GetEntry(entry)>0&&pChannelsID==pID,"processed channel EventID mismatch");
   check(pID==dID&&sID==dID,"event alignment lost");
   check(width>0.&&nbins>0,"invalid time binning");
   std::vector<Candidate> candidates;
   for(int type=0;type<2;++type){
    const auto&a=process[type];const auto&b=digi[type];
    const auto n=b.tower->size();
    check(b.fibre->size()==n&&b.counts->size()==n&&b.charge->size()==n&&b.toa->size()==n&&b.tot->size()==n,"inconsistent digitized arrays");
    check(a.fibre->size()==a.tower->size()&&a.times->size()==a.tower->size()&&a.counts->size()==a.tower->size(),"inconsistent processed arrays");
    std::map<std::pair<int,int>,std::size_t> lookup;
    for(std::size_t i=0;i<a.tower->size();++i)check(lookup.emplace(std::make_pair(a.tower->at(i),a.fibre->at(i)),i).second,"duplicate processed channel");
    std::set<std::pair<int,int>> unique;
    for(std::size_t i=0;i<n;++i){
     auto key=std::make_pair(b.tower->at(i),b.fibre->at(i));
     check(unique.insert(key).second,"duplicate digitized channel");
     check(lookup.count(key),"digitized fibre absent from processed tree");const auto j=lookup.at(key);
     check(a.times->at(j).size()==a.counts->at(j).size(),"time/count bin sizes differ");
     Long64_t sum=0;
     for(std::size_t k=0;k<a.times->at(j).size();++k){
      double count=a.counts->at(j).at(k),time=a.times->at(j).at(k);
      check(std::isfinite(time)&&std::isfinite(count)&&count>0.&&count==std::floor(count),"invalid photon time bin");sum+=static_cast<Long64_t>(count);
     }
     check(sum==b.counts->at(i),"processed histogram integral differs from digitized input PE");++checked;
     if(sum>0&&std::isfinite(b.toa->at(i)))candidates.push_back({type,i,j,sum,key.first,key.second});
    }
   }
   std::sort(candidates.begin(),candidates.end(),[](const Candidate&a,const Candidate&b){if(a.pe!=b.pe)return a.pe>b.pe;return std::tie(a.type,a.tower,a.fibre)<std::tie(b.type,b.tower,b.fibre);});
   if(!firstEvent)out<<',';firstEvent=false;
   out<<"{\"entry\":"<<entry<<",\"event\":"<<dID<<",\"time_start\":"<<start<<",\"time_bin_width\":"<<width<<",\"time_nbins\":"<<nbins<<",\"firing_channels\":"<<candidates.size()<<",\"all_ranked_channels\":[";
   for(std::size_t r=0;r<candidates.size();++r){const auto&c=candidates[r];if(r)out<<',';out<<'['<<c.type<<','<<c.tower<<','<<c.fibre<<','<<c.pe<<']';}
   out<<"],\"channels\":[";
   for(std::size_t rank=0;rank<std::min<std::size_t>(10,candidates.size());++rank){
    const auto&c=candidates[rank];const auto&a=process[c.type];const auto&b=digi[c.type];
    if(rank)out<<',';out<<"{\"rank\":"<<rank+1<<",\"type\":"<<c.type<<",\"tower\":"<<c.tower<<",\"fibre\":"<<c.fibre<<",\"input\":"<<c.pe<<",\"charge\":";number(out,b.charge->at(c.index));
    out<<",\"toa\":";number(out,b.toa->at(c.index));out<<",\"tot\":";number(out,b.tot->at(c.index));
    out<<",\"time\":[";
    const auto&times=a.times->at(c.processedIndex);const auto&counts=a.counts->at(c.processedIndex);
    for(std::size_t k=0;k<times.size();++k){if(k)out<<',';out<<times[k];}
    out<<"],\"pe\":[";for(std::size_t k=0;k<counts.size();++k){if(k)out<<',';out<<counts[k];}out<<"]}";++selected;
   }
   out<<"]}";
  }
  check(seen==wanted,"missing selected event");out<<"]}\n";out.close();check(bool(out),"output write failed");
  std::cout<<"PASS "<<seen.size()<<" events, "<<selected<<" selected channels; full input histogram integrals cross-checked against digitized totals for "<<checked<<" fibres. No ToA cut applied.\n";
 }catch(const std::exception&e){std::cerr<<"FAILED: "<<e.what()<<'\n';gSystem->Exit(1);}
}

// A final pipeline ROOT file already contains the compact PE/time distributions.
// The four-argument overload remains available for paired-file comparisons.
void ExportTopSiPM(const char* digitizedPath, const char* outputPath,
                   const char* selectedIDs="0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19") {
    ExportTopSiPM(digitizedPath, digitizedPath, outputPath, selectedIDs);
}
