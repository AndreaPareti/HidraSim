// Compare retained numerical readout branches to an existing reference output.
#include <TFile.h>
#include <TTree.h>
#include <TLeaf.h>
#include <TBranch.h>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
namespace {
template<class T> bool Same(const T& a,const T& b){return a==b;}
inline bool Same(double a,double b){return a==b||(std::isnan(a)&&std::isnan(b));}
template<class T> bool Same(const std::vector<T>& a,const std::vector<T>& b) {
 if(a.size()!=b.size())return false;
 for(std::size_t i=0;i<a.size();++i)if(!Same(a[i],b[i]))return false;return true;
}
template<class T> void CheckBranch(TTree& a,TTree& b,const char* name,Long64_t n) {
 T* x=nullptr;T* y=nullptr;a.SetBranchAddress(name,&x);b.SetBranchAddress(name,&y);
 for(Long64_t i=0;i<n;++i){a.GetEntry(i);b.GetEntry(i);if(!Same(*x,*y))throw std::runtime_error(std::string("readout changed: ")+name+" entry "+std::to_string(i));}
 a.ResetBranchAddresses();b.ResetBranchAddresses();delete x;delete y;
}
}
void CompareReadout(const char* reference,const char* candidate,const char* treeName,int entries=2,bool skipSD=false) {
 TFile r(reference),c(candidate);auto* a=r.Get<TTree>(treeName);auto* b=c.Get<TTree>(treeName);
 if(!a||!b)throw std::runtime_error("missing comparison tree");
 const auto n=std::min<Long64_t>({entries,a->GetEntries(),b->GetEntries()});
 for(auto* object:*a->GetListOfBranches()) {
  auto* branch=static_cast<TBranch*>(object);const auto* name=branch->GetName();
  if(skipSD && (std::string(name).rfind("DREMTScin.",0)==0 ||
                std::string(name).rfind("DREMTCher.",0)==0)) continue;
  if(!b->GetBranch(name))throw std::runtime_error(std::string("missing retained branch ")+name);
  std::string type=branch->GetClassName();
  if(type=="vector<int>")CheckBranch<std::vector<int>>(*a,*b,name,n);
  else if(type=="vector<double>")CheckBranch<std::vector<double>>(*a,*b,name,n);
  else if(type=="vector<Long64_t>"||type=="vector<long long>")CheckBranch<std::vector<Long64_t>>(*a,*b,name,n);
  else if(type=="vector<vector<double> >"||type=="vector<vector<double>>")CheckBranch<std::vector<std::vector<double>>>(*a,*b,name,n);
  else if(type.empty()) {
   for(Long64_t i=0;i<n;++i){a->GetEntry(i);b->GetEntry(i);auto* x=a->GetLeaf(name);auto* y=b->GetLeaf(name);if(!x||!y||!Same(x->GetValue(),y->GetValue()))throw std::runtime_error(std::string("scalar changed ")+name);}
  } else throw std::runtime_error("unsupported comparison type: "+type);
 }
 std::cout<<"Unchanged "<<treeName<<" numerical branches for "<<n<<" entries"<<std::endl;
}
