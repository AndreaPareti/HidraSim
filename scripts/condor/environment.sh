# Source from Bash for both the lxplus build and the worker.
source /cvmfs/sft.cern.ch/lcg/views/LCG_106a_geant4ext20241128/x86_64-el9-gcc11-opt/setup.sh || return 1
g4=/cvmfs/geant4.cern.ch/geant4/11.3.p01/x86_64-el9-gcc11-optdeb-MT
source "$g4/bin/geant4.sh" || return 1
export Geant4_DIR="$g4/lib64/cmake/Geant4"
