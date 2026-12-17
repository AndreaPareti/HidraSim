#!/bin/bash
cd "$(dirname "$0")/../.." || exit 1
source scripts/condor/environment.sh || exit 1
set -euo pipefail
cmake -S . -B build/condor -DCMAKE_BUILD_TYPE=Release -DGeant4_DIR="$Geant4_DIR" \
    -DWITH_SIPM_DIGITIZER=ON -DBUILD_TESTING=OFF -DHIDRA_DIGITIZER_TESTS=OFF \
    -DCMAKE_BUILD_WITH_INSTALL_RPATH=ON
cmake --build build/condor --target DREMTubes hidra_digitize -j "${BUILD_JOBS:-4}"
