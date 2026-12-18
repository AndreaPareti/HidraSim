# DREMTubes
**A Geant4 simulation of the 2020 Dual-Readout em-sized tubes prototype beam tests.**

<figure>
<img src="./images/DREMTubes_movie.gif" alt="Trulli" style="width:100%">
<figcaption align="center"><b>Fig. - 10 GeV positron passing through the preshower and the dual-readout calorimeter (2 events).</b></figcaption>
</figure>

<br/><br/>

<!-- TABLE OF CONTENTS -->
<details open="open">
  <summary>Table of Contents</summary>
  <ol>
    <li><a href="#project-description">Project description</a></li>
    <li><a href="#authors-and-contacts">Authors and contacts</a></li>
     <li>
      <a href="#documentation-and-results">Documentation and results</a>
      <ul>
        <li><a href="#selected-presentations">Selected presentations</a></li>
      </ul>
    </li>
    <li><a href="#available-datasets-and-analyses">Available datasets and analyses</a></li>
    <li><a href="#output-variables">Output variables</a></li>
    <li>
      <a href="#how-to">How to</a>
      <ul>
        <li><a href="#build-compile-and-execute-on-maclinux">Build, compile and execute on Mac/Linux</a></li>
        <li><a href="#build-compile-and-execute-on-lxplus">Build, compile and execute on lxplus</a></li>
        <li><a href="#submit-a-job-with-htcondor-on-lxplus">Submit a job with HTCondor on lxplus</a></li>
      </ul>
    </li>
     </li><li><a href="#my-quick-geant4-installation">My quick Geant4 installation</a></li>
  </ol>                                           
</details>

<!--Project desription-->
## Project description
The project targets a standalone Geant4 simulation of the Dual-Readout tubes-based calorimeter prototype beam tests. We plan to perform Geant4 regression testing, physics lists comparison and validation against test-beam data. 
- Start date: 7 July 2021.

<!--Authors and contacts-->
## Authors and contacts
- (CERN EP-SFT) Lorenzo Pezzotti (lorenzo.pezzotti@cern.ch), Alberto Ribon (Supervisor)
- (University of Pavia and INFN Pavia) Andrea Pareti (andrea.pareti@cern.ch), Gabriella Gaudio

<!--Documentation and results-->
## Documentation and results

### Selected presentations
- Dual-Readout Calorimetry Meeting 19/11/2021, **Results from the CERN TB Geant4 simulation** [![Website shields.io](https://img.shields.io/website-up-down-green-red/http/shields.io.svg)](https://indico.cern.ch/event/1097245/contributions/4619316/attachments/2347762/4003816/lopezzot_DRSW_17_11_2021.pdf)
- Dual-Readout Calorimetry Meeting 13/10/2021, **Status of 2021 Test Beam(s) SW** [![Website shields.io](https://img.shields.io/website-up-down-green-red/http/shields.io.svg)](https://indico.cern.ch/event/1086651/contributions/4569695/attachments/2327255/3964777/lopezzot_DR_SW_13_10_2021.pdf)
- Dual-Readout Calorimetry Meeting 21/7/2021, **DREMTubes: A Geant4 simulation of the DR tubes prototype 2021 beam tests** [![Website shields.io](https://img.shields.io/website-up-down-green-red/http/shields.io.svg)](https://indico.cern.ch/event/1061304/contributions/4460441/attachments/2285253/3883980/DR_lopezzot_21_7_2021.pdf)


<!-- Output variables: -->
## Run metadata

Each run also writes `DREMTubesout_Run<runID>.metadata.json` beside its ROOT
output. The master thread writes this once at run start, after setup commands
and before event processing. A scan with several `/run/beamOn` commands gets
a separate snapshot of the commands and detector configuration for each run.
N.B.: Every time ./DREMTubes is launched, it will start from Run 0, and overwrite previous ROOT output and metadata files.

| JSON group | Contents |
| --- | --- |
| `software` | Full build-time Git commit (`git_commit`) and whether tracked files had staged or unstaged changes (`edited_over_last_commit`). |
| `commands_through_run_start` | Chronological Geant4 command history, including commands executed by nested macros. The current `/run/beamOn` command is included. |
| `geometry` | Module/fibre counts, dimensions, packing factor, module/readout maps, module orientation, ancillary detector settings, and constructed shifts/tilts. |
| `readout` | The sensitive detector seed and unattenuated generation yields in PE per visible MeV and PE per trapped photon. |
| `physics` | Selected reference physics list and registered optical-photon processes with their activation status on the master. |
| `signal_helper_defaults` | Birks constant, scintillation/Cherenkov PE yields, and attenuation lengths read from the same constants used by the fast signal calculations. The yields currently apply to both PMTs and SiPMs. |

The file also identifies the run, requested event count, worker count, and JSON
schema version. Parameter names include their units (mm, MeV, and degrees where
applicable). The packing factor is the actual value used by the geometry,
including its existing numerical approximation.

CMake captures the Git information on every executable build, so the usual
build and run commands stay the same. Untracked files do not affect
`edited_over_last_commit`. Rebuild after source changes to update the embedded
information; running an existing executable reports its original build information even
after a checkout change or when copied to another machine. Git is not needed
at runtime. A build with local edits identifies its base commit; reproducing
its exact source also requires preserving or committing those edits.

Git is optional at build time. If Git or repository information is unavailable,
the build emits a warning and the Git fields are `null`. If only detection of
local edits fails, the commit is retained and `edited_over_last_commit` is
`null`. Legacy non-CMake builds report both fields as `null`. This additive metadata extension
keeps `schema_version` at 1.

Seed-setting commands are retained in the command history along with the other
macro commands. No separate RNG state is recorded.

Geometry shifts and angles describe the last volume construction. Changing a
`/tbgeo/` setting after initialization does not itself rebuild the geometry;
the pending command remains in the history while the geometry snapshot retains
the alignment actually used by the constructed volumes.

Metadata is written through a temporary file; a write or rename failure stops
the run with an explicit error. The writer uses the header-only `nlohmann/json`
library, which is required at build time and adds no shared library dependency
for simulation jobs. Event branches and simulation defaults are unchanged.
The SD production pipeline additionally records `binning` and `timing` settings,
Geant4 version and command-line arguments. See the production workflow below.

## Output variables

Each run writes a ROOT file named `DREMTubesout_Run<runID>.root`. The output ntuple is named `DREMTubesout` and is filled once per event. Values are written in Geant4 internal units, so energies are in MeV and positions or distances are in mm unless stated otherwise. Signal variables are simulated detected photoelectron counts, abbreviated as p.e.

### Detector-response parameters

The parameters controlling the simulated detector response are not stored in the output ntuple. They are defined in the source code and can be changed before recompiling:

| Parameter group | Location | Description |
| --- | --- | --- |
| Fast scintillation and Cherenkov signal smearing | `src/DREMTubesSignalHelper.cc` | The fast readout model converts deposited energy or optical photons to p.e. with Poisson smearing. The scintillation signal uses `SmearSSignalPMT()` and `SmearSSignalSiPM()`, while the Cherenkov signal uses `SmearCSignalPMT()` and `SmearCSignalSiPM()`. |
| Light attenuation lengths | `include/DREMTubesSignalHelper.hh` | `fSAttenuationLength` and `fCAttenuationLength` set the scintillation and Cherenkov attenuation lengths used by `AttenuateSSignal()` and `AttenuateCSignal()`. |
| Birks correction in the fast signal | `src/DREMTubesSignalHelper.cc` | `ApplyBirks()` applies the Birks correction before scintillation smearing in the fast signal model. |
| Material and optical properties | `src/DREMTubesDetectorConstruction.cc` | Refractive indices and optical surfaces are used by Geant4 optical photon processes, in particular for Cherenkov photon production/transport and boundary handling. The scintillation yield, emission spectrum, material Birks constant, and SiPM optical-surface efficiency/reflectivity are defined there, but they do not set the fast readout p.e. variables written to the ntuple; those are controlled by `DREMTubesSignalHelper`. Full optical propagation for scintillation is not supported in this version. |

### Scalar event variables

| Variable | Units | Description |
| --- | --- | --- |
| `EnergyScin` | MeV | Total energy deposited in scintillating fibers by ionizing charged particles with non-zero step length. It is accumulated step-by-step in scintillating fiber volumes before converting the signal to p.e. |
| `EnergyCher` | MeV | Total energy deposited in Cherenkov fiber volumes. It is accumulated step-by-step in Cherenkov fiber volumes. |
| `NofPMTCherDet` | p.e. | Total Cherenkov signal detected in PMT-readout towers. It is the event sum of all entries in `VecCPMT`. |
| `NofPMTScinDet` | p.e. | Total scintillation signal detected in PMT-readout towers. It is the event sum of all entries in `VecSPMT`. |
| `EnergyDepCalo` | MeV | Energy deposited in the calorimeter. It is the sum of `VecTowerE` (steel tubes, fiber cladding and core of all towers) plus the energy deposited in the air of the calorimeter structure (gaps between the tubes inside the modules and the `Calorimeter`/`CalorimeterBox` envelopes; about 0.5 MeV for a 20 GeV electron). The world volume, preshower volumes, leakage counters (`leakbox`), truth-leakage absorber volumes, and the backscattering detector plane (`truthLeakFront`) are excluded. Invisible energy and energy escaping the detector (see `EscapedEnergyl`, `EscapedEnergyd`, `BackscatterEnergy`) are not included. |
| `PrimaryParticleEnergy` | MeV | Kinetic energy of the primary particle, saved from the primary track at its first step. |
| `PrimaryPDGID` | dimensionless | PDG particle ID of the primary particle. |
| `BackscatterEnergy` | MeV | Sum of the kinetic energies of all tracks crossing the backscattering detector plane `truthLeakFront` moving upstream along the calorimeter axis, regardless of particle species. The kinetic energy is evaluated at the boundary crossing, and each track is killed after being counted. |
| `EscapedEnergyl` | MeV | Sum of kinetic energies of tracks entering the lateral truth-leakage absorber volume `leakageabsorberl`; the track is killed after being counted. |
| `EscapedEnergyd` | MeV | Sum of kinetic energies of tracks entering the longitudinal/downstream truth-leakage absorber volume `leakageabsorberd`; the track is killed after being counted. |
| `PSEnergy` | MeV | Total energy deposited in the preshower scintillator and lead volumes (if included in the simulation inside include/DREMTubesGeoPar.hh). |
| `PrimaryX` | mm | Primary-particle x position saved from the primary track at its first step. |
| `PrimaryY` | mm | Primary-particle y position saved from the primary track at its first step. |
| `NofSiPMScinDet` | p.e. | Total scintillation signal detected in SiPM-readout fibers. It is the event sum of all entries in `VectorSignals`. |
| `NofSiPMCherDet` | p.e. | Total Cherenkov signal detected in SiPM-readout fibers. It is the event sum of all entries in `VectorSignalsCher`. |

### Vector event variables

The vector lengths depend on the geometry selected in `include/DREMTubesGeoPar.hh`. The parameters used by the output vectors are:

| Geometry parameter | Description |
| --- | --- |
| `NofmodulesX` | Number of module slots in the x direction of the calorimeter module grid. |
| `NofmodulesY` | Number of module slots in the y direction of the calorimeter module grid. |
| `modflag` | Map from grid slot to active tower ID. The array has `NofmodulesX*NofmodulesY` entries; values below zero leave a slot empty, while non-negative values are used as module copy numbers and tower IDs. |
| `NoModulesActive` | Number of active towers/modules in the selected geometry. This sets the length of tower-level vectors such as `VecTowerE`, `VecSPMT`, and `VecCPMT`. |
| `NoModulesSiPM` | Number of active modules read out with SiPMs. This sets the module factor in the SiPM fiber-vector length. |
| `SiPMMod` | List of tower IDs that are read out with SiPMs. The position of a tower ID in this list is used as `SiPMTower` when indexing `VectorSignals` and `VectorSignalsCher`. Towers not listed here are treated as PMT-readout towers for `VecSPMT` and `VecCPMT`. |
| `NofFiberscolumn` | Number of fiber/tube columns in a module. |
| `NofFibersrow` | Number of fiber/tube rows in a module. Even rows are scintillating fibers and odd rows are Cherenkov fibers in the current placement logic. |
| `NoFibersTower` | Number of scintillating or Cherenkov fibers of one type in a module, defined as `NofFiberscolumn*NofFibersrow/2`. This sets the number of SiPM channels per SiPM-readout module for each signal type. |
| `NofLeakCounterLayers` | Number of leakage-counter layers on each lateral side. The leakage-counter vector length is `4*NofLeakCounterLayers+1`, including the downstream tail-catcher counter. |
| `PreShowerIn` | Enables or disables construction of the preshower volumes. If disabled, `PSEnergy` remains zero. |
| `LeakageCounterIn` | Enables or disables construction of the `leakbox` leakage counters. If disabled, `VecLeakCounter` is still created but remains zero. |
| `TruthLeakageIn` | Enables or disables the truth-leakage absorber volumes used by `EscapedEnergyl` and `EscapedEnergyd`. If disabled, those variables remain zero. |
| `BackscatterIn` | Enables or disables the backscattering detector plane (`truthLeakFront`) used by `BackscatterEnergy`. If disabled, `BackscatterEnergy` remains zero. **Note**: if the backscattering detector is active and `PreShowerIn` is enabled, the PreShower detector won't measure the contribution of backscattered particles, since they are killed before reaching the PreShower counter. |
| `moduleZ` | Longitudinal length of each calorimeter module and of the fibers inside it. |
| `irot` | Selects the orientation used when placing the module grid; it swaps the module x/y footprint used for calorimeter sizing and module placement. |

| Variable | Length | Units | Description |
| --- | ---: | --- | --- |
| `VectorSignals` | `NoModulesSiPM*NoFibersTower` | p.e. | Scintillation signal per SiPM-readout fiber. For each ionizing charged-particle step in a scintillating fiber, the deposited energy is Birks-corrected, converted to p.e. using a Poissonian smearing term, attenuated with scintillation attenuation length, and added at index `SiPMTower*NoFibersTower + SiPMID`. |
| `VectorSignalsCher` | `NoModulesSiPM*NoFibersTower` | p.e. | Cherenkov signal per SiPM-readout fiber. For optical photons in Cherenkov fibers undergoing total internal reflection, the signal is sampled with a Poissonian smearing term, attenuated with Cherenkov attenuation length, and added at index `SiPMTower*NoFibersTower + SiPMID`. |
| `VecTowerE` | `NoModulesActive` | MeV | Energy deposited in the tubes of each active tower, indexed by tower ID. For every scintillating and Cherenkov tube it includes the steel absorber tube (`Abs_Scin_fiber`, `Abs_Cher_fiber`), where most of the energy is deposited, and the fiber cladding and core. The air between the tubes is not included (it is counted only in `EnergyDepCalo`). |
| `VecSPMT` | `NoModulesActive` | p.e. | Scintillation signal per PMT-readout tower. It uses the same Birks correction, Poisson smearing, and attenuation as `VectorSignals`, but is filled only for towers that are not mapped to SiPM readout. |
| `VecCPMT` | `NoModulesActive` | p.e. | Cherenkov signal per PMT-readout tower. It uses the same Poisson smearing and attenuation as `VectorSignalsCher`, but is filled only for towers that are not mapped to SiPM readout. |
| `VecLeakCounter` | `4*NofLeakCounterLayers+1` | MeV | Energy deposited in leakage-counter `leakbox` volumes, indexed by leakage-counter copy number. For each layer, entries are ordered from the upper counter and then clockwise around the calorimeter: up, right, down, left. The first `4*NofLeakCounterLayers` entries correspond to the lateral counters, grouped by layer, and the final entry corresponds to the downstream tail catcher. |



<!--How to:-->
## How to

### Rotate and shift calorimeter
Note: the test-beam simulated platform can be shifted in x and y directions as in the actual configuration. The platform can also rotate around its center (the horizontal rotation). The housing containing the calorimeter can the lifted up from its back side creating a spin around its front face (the vertical rotation). By default, such parameters are set to zero. They are configurable via the UI macro card before the run is initialized as:
   ```
   /tbgeo/xshift <> [<Unit>]
   /tbgeo/yshift <> [<Unit>]
   /tbgeo/horizrot <> [<Unit>]
   /tbgeo/vertrot <> [<Unit>]
   ```

### Build, compile and execute on Mac/Linux
The build requires `nlohmann/json` version 3.2.0 or later, including its CMake
package configuration. For a nonstandard installation, pass
`-Dnlohmann_json_DIR=/path/to/share/cmake/nlohmann_json` to CMake.

1. git clone the repo
   ```sh
   git clone https://github.com/DRCalo/HidraSim.git
   ```
2. source Geant4 env
   ```sh
   source /relative_path_to/geant4-v11.3.1-install/bin/geant4.sh
   ```
3. cmake build directory and make (using geant4-v11.3.1)
   ```sh
   mkdir build; cd build/
   cmake -DGeant4_DIR=/absolute_path_to/geant4-v11.3.1-install/lib64/Geant4-11.3.1/ relative_path_to/DREMTubes/
   make
   ```
4. execute (example with DREMTubes_run.mac macro card, 2 thread, FTFP_BERT physics list and no optical propagation)
   ```sh
   ./DREMTubes -m DREMTubes_run.mac -t 2 -pl FTFP_BERT
   ```
Parser options
   * -m macro.mac: pass a Geant4 macro card (example -m DREMTubes_run.mac available in source directory and automatically copied in build directory) 
   * -t integer: pass number of threads for multi-thread execution (example -t 3, default t=2)
   * -pl Physics_List: select Geant4 physics list (example -pl FTFP_BERT)
   * -opt FullOptic: boolean variable to switch on (true) the optical photon propagation in fibers (example -opt true, default false) -> NOTE: Not available any longer

### Build, compile and execute on lxplus and machines with CVMFS (ALMA9)
1. git clone the repo
   ```sh
   git clone git clone https://github.com/DRCalo/HidraSim.git
   ```
2. cmake, build directory and make (using geant4-v11.3.1, check for gcc and cmake dependencies for other versions)
   ```sh
   mkdir build; cd build/
   source /cvmfs/sft.cern.ch/lcg/views/LCG_106b/x86_64-el9-gcc11-opt/setup.sh
   cmake3 -DGeant4_DIR=/cvmfs/geant4.cern.ch/geant4/11.3/x86_64-el9-gcc11-optdeb-MT/lib64/Geant4-11.3.0/ ../
   make (-jN)
   ```
3. execute (example with DREMTubes_run.mac macro card, 2 threads and FTFP_BERT physics list)
   ```sh
   ./DREMTubes -m DREMTubes_run.mac -t 2 -pl FTFP_BERT
   ```

### Build, compile and execute on local machine using vscode devcontainer

1. git clone the repo
   ```sh
   git clone https://github.com/lopezzot/DREMTubes.git
   cd DREMTubes
   ```

2. configure `.env` file
   ```sh
   cp .devcontainer/.env.example .devcontainer/.env
   ```
   in this new file edit the `GEANT4_DATASETS_HOST_PATH` variable with the path on your local machine where you want to store the Geant4 datasets (example: `GEANT4_DATASETS_HOST_PATH=$HOME/geant4-datasets`).

3. open the folder with vscode and open the devcontainer
   ```sh
   code .
   ```
   and click on "Reopen in container" when prompted, or open the command palette and search for "Dev Containers: Reopen in Container". This will build the docker image and start the container.

At this point you have an environment set up with Geant4 and all the needed dependencies. You should follow instructions in the terminal to build and execute the code.

### Submit a job with HTCondor on lxplus -> To be tested after Geant4-11
1. git clone the repo
   ```sh
   git clone https://github.com/lopezzot/DREMTubes.git
   ```
2. prepare execution files (example with Geant4.10.07_p01, DREMTubes_run.mac, 2 threads, FTFP_BERT physics list)
    ```sh
    mkdir DREMTubes-build; cd DREMTubes-build
    mkdir error log output
    cp ../../DREMTubes/scripts/DREMTubes_lxplus_10.7.p01.sh .
    source DREMTubes_lxplus_10.7.p01.sh
    ```
3. prepare for HTCondor submission (example with Geant4.10.07_p01, DREMTubes_run.mac, 2 threads, FTFP_BERT physics list)
    ```sh
    cp ../../DREMTubes/scripts/DREMTubes_HTCondor_10.7.p01.sh .
    export MYHOME=`pwd`
    echo cd $MYHOME >> DREMTubes_HTCondor_10.7.p01.sh
    echo $MYHOME/DREMTubes -m $MYHOME/DREMTubes_run.mac -t 2 >> DREMTubes_HTCondor_10.7.p01.sh
    cp ../../DREMTubes/scripts/DREMTubes_HTCondor.sub .
    sed -i '1 i executable = DREMTubes_HTCondor_10.7.p01.sh' DREMTubes_HTCondor.sub
    ```
4. submit a job
   ```sh
   condor_submit DREMTubes_HTCondor.sub 
   ```
5. monitor the job
   ```sh
   condor_q
   ```
   or (for persistency)
   ```sh
   condor_wait -status log/*.log
   ```

<!--My quick Geant4 installation-->
## My quick Geant4 installation
Here is my standard Geant4 installation (example with Geant4.10.7.p01) starting from the unpacked geant4.10.07.tar.gz file under the example path "path/to".

1. create build directory alongside source files
      ```sh
   cd /path/to
   mkdir geant4.10.07-build
   cd geant4.10.07-build
   ```
2. link libraries with CMAKE (example with my favourite libraries)
   ```sh
   cmake -DCMAKE_INSTALL_PREFIX=/Users/lorenzo/myG4/geant4.10.07_p01-install \
   -DGEANT4_INSTALL_DATA=ON -DGEANT4_USE_QT=ON -DGEANT4_BUILD_MULTITHREADED=ON \
   -DGEANT4_USE_GDML=ON ../geant4.10.07.p01
   ```
3. make it
   ```sh
   make -jN
   make install
   ```


## Light generation, thinning and digitization

Build the [SiPM digitizer](digitization/README.md) separately or configure
the Geant4 build with `-DWITH_SIPM_DIGITIZER=ON`. Run each simulation in a
fresh directory because run IDs restart at zero. From the repository root,
generate a sample once and try two different responses on the same showers.

```sh
mkdir -p build/production
(cd build/production && ../DREMTubes -m ../../DREMTubes_run.mac -t 4)
input=build/production/DREMTubesout_Run0.root
python3 digitization/run_pipeline.py run "$input" --output-dir analysis/default
python3 digitization/run_pipeline.py run "$input" --config digitization/config_hidra.json --output-dir analysis/hidra
```

1. **Geant4** samples unattenuated photoelectrons (PE) at each step. The
   sensitive detector (SD) merges contributions in the same fibre and
   production-time, arrival-time and distance bin. Only positive counts are stored.
2. **Postprocessing** selects the target yield and attenuation for each
   readout from the JSON configuration. Each PE survives with probability
   `(target yield / generated yield) × attenuation`. One binomial draw per bin
   implements both effects before merging arrivals.
3. **Digitization** sends the surviving PE and arrival times to SimSiPM.
   PMTs retain the tower totals and threshold crossing times from postprocessing.

| SD branch | Independent Poisson draw in Geant4 |
| --- | --- |
| `DREMTScin.nDetectedPE` | Mean of 20 × Birks-corrected visible MeV per charged step |
| `DREMTCher.nDetectedPE` | Mean of 0.50 per trapped optical photon |

The stepping action independently samples and attenuates the legacy response
at 9.5 PE/MeV and 0.153 PE per trapped photon. It fills `VectorSignals`,
`VectorSignalsCher`, `VecSPMT` and `VecCPMT` for comparison. Their totals,
truth and `BackscatterEnergy` remain available in the simulation tree.

The SD uses a separate random engine seeded with 12345, run ID and event ID.
Geant4 calls the SD first, then the legacy stepping action. Both read the same
boundary status. The stepping action terminates fibre photons after the legacy
response, even when the SD draw is zero. Both directions of total internal
reflection are accepted.

Each occupied bin keeps `TowerID`, `CellID`, `ProductionTimeBin`,
`ArrivalTimeBin` and `DistanceBin`. Time bins are 0.1 ns over 0–100 ns.
Distance bins are 10 mm over 0–2500 mm. Indices 0 and N+1 denote underflow
and overflow. Keep the matching `.metadata.json` alongside the ROOT file.

Arrival time is `production_time + n * distance / c`, measured along the
local fibre axis to the positive-z end. Scintillation uses the charged step
midpoint and n=1.59. Cherenkov uses the photon creation point and time and
n=1.49. Exponential scintillation delay and angular Cherenkov drift remain
commented in `src/DREMTubesCalorimeterSD.cc`. Update timing metadata and
regenerate the simulation if enabling those alternatives.
