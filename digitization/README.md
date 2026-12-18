# From sensitive detector hits to SiPM signals

Use [run_pipeline.py](run_pipeline.py) to run both stages or either stage alone.
All offline response settings live in [config.json](config.json). You can change
them between runs without recompiling. Geant4 records both sensitive detector
(SD) hits and its own fast response. Only the SD hits enter offline processing.
The fast response remains available for comparison.

## Build once

Run these commands from the HidraSim repository root with Git, CMake 3.16+,
a C++17 compiler, ROOT, nlohmann_json 3.9+ and Python 3.9+ available.

```sh
git submodule update --init --recursive
cmake -S digitization -B build/digitization -DCMAKE_BUILD_TYPE=Release
cmake --build build/digitization -j4
ctest --test-dir build/digitization --output-on-failure
```

You can also configure the main Geant4 build with `-DWITH_SIPM_DIGITIZER=ON`.
For a different build location, set `HIDRA_DIGITIZE` to the path of the
`hidra_digitize` executable. Keep its generated `root-runtime.json` beside it
so the wrapper can find the matching ROOT libraries.

## Run

```sh
# Both stages in one event loop
python3 digitization/run_pipeline.py run build/DREMTubesout_Run0.root --output-dir results

# Save the photoelectrons (PE) and stop
python3 digitization/run_pipeline.py postprocess build/DREMTubesout_Run0.root --output-dir pe

# Try new sensor settings using exactly the same PE
python3 digitization/run_pipeline.py digitize pe/processed_Run0.root --output-dir sensors

# Replay a final file that retained its processed tree
python3 digitization/run_pipeline.py digitize results/digi_DREMTubesout_Run0.root --output-dir repeat

# Check an existing file
python3 digitization/run_pipeline.py validate results/digi_DREMTubesout_Run0.root
```

* Pass several inputs to process a batch. Use `--events 10` to test the first
  ten events per file. The default processes every entry.
* Add `--keep-intermediate` to `run` to save the PE file and digitize it in a second pass.
* Use `--config study.json` to select an edited copy of the complete settings.
* Keep the simulation's `.metadata.json` beside its ROOT file. For a single
  input you can also supply its matching metadata with `--metadata`. The
  wrapper can read embedded `parameters/SimulationMetadata` when available.
  Both generation yields and the original geometry are required.

Outputs default to `analysis/`. Each input gets a `processing/Run0/` directory
(or the corresponding run label) with stage logs and a `processing.json`
record of the effective settings, versions and file paths. Repeated names get
a timestamp. Use `--overwrite` only to replace recorded outputs from the same
source. The wrapper validates each output before publishing it. Inputs stay intact.

## Choose the response

| Section of config.json | Controls |
| --- | --- |
| `postprocess.pmt` and `postprocess.sipm` | Independent scintillation and Cherenkov yields, attenuation switches and lengths |
| `postprocess` | Random seed and cumulative PMT threshold in PE |
| `sipm_simulation` | Sensor seed, waveform threshold in PE and separate sensor properties for each signal |
| `output` | Retain SD hits, enable diagnostics and choose how many waveforms to save per signal per event |

### 1. Generate unattenuated PE in Geant4

The sensitive detector applies Birks quenching and samples scintillation
PE at 20 PE per visible MeV. Each trapped Cherenkov photon gives a Poisson
draw with mean 0.50. The `readout` object records `step_seed`,
`scin_pe_per_MeV` and `cher_pe_per_photon`. The legacy response has separate
settings in `signal_helper_defaults`.

Use simulation files from this branch. Older PE files lack explicit SD yields
and older energy-deposit files require the original offline converter.

### 2. Thin PE and apply attenuation

Choose the target yields in `postprocess.pmt` and `postprocess.sipm`.
Each has separate `scintillation` and `cherenkov` settings.

| Configuration | PMT PE/MeV | SiPM PE/MeV | PMT PE/photon | SiPM PE/photon |
| --- | ---: | ---: | ---: | ---: |
| [config.json](config.json) | 9.5 | 9.5 | 0.153 | 0.153 |
| [config_hidra.json](config_hidra.json) | 6.0 | 4.5 | 0.153 | 0.153 |

For each occupied bin the postprocessor reads the unattenuated count
`N` from `DREMTScin.nDetectedPE` or `DREMTCher.nDetectedPE` and uses the
tower map to select the readout. It calculates

```text
thinning    = target yield / generated yield
attenuation = exp(-distance_mm / attenuation_length_mm) if enabled, otherwise 1
surviving   = Binomial(N, thinning × attenuation)
```

For example, a SiPM scintillation target of 4.5 retains 4.5/20 = 22.5%
on average before attenuation. The target must lie between zero and the
generated yield, inclusive. Use the same input ROOT file to scan settings.
Scans share the original Geant4 fluctuations.

Attenuation starts **off** in all four combinations. Set `attenuation_enabled`
to `true` independently for each. The supplied lengths are 3670 mm for
scintillation and 3809 mm for Cherenkov. Distances use the bin centre,
with underflow and overflow mapped to the nearest physical edge. One draw
combines both probabilities before merging contributions from different
distances. Zero and unit survival require no random draw.

PMTs sum arrivals by tower. Their time is the first bin reaching
`pmt_threshold_pe`. Quiet towers have zero counts and a NaN time.
SiPMs retain the arrival bins of each active fibre. To change yields,
attenuation or the PMT threshold, rerun postprocessing from the simulation PE. The `digitize`
command reuses the saved PE and PMT response and inherits their settings.

### 3. Digitize the surviving PE

[SiPMSimulation.cc](src/SiPMSimulation.cc) feeds the detected PE into SimSiPM
with photon detection efficiency disabled. Each active fibre gets its own
random stream. Charge integrates the whole acquisition window and uses a
single-PE reference area. ToA and ToT describe the first pulse above threshold.
PE outside the window still count towards the input totals.

In either `sipm_simulation.scintillation` or `sipm_simulation.cherenkov`,
set `dark_counts.enabled` and/or `cross_talk.enabled` to `true` to include
these effects. Adjust `rate_hz` and `probability` for your device. Dark
counts are simulated only on fibres present in the PE input. Delayed
cross-talk requires cross-talk. After-pulsing and a slow pulse component
also have separate switches. These effects start disabled. The supplied
noise and cross-talk values are examples for sensor studies.

Set `output.debug` to `true` for per-channel diagnostics including lost PE,
dark counts, cross-talk, after-pulses, integral and peak. Set
`waveforms_per_type` above zero to save sample arrays and their offsets.

## Output files

`postprocess` writes `processed_Run0.root` with the full PE tree.
`run` and `digitize` write `digi_<input basename>.root`. All trees align by `EventID`.

Final files default to `DREMTubesout` and `digitized`. The six PE
totals live in `digitized` in this layout (schema 6, `ProcessedTreeLayout=none`).
For replay or top-ten arrival histograms, add `"keep_processed": true` inside
`output` in your configuration. Alternatively, `run --keep-intermediate`
saves a separate PE file for replay.

| Tree | Contents |
| --- | --- |
| `DREMTubesout` | Simulation branches including the legacy response. Only `DREMTScin.*` and `DREMTCher.*` are omitted by default. |
| `processed` | Six PE totals plus per-fibre arrays of PE counts and arrival times. Standalone PE files also store channel identities, coordinates and PMT data. |
| `digitized` | SiPM channel identifiers, coordinates, input PE, charge, ToA and ToT plus unchanged PMT counts and times. |

In the optional processed tree, for fibre index `i`, `nDetectedPE[i][j]` counts arrivals at `ToA[i][j]`.
In a final file the matching `TowerID[i]`, `FiberID[i]`, `x[i]` and `y[i]`
are in `digitized`. Enable `output.keep_sd_info` to retain the unattenuated SD collections.
A saved file that omitted them cannot restore them.

The ROOT directory `parameters/` records `SimulationMetadata`,
`PipelineConfiguration`, `PostProcessConfiguration`, and, for final files,
`DigitizerConfiguration`. Schema 5 marks the PE layout as `full` or `compact`
in `ProcessedTreeLayout`. Schema 4 full files with current branch names can
also be digitized.

### Units

| ROOT branches | Units and meaning |
| --- | --- |
| `ScinSiPM.x`, `ScinSiPM.y`, `CherSiPM.x`, `CherSiPM.y` | mm in the detector sensor plane |
| SiPM `*.ToA` in `processed` | ns, absolute simulation arrival-bin centres |
| PMT `*.ToA` in standalone `processed` | ns, cumulative-PE threshold times. Final files store these only in `digitized` |
| SiPM `*.ToA`, `*.ToT` in `digitized` | ns, absolute first-pulse threshold-crossing time and first continuous time above threshold |
| PMT `*.ToA` in `digitized` | ns, unchanged cumulative-PE threshold time |
| `*.nDetectedPE`, `TotalScin`, `TotalCher`, `SiPMScin`, `SiPMCher`, `PMTScin`, `PMTCher` | Detected PE counts, including every stored arrival bin |
| `*.charge`, `DebugTotalScinCharge`, `DebugTotalCherCharge` | Single-PE reference-area equivalents (PE), generally non-integer after sensor response |
| `Debug*.integral` | PE·ns, the waveform amplitude integrated over time |
| `Debug*.peak`, `Debug*.waveformSamples` | PE-equivalent waveform amplitude |
| `DebugSignalWindowStart` | ns in the absolute simulation time frame |
| `ModuleID`, `TowerID`, `FiberID`, event IDs, waveform offsets | Dimensionless indices |

## Check against the Geant4 fast response

Use a Geant4 file with both SD and legacy branches and have ROOT available in the shell.

```sh
python3 digitization/cross_validate_attenuation.py build/DREMTubesout_Run0.root
python3 digitization/tests/test_cross_validation.py
```

The diagnostic reruns postprocessing with the simulation's recorded legacy
yields and attenuation lengths. It leaves the production configuration intact.
It writes a ROOT file, PDF, summary plot and processing record under
`analysis/`. The comparison reports statistical agreement per module.

For each module the expected processed count is the sum of `N × p` over SD
bins, conditional on their stored counts. The reported `processed_binomial_pull`
divides the observed minus expected total by the square root of the summed
variance `N × p × (1 − p)`. The comparison with the independently sampled
legacy readout uses paired shower differences.

See the [10 GeV validation results](THINNING_VALIDATION.md) for the comparison with direct sampling and offline conversion.
