# HiDRa Analysis

This directory contains the shared geometry header and the standard ROOT macro
used to analyze HidraSim simulation ntuples.

## Check the sensitive detector against SteppingAction

`PostProcess.C` reconstructs photoelectrons (PE) from the sparse calorimeter
sensitive detector (SD) bins before sensor digitization. It runs with ROOT
(C++17) and the `nlohmann/json.hpp` header. It needs no Geant4 build, SimSiPM
or digitization sources.

Run from the repository root with the simulation ROOT file and its matching
`DREMTubesout_Run0.metadata.json` sidecar in the same directory.

```bash
root -l -b -q 'analysis/PostProcess.C("DREMTubesout_Run0.root")'
root -l -b -q 'analysis/PostProcess.C("DREMTubesout_Run0.root", "check.root", 392117)'
```

The optional arguments are the output path and a nonzero random seed. The
defaults are `processed_Run0.root` in the working directory and `12345`.
Choose a new output name for each run. Existing files are protected.

The macro reads the time and distance axes from each event and the geometry,
generated yields (`readout`) and SteppingAction response (`signal_helper_defaults`)
from the sidecar. For each occupied bin it draws the surviving count from a
binomial distribution with probability
`(target yield / generated yield) * exp(-distance / attenuation length)`.
Attenuation is enabled for both readouts. Distance uses bin centres and clamps
flow bins to the edges. Arrival times include the centres of the two flow bins.
The random stream follows input entry order, scintillation before Cherenkov,
then stored cell order within each signal.

| Output | Contents |
|---|---|
| `processed` | EventID, six PE totals, active SiPM fibre IDs and coordinates in mm, sparse counts and arrival times in ns, and PMT tower counts and first arrival times at 1 PE. Quiet PMTs have zero PE and NaN time. |
| `comparison` | EventID and paired `Step` and `SD` values for `SiPMScin`, `PMTScin`, `TotalScin`, `SiPMCher`, `PMTCher` and `TotalCher`. The reference sums the original SiPM and PMT vectors from the same entry. |
| `plots/` | For each signal, an overlay canvas, both PE histograms, a correlation histogram and the SD minus SteppingAction residuals. |
| `parameters/` | Simulation metadata and effective postprocessing settings as JSON in the titles of two `TNamed` objects. |

### Interpreting the comparison

The two readouts sample PE independently for the same shower. Compare their
distributions and paired mean differences. Individual events will fluctuate.
The summary prints the mean and RMS of each distribution, the mean difference
in PE, its standard error (sample standard deviation of the paired differences
divided by the square root of the event count), and the percentage shift
relative to the SteppingAction mean. Undefined values are shown as NaN.

For example, the nominal TB2026 pilot used 10, 20, 40 and 80 GeV electrons
and positive pions, with 320, 320, 1,000 and 320 events per particle. With
seeds 392117–392120 for electrons and 392217–392220 for pions in energy order,
the total scintillation and Cherenkov mean shifts were all below 0.28% in
magnitude. For 40 GeV electrons the total scintillation shift was +0.205%
(paired bootstrap 95% interval +0.074% to +0.339%). Two component means also
had intervals excluding zero, SiPM scintillation at 40 GeV for electrons
(+0.206%) and PMT scintillation at 80 GeV for pions (+0.249%). All 48
intervals for shifts in relative resolution (standard deviation divided by
mean) included zero. These pointwise intervals come from the separate pilot
analysis using 3,000 paired bootstrap replicas. The macro itself reports
standard errors.

## Standard Simulation Analysis

`HidraAna.C` is the general analysis macro for HidraSim simulation ntuples.
It reads the simulation output tree, reconstructs the calorimeter response, and
produces ROOT histograms for the requested beam energy.

The workflow is:

1. Open the input ROOT file and read the `DREMTubes` simulation tree.
2. Load the detector geometry from `HidraGeo.h`.
3. Loop over events and accumulate PMT tower signals and SiPM fiber signals.
4. Convert scintillation and Cherenkov SiPM photoelectron yields to energy.
5. Reconstruct SiPM channel positions from the simulation vector index.
6. Fill calorimeter maps, SiPM coordinate maps, energy histograms, and optional
   event-display histograms.

Inputs:

- Beam energy, passed as the first macro argument.
- HidraSim ROOT ntuple, passed as the second macro argument.
- Geometry constants from `HidraGeo.h`.

Outputs:

- A ROOT histogram file named from the input energy, for example `hidra10.root`.
- Energy-response histograms for scintillation, Cherenkov, and combined signals.
- Calorimeter tower maps and SiPM coordinate maps.
- Optional event-display histograms written at the configured event interval.

Typical usage from this directory:

```bash
root -l -b -q 'HidraAna.C(energy, "input.root")'
```

The macro uses `HidraGeo.h` for the detector geometry constants. SiPM channels
are decoded from the simulation vector index using the same convention used when
the SiPM copy numbers are assigned in the Geant4 geometry. The resulting SiPM
coordinates are filled in the simulation coordinate system.

Generated ROOT files, logs, summaries, compiled ROOT dictionaries, and plots are
analysis outputs and should normally not be committed.

## TB25 Analysis

TB25-specific analysis files live in `tb25_analysis/`. See
`tb25_analysis/README.md` for the TB25 workflow, mapping inputs, and configurable
analysis switches.


## Offline pipeline

Follow the [digitization guide](../digitization/README.md) to build the
processor and run either or both stages. The final ROOT file has two or three
trees aligned by `EventID`. Read simulation truth from `DREMTubesout`,
optional photoelectron arrival bins from `processed` and channel charges, timing and
PMT signals from `digitized`. See the [branch units](../digitization/README.md#units).

## Digitized energy analysis

`HidraSDana.py` analyses final offline-pipeline ROOT files. By default it reads
`ScinSiPM.charge` and `CherSiPM.charge`, expressed in single-PE reference-area
equivalents after sensor response and waveform integration. PMTs use
`ScinPMT.nDetectedPE` and `CherPMT.nDetectedPE`; PMT response is still a PE-level
approximation. Use `--sipm-observable nDetectedPE` for the PE-level reference
analysis, or set `"sipm_observable": "nDetectedPE"` in the analysis JSON config.
That SiPM observable includes all input arrivals before sensor response and
waveform-window cuts. Missing selected branches are errors, without fallback.
Charge may be fractional or negative due to noise; finite values are retained.
Every stored channel contributes, and empty events remain in the sample. No
timing, threshold, or containment event cuts are applied.

Requirements: Python 3.9+, NumPy, SciPy, Matplotlib, uproot 5, and Awkward 2.
This analysis runs without ROOT/PyROOT, Geant4, or the digitizer executable.
From the repository root:

```bash
python3 -m pip install -r analysis/requirements-sdana.txt
python3 analysis/HidraSDana.py \
  analysis/digi_DREMTubesout_Run0.root \
  analysis/digi_DREMTubesout_Run1.root
```

Supply explicit files for the desired energy scan. The script discovers beam
energies and particle PDG IDs from `DREMTubesout`, converts the simulation's MeV
to GeV, and plots particle species separately. Several energy/species points
inside one file are supported. Each point can come from only one supplied file;
duplicate particle/energy points are errors. Select the intended digitization
when repeated pipeline outputs exist. Truth and digitized entry counts and
entry-by-entry `EventID` must match; unordered EventIDs are supported.

### Calibration and dual readout

Four fixed conversion factors independently calibrate S/C and SiPM/PMT signals.
SiPM factors use single-PE charge equivalents/GeV in the default charge mode,
and PE/GeV in `nDetectedPE` mode. PMT factors always use PE/GeV. The historical
`*_pe_per_gev` option names are retained. The default reconstructed energies are

```text
S = sum(ScinSiPM.charge) / sipm_s_pe_per_gev
  + sum(ScinPMT.nDetectedPE)  / pmt_s_pe_per_gev
C = sum(CherSiPM.charge) / sipm_c_pe_per_gev
  + sum(CherPMT.nDetectedPE)  / pmt_c_pe_per_gev
E_DR = (S - chi*C) / (1 - chi)

f_event = 1 - (EscapedEnergyl + EscapedEnergyd) / PrimaryParticleEnergy
f_mean = mean(f_event) at each particle/beam-energy point
E_DR_corrected = E_DR / f_mean
```

The legacy numerical starting values remain **116.755** for both S factors,
**29.654** for both C factors, and **chi = 0.38**, with units determined above.
These are not a new charge calibration. Validate the calibration
for the selected observable and samples before interpreting absolute response or
linearity. The script never derives conversion factors from each energy point.
Override factors directly with `--sipm-s-pe-per-gev`, `--sipm-c-pe-per-gev`,
`--pmt-s-pe-per-gev`, `--pmt-c-pe-per-gev`, and `--chi`, or use a JSON file:

```json
{
  "sipm_observable": "charge",
  "sipm_s_pe_per_gev": 116.755,
  "sipm_c_pe_per_gev": 29.654,
  "pmt_s_pe_per_gev": 116.755,
  "pmt_c_pe_per_gev": 29.654,
  "chi": 0.38,
  "output_dir": "results"
}
```

Pass it with `--config calibration.json`. Command-line values override the
configuration. Configured output paths are relative to the configuration file;
command-line paths are relative to the working directory. Factors must be
finite and positive, and `0 <= chi < 1`.

The containment correction uses simulation truth for lateral **and** downstream
escaped energy, averaged over all events in the point. It is an energy-dependent
sample correction. The script rejects explicitly disabled truth-leakage
recording, missing leakage branches, or an average containment outside `(0, 1]`.
If metadata cannot confirm recording was enabled, the report warns that it uses
the stored leakage branches without that verification.

### Fits and results

S, C, and raw dual-readout responses receive Gaussian core fits using 100-bin
histograms covering every event. Starting from the histogram peak and the
16th–84th percentile width, the fit interval is updated to ±2 sigma for up to
five iterations. Count-weighted least squares uses bin errors
`sqrt(max(count, 1))`. A fit requires at least 30 events and six occupied core
bins. Failed fits retain their histograms, sample moments, and failure status;
they are excluded from linearity and resolution trends.

The corrected dual-readout histogram edges, Gaussian mean, sigma, and covariance
are scaled from the raw result. Consequently the two dual-readout **sigma/mean
resolutions coincide exactly**. The correction changes their linearity. Fit
uncertainties are conditional on the sample's fixed containment factor; its
descriptive standard error is reported separately. Resolution uncertainties
include the fitted mean–sigma covariance.

Plots show fitted mean/beam energy versus beam energy, and sigma/mean versus
`1/sqrt(E_beam)`. With at least three valid distinct energies, resolutions are
fitted to `sqrt(a*a/E_beam + b*b)` with nonnegative stochastic and constant terms.
For fewer energies, only points and error bars are drawn.

Each invocation creates a new timestamped directory under `analysis/sd-analysis/`;
use `--output-dir /path/to/results` to change the parent directory. Existing
results are preserved. Artifacts include:

- `HidraSDana.root`: per-particle/energy histograms `s`, `c`, `dr`, and
  `dr_corrected`, a `fit_results` TTree, and the complete JSON `analysis_summary`.
  Gaussian fits are stored as numerical parameters and covariance in the
  summaries. ROOT histogram directory names retain the full energy precision.
- `summary.csv`: one row per particle/energy/estimator, including fit parameters,
  errors, covariance, fit range, chi-square, resolution, and sample moments.
- `summary.json`: settings, input provenance, containment statistics, Gaussian
  fit diagnostics, resolution-model fits, software versions, and warnings.
  Report schema 2 records `signal_branches`, per-signal `signal_units`, and
  `mean_signals` (replacing the count-specific `mean_detected_pe`). The ROOT
  summary embeds the same information. CSV/ROOT fit rows and plots identify the
  selected SiPM observable.
  Unavailable numerical results use JSON `null` and empty CSV fields; the ROOT
  numeric table uses NaN for these fields.
- `response_*.pdf/.png`: distributions and Gaussian fits at each point.
- `linearity_pdg_*.pdf/.png` and `resolution_pdg_*.pdf/.png`: energy-scan plots.

Run the dedicated scientific and ROOT I/O tests with:

```bash
python3 -m unittest discover -s tests -p test_sd_analysis.py -v
```

## Explicit SiPM electron-scan analysis

[`analyze_electron_scan.py`](analyze_electron_scan.py) compares waveform charge
with detected PE, calibrates both at 20 GeV, measures timing, and fits the energy
resolution. Its seven numbered sections follow the calculations in that order.
Signal names and intermediate variables are written out explicitly so the
physics can be followed directly in the code.

From the repository root:

```bash
source sourcegeant.sh
python3 analysis/analyze_electron_scan.py \
  --input-dir analysis/electrons_2000
```

The Python dependencies are the same as `requirements-sdana.txt`. Sourcing the
provided environment is convenient on this machine; the analysis itself needs
neither ROOT/PyROOT nor Geant4. `--input-dir` defaults to `analysis/electrons_2000`
relative to the script. Only the directory's immediate `digi_*.root` files are
read, so intermediate files under `processing/` are excluded.

Every file must contain one positive truth beam energy and one electron or
positron species. Energies come from `DREMTubesout.PrimaryParticleEnergy`, in
MeV, converted to GeV. Truth and digitized EventIDs must match entry by entry;
their numerical order is unrestricted. Duplicate energies/files and mixed
electron/positron scans are rejected. Only `DREMTubesout`, `digitized` and
embedded provenance are read. The internal `processed` tree is not required.

### Definitions

1. **Raw ratio:** sum `ScinSiPM.charge` and `ScinSiPM.nDetectedPE` over fibres
   within each event, then divide mean total charge by mean total PE at each
   energy; repeat for Cherenkov. This is a ratio of means, rather than a mean of
   event ratios. Empty events contribute zero totals; finite negative charge
   fluctuations are retained.
2. **20 GeV calibration:** determine four independent factors, each equal to
   its mean event signal at 20 GeV divided by 20. Divide event signals by their
   fixed factors to reconstruct GeV throughout the scan. Show both calibrated
   charge/PE ratios and mean reconstructed energy / truth energy. The 20 GeV
   points equal one by construction. The factors are printed and saved in
   `calibration.json`; 224 for scintillation and 54 for Cherenkov are reference
   yields, not imposed values. Charge uses single-PE waveform-area equivalents;
   `nDetectedPE` uses the input PE count before sensor response.
3. **Timing:** pool per-fibre `ScinSiPM.ToA` and `CherSiPM.ToA` with equal
   weight per fibre, keeping only finite times satisfying **10 < ToA < 30 ns**.
   Calculate the pooled arithmetic mean and the centre of the most populated
   **0.1 ns** histogram bin. All energies use the same edges; ties select the
   earliest bin and are recorded. These are absolute simulated threshold-crossing
   times. An empty selection has no reported mean or MPV.
   An additional **energy-weighted** version uses each fibre's calibrated charge
   energy, `energy_i = charge_i / charge_pe_per_gev`, with the respective S/C
   calibration. Its mean is `sum(energy_i * ToA_i) / sum(energy_i)`, pooled
   across fibres and events; its MPV is the centre of the 0.1 ns bin containing
   the largest summed energy. It uses the same strict timing window. Zero or
   negative charges receive no weight and are counted separately; the original
   unweighted timing and energy sums still retain their previous definitions.
   Since one positive calibration factor applies to a whole signal, it cancels
   from its normalized weighted mean and peak position. Histograms and summed
   weights are nevertheless saved in calibrated GeV. Zero total weight produces
   no mean or MPV; tied peaks select the earliest bin and are recorded.
   The full stored integrated charge weights each fibre; the timing window
   selects its ToA rather than clipping its waveform or individual PE arrivals.
4. **Resolution:** independently reconstruct S, C and **(S+C)/2 per event** for
   charge and PE. Fit each energy distribution with a 100-bin Gaussian core fit,
   starting from the histogram peak and 16th–84th percentile width. Update the
   ±2σ range for at most five iterations; use count errors `sqrt(max(count,1))`.
   At least 30 events and six occupied core bins are required. The plotted
   resolution is Gaussian **sigma / mean**, with its uncertainty propagated
   from the full mean–sigma covariance. Fit its energy dependence to
   `sqrt(a*a/E_truth_GeV + b*b)` with nonnegative stochastic and constant terms.
   At least three valid energy points are required for each trend fit.

The timing window applies only to timing. Energy reconstruction includes all
stored SiPM fibres and all events. PMTs, leakage corrections and dual-readout
coefficients are outside this analysis. Calibrations are held fixed when
propagating Gaussian fit uncertainties. Timing and response plots show
descriptive central values without statistical error bars; the MPV has 0.1 ns
bin granularity. Failed fits retain their histograms, sample moments and status,
and are omitted from resolution trends. Nonconverged but otherwise valid fits
are explicitly flagged; no sample-RMS substitute is used for a failed fit.

### Results and checks

Each invocation creates a new timestamped folder under
`analysis/electron-scan-results/`. Change the parent with
`--output-dir /path/to/results`. Open that folder's `index.html` for the seven
summary plots and expandable per-energy diagnostics. Every figure is saved as
both PNG and PDF.

The seven summary figures are `raw_charge_over_pe`, `calibrated_charge_over_pe`,
`calibrated_response`, `toa_vs_energy`, `toa_energy_weighted_vs_energy`,
`resolution_charge` and `resolution_pe`. `distributions/` contains S/C/average
energy fits and both unweighted and energy-weighted timing histograms.

Numerical outputs are `response.csv`, `timing.csv`, `gaussian_fits.csv`,
`resolution_models.csv`, `event_totals.csv`, `calibration.json` and `summary.json`.
The additional `timing_energy_weighted.csv` records the weighted mean and MPV,
summed selected energy, contributing fibres and selection/rejection counts.
Report schema 2 also saves the energy-weighted histograms and their definitions.
The JSON summary includes histogram bins, covariance matrices, fit ranges,
convergence and goodness of fit, selected/rejected timing counts, settings,
software versions, the script hash and each input's saved provenance. Missing
numerical results are JSON `null` or empty CSV cells. The model's stochastic
coefficient has units √GeV and its constant coefficient is dimensionless;
the plot legends express both as percentages.

```bash
python3 -m unittest discover -s tests -p test_electron_scan.py -v
```

The tests cover explicit sums, empty events, independent calibration, S–C
correlations, ratio-of-means semantics, strict timing boundaries and tied peaks,
Gaussian recovery, covariance propagation, stochastic/constant fits, ROOT
alignment, input preservation and complete plot/table generation.

## Electron-calibrated pion response and resolution

[`analyze_pion_scan.py`](analyze_pion_scan.py) is a standalone, explicitly
written analysis of final digitized pion runs. It reads all SiPM and PMT signals,
reuses the electron conversion factors, and calculates S, C and dual-readout
energies for each event. Its numbered sections expose the input reading,
reconstruction, Gaussian fits, plotting and numerical outputs directly.

From the repository root:

```bash
source sourcegeant.sh
python3 analysis/analyze_pion_scan.py \
  --input-dir analysis/pions_2000 \
  --electron-calibration analysis/electron-scan-results/analysis_2026-12-11_15-36-34/calibration.json \
  --chi 0.33
```

The electron-calibration file is an explicit required argument. The script
loads its four positive finite conversion factors and saves a snapshot and
source hash. It never derives new calibration factors from pions or silently
selects a newer electron analysis. The Python dependencies are the same as
`requirements-sdana.txt`; ROOT/PyROOT and Geant4 are not required.

### Reconstruction and truth

For each signal, sum its stored channels within an event. In GeV:

```text
S_charge = sum(ScinSiPM.charge) / scintillation_charge_pe_per_gev
         + sum(ScinPMT.nDetectedPE) / scintillation_detected_pe_per_gev
C_charge = sum(CherSiPM.charge) / cherenkov_charge_pe_per_gev
         + sum(CherPMT.nDetectedPE) / cherenkov_detected_pe_per_gev

S_PE = sum(ScinSiPM.nDetectedPE) / scintillation_detected_pe_per_gev
     + sum(ScinPMT.nDetectedPE) / scintillation_detected_pe_per_gev
C_PE = sum(CherSiPM.nDetectedPE) / cherenkov_detected_pe_per_gev
     + sum(CherPMT.nDetectedPE) / cherenkov_detected_pe_per_gev

DR_charge = (S_charge - chi * C_charge) / (1 - chi)
DR_PE     = (S_PE - chi * C_PE) / (1 - chi)
```

PMTs always use the electron **detected-PE factors**, including in charge mode;
only the SiPM observable and its conversion change between versions. Computing
dual readout event by event retains the S–C correlation. All events contribute,
including empty channel collections; finite negative charge or reconstructed
energies are retained. There are no timing or containment selections.

The truth beam energy is `PrimaryParticleEnergy / 1000`. Absorbed truth energy
is exactly `(PrimaryParticleEnergy - EscapedEnergyl - EscapedEnergyd) / 1000`,
with the stored MeV values converted to GeV. Its response curve is the arithmetic
mean of **absorbed energy / beam energy over all events**. Absolute absorbed
energy and both escaped components are also saved per event. Truth absorption
is a comparison only: it is not used to correct reconstructed energies or fit
chi. Truth fractions outside [0,1] are reported without clipping or dropping
events. Missing or disabled truth-leakage recording is an input error.

### Plots and uncertainties

- `linearity_charge.png/.pdf` and `linearity_pe.png/.pdf` show S, C and DR
  **Gaussian fitted means / truth beam energy**, together with the full-sample
  absorbed-truth fraction. Reconstructed error bars use the fitted-mean
  uncertainty; the truth curve uses its standard error of the mean.
- The response range defaults to **0.5–1.1**, with dashed references at **0.99,
  1 and 1.01**. Override it with `--y-min` and `--y-max`.
- `resolution_charge.png/.pdf` and `resolution_pe.png/.pdf` show Gaussian
  **sigma / mean** for S, C and DR, versus truth beam energy in GeV. Each curve
  is fitted to `sqrt(a*a/E_beam_GeV + b*b)` with nonnegative stochastic and
  constant terms. Gaussian mean–sigma covariance is included in the point
  uncertainties. Calibration factors and chi are held fixed.

Energy distributions use 100-bin histograms and iterative ±2σ Gaussian core
fits, initialized from the histogram peak and the 16th–84th percentile width,
for at most five iterations. The minimum is 30 events and six occupied core
bins; bin-count errors are `sqrt(max(count,1))`. A resolution-model fit requires
three valid distinct energies. Failed Gaussian fits are excluded from both
fitted-response and resolution curves, preserving histograms, sample moments
and failure reasons; there is no mean/RMS fallback. Valid fits reaching the
iteration limit remain explicitly flagged in the summary and distributions.

### Files and checks

`--input-dir` defaults to the script's `pions_2000` sibling directory; only its
immediate `digi_*.root` files are read. Beam energy and pion PDG ID come from
truth, not filenames. Each file must be monoenergetic, with one charged-pion
species. Duplicate energies/files, mixed pion signs, invalid signals and
truth/digitized EventID mismatches are rejected. Numerical EventID order is
unrestricted. No internal `processed` tree or timing branches are required.

Every invocation creates a new timestamped directory under
`analysis/pion-scan-results/`; `--output-dir` changes the parent. Open its
`index.html` for the four summary figures and expandable per-energy Gaussian
diagnostics. Numerical outputs are `event_energies.csv`, `linearity.csv`,
`gaussian_fits.csv`, `resolution_models.csv`, `electron_calibration.json` and
`summary.json`. The summary records settings, chi, provenance, source hashes,
software versions, histogram bins, covariance, fit ranges, convergence and
goodness of fit. It retains arithmetic reconstructed means for comparison,
although the linearity curves use fitted means. Missing numerical results are
JSON `null` or empty CSV cells. Input ROOT and calibration files stay read-only.

```bash
python3 -m unittest discover -s tests -p test_pion_scan.py -v
```

Tests cover PMT conversion in both modes, independent SiPM scales, event-level
dual readout and correlations, chi validation, truth absorption, fitted-mean
linearity, covariance and resolution models, malformed inputs, input
preservation, plot reference lines and limits, and full output generation.

### Calibrated ROOT event files

Each pion-analysis invocation also writes one
`root/calibrated_DREMTubesout_RunN.root` per input run. Each is a complete copy
of its final digitized input, with all original trees and metadata retained,
plus an entry-aligned **`calibrated` TTree** and
`parameters/PionAnalysisMetadata`. The new tree uses the same event and channel
order as `digitized`, includes `EventID` and channel IDs, and stores:

- `ScinSiPM.energy_charge_gev`, `ScinSiPM.energy_pe_gev`, and their `CherSiPM`
  counterparts: calibrated per-fibre signals. The charge version uses the
  electron charge factor and the PE version uses the electron detected-PE factor.
- `ScinPMT.energy_pe_gev` and `CherPMT.energy_pe_gev`: calibrated tower signals,
  used in both reconstruction versions. Channel positions and original ToAs
  remain accessible in the preserved `digitized` tree.
- `scintillation_energy_charge_gev`, `cherenkov_energy_charge_gev`,
  `dual_readout_energy_charge_gev` and the corresponding `_pe_gev` branches:
  total event energies. Each dual-readout value uses **the fixed input chi**,
  `(S-chi*C)/(1-chi)`. The scalar `chi` and the saved analysis metadata record
  that value explicitly.
- `scintillation_barycentre_x_charge_mm`, `_y_charge_mm`, `_time_charge_ns`,
  and matching `cherenkov_` and `combined_` branches. Every quantity also has a
  `_pe_` version. Weights are positive calibrated channel energies from **both
  SiPM and PMT** readout. SiPM X/Y use the saved coordinates; PMT X/Y use tower
  centres reconstructed from the run's saved geometry. Coordinates are in the
  calorimeter-local frame, in mm. The combined barycentre pools S+C energies;
  it does not use signed dual-readout weights.
- Time barycentres use only finite ToAs satisfying **16 <= ToA <= 24 ns**,
  including both endpoints. The weighted mean is renormalized over that
  selection. The channel's full calibrated energy is its weight. SiPM ToA is
  a digitized threshold crossing, while PMT ToA is its stored cumulative-PE
  threshold time.
- `n_scintillation_sipm_above_10mev_charge` and
  `n_cherenkov_sipm_above_10mev_charge`, plus `_pe` versions: the numbers of
  SiPM fibre channels with calibrated energy **strictly greater than 0.010 GeV**.
  Counts have no timing cut. The threshold is not applied to barycentres or
  total energy reconstruction.

Spatial barycentres use all positive-energy channels, regardless of ToA. Time
and spatial barycentres each have selected-weight branches, for example
`scintillation_barycentre_time_energy_charge_gev`, and validity flags such as
`scintillation_barycentre_time_valid_charge`. An undefined barycentre has **NaN**
and `valid=false`, with zero selected weight. Negative calibrated charge remains
in the calibrated channel energies and event sums but has no barycentre weight.

The new channel arrays are standard ROOT TTree variable-length leaf arrays;
the preserved input branches retain their original ROOT types, including
`std::vector` branches. All event barycentres, selected weights, validity flags,
four threshold counts and chi are also appended to `event_energies.csv`, using
empty CSV cells for undefined barycentres. `summary.json` schema 2 lists the
ROOT outputs and the feature definitions. The HTML index links to each ROOT
file. Calibration values, their source hash, chi, units, the time window and
threshold conventions are stored inside each ROOT output as well.
