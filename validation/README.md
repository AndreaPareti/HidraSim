# TB2026 validation before digitization

This workflow runs pre-SD SteppingAction, the thinning simulation with its calorimeter SD inactive, and the same simulation with its SD active. It checks every shared numerical branch by event ID. It then uses `hidra_digitize postprocess` to compare sampled PE with the original vectors. No waveforms or sensor charge enter these comparisons.

## Run

Use the repository root, an initialized SimSiPM submodule, the project's CMake dependencies, GNU patch, Git with the reference commits, and the packages in `analysis/requirements-sdana.txt`. On the local EL9 machine the reference environment is

```bash
source sourcegeant.sh
source "$HOME/sw/geant4-v11.3.1-install/bin/geant4.sh"
export Geant4_DIR="$HOME/sw/geant4-v11.3.1-install/lib64/cmake/Geant4"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 validation/test_validation.py
python3 validation/run_validation.py --profile smoke --threads 22
python3 validation/run_validation.py --profile pilot --threads 22
```

| Profile | Energy points in GeV | Events per particle and energy |
|---|---|---|
| smoke | 10, 20, 40 | 8 for technical checks only |
| pilot | 10, 20, 40, 80 | 320, with 1,000 at 40 GeV |
| full | 5, 10, 20, 30, 40, 60, 80, 100, 120 | 2,000 electrons and 10,000 positive pions |

The full production command is `python3 validation/run_validation.py --profile full --threads 22`. Each profile runs both particles, three attenuation settings and three readout modes. The full campaign needs substantial CPU time. Use `--simulate-only` to stop after simulation. Repeat the command without that flag for postprocessing and analysis.

The default location is `build/validation/<profile>`. Override it with `--campaign PATH`. Use a separate directory for each configuration. Repeat the same command after interruption. Completed particle scans and processed runs are verified by SHA-256 and reused. An interrupted simulation reruns that particle's energy sequence to preserve run IDs and random streams. A changed input or executable requires a fresh campaign. Run a single driver at a time in a worktree since the isolated reference build directories are shared.

## Regenerate measurements

The following commands use the saved raw and processed ROOT files. Run in order after the simulations and postprocessing finish. The final two scripts can also refresh figures independently from the saved numerical products.

```bash
campaign=build/validation/pilot
python3 validation/compare_stepping.py --campaign "$campaign"
python3 validation/compare_signals.py --campaign "$campaign"
python3 validation/compare_fibres.py --campaign "$campaign"
python3 validation/analyze_response.py --campaign "$campaign"
```

Open `RESULTS.md` in the campaign. It links the figures, raw equality report, per-fibre data, readout statistics, calibration, Gaussian fits and trend fits. Each particle folder also contains compressed NumPy event arrays ordered by EventID, per-channel and per-tower CSVs at every energy and 40 GeV correlation matrices. Within a signal array the three columns are SiPM, PMT and total. Individual fibre columns follow `selection.json`. CSV shifts, resolutions and occupancies are fractions. Figures and the report use percentages where indicated.

## Comparison design

- The pre-SD build starts at `b97037f`. It selects the existing TB2026 block, applies only the backscatter changes from `860872f` and adds an EventID column. For the other two lengths only the two active SignalHelper constants change. Inspect `build/validation/{before,candidate}/<setting>/changes.patch` and `build.json` for the exact adjustments, source hashes and binary identity. The nominal candidate is the current worktree. The Geant4 command `/hits/inactivate /DREMTubes/CalorimeterSD` disables the detector after initialization. Empty sparse output is checked.
- The beam is a 40 mm square along world +z at (7.5, −7.5, −3500) mm. Platform shifts use the actual fibre front at local z = −1250.18 mm with horizontal and vertical angles −2.5° and +2.5°. The same five nearest S and five nearest C entrances in the SiPM map are used throughout. The nominal 40 GeV sample requires at least 100 nonzero events per fibre when there are at least 1,000 events.
- The S/C attenuation lengths are 3670/3809, 6500/9000 and 100000/100000 mm for both sensor types. The long setting retains finite attenuation. The generated yields are 20 PE/MeV and 0.50 PE/photon. Targets are 9.5 and 0.153. The independent expectation uses the bin midpoint, physical flow edges and all arrival bins. The conditional pull is the sum of sampled minus expected PE divided by the square root of the summed binomial variance. The residual variance ratio is the sum of squared residuals divided by that same summed variance.
- Technical failures stop analysis. A successful process exit does not imply statistical equivalence. Mean and sample SD/mean shifts are evaluated using 3,000 paired bootstrap replicas, conditional on the common legacy calibration. The intervals are pointwise. Compatibility with zero and inclusion in the ±1% mean or ±3% relative resolution margins are separate columns. The ten individual fibres have lower statistics than the summed readouts.
- Each attenuation setting uses the mean legacy 20 GeV electron PE per GeV, separately for SiPM S, SiPM C, total S and total C. The same factors are applied to both reconstructions and both species. The legacy 20 GeV response therefore equals one by construction. The combined estimators use the full calorimeter. Gaussian core fits reuse the electron scan implementation, including its 30-event threshold, iterative ±2σ fits, covariance and nonnegative stochastic and constant terms. Gaussian shift panels are descriptive. The bootstrap verdicts refer to full-sample moments.

The same showers recur across attenuation settings. Do not count them as independent measurements. Geant4 warning counts are retained for comparison. The checks measure relative readout behaviour on common transport and cannot establish the correctness of the optical physics model.
