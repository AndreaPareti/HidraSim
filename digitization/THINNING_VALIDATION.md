# Thinning validation at 10 GeV

The test used 320 electrons and 320 positive pions in the central TB2026 geometry.
For each beam, all 31 simulation branches outside the sparse SD collections
matched the lightweight reference by event ID, including both legacy SiPM
vectors, PMT vectors, backscatter and truth. This checks that the independent
SD sampling preserves the transport and legacy response.

## Simulation storage

Measured ROOT file size in decimal kB per event, including common branches
and file overhead. The sidecar and digitized outputs are separate.

| Sample | Direct Hidra | Direct default | Thinning input | Offline energy and photons |
| --- | ---: | ---: | ---: | ---: |
| Electrons | 5.83 | 6.58 | 7.92 | 14.92 |
| Positive pions | 6.20 | 6.82 | 8.13 | 14.30 |

The 20 / 0.50 input averaged 1,094 occupied bins per electron and 878 per
pion. The offline reference from the preceding lightweight branch stored
binned Birks-corrected MeV and trapped photon counts.

## Mean PE per shower before digitization

The following totals combine PMTs and SiPMs with attenuation enabled at
3670 mm for scintillation and 3809 mm for Cherenkov. The default configuration
targets 9.5 PE/MeV throughout. Hidra targets 6 for PMTs and 4.5 for SiPMs.
Both target 0.153 PE per trapped Cherenkov photon. The references use direct
step Poisson draws at the target yields or the original offline converter.

| Beam | Target | Light | Thinned | Direct | Offline |
| --- | --- | --- | ---: | ---: | ---: |
| Electron | Default | Scintillation | 1227.86 | 1230.58 | 1226.22 |
| Electron | Default | Cherenkov | 303.72 | 303.30 | 302.90 |
| Electron | Hidra | Scintillation | 584.16 | 589.75 | 586.22 |
| Electron | Hidra | Cherenkov | 302.68 | 303.81 | 305.47 |
| Pion | Default | Scintillation | 1087.63 | 1086.22 | 1089.09 |
| Pion | Default | Cherenkov | 210.45 | 209.24 | 209.85 |
| Pion | Hidra | Scintillation | 565.43 | 570.57 | 567.17 |
| Pion | Hidra | Cherenkov | 210.57 | 209.43 | 209.51 |

We also tested attenuation disabled and shorter lengths of 1800 / 2000 mm.
Across the 24 combinations of beam, light, target and attenuation, the largest
absolute differences of sample means were as follows.

| Quantity | Against direct | Against offline |
| --- | ---: | ---: |
| Total PE | 1.09% | 0.92% |
| Active SiPM fibres | 1.30% | 0.89% |
| Summed SiPM charge after digitization | 1.43% | 0.89% |

The standard deviation of paired PE differences divided by the square root
of the sum of the two means ranged from 0.90 to 1.11 against direct sampling.
The expected ratio for independent Poisson noise on matched showers is one.
In every digitized event, the sum of the input PE across SiPM channels
equalled the postprocessed SiPM total.

## Interpreting the differences

The largest standardized total PE difference was in the Hidra electron
scintillation sample at nominal lengths. Thinning gave 0.95% fewer PE than
direct sampling, or 3.23 standard errors of the paired difference. The
conditional mean from the stored high-yield bins was 585.52 PE, close to the
585.80 PE expectation from the original visible energy. Repeating the direct
reference with independent sampling gave 586.46 PE, reducing the difference
to 0.39% (1.22 standard errors). The repeat's largest total PE difference was
1.18% for pion scintillation at the shorter lengths.

These are finite-sample checks. The scans reuse showers and stored PE, so
the comparisons are correlated. They do not establish a precision bound at
other energies. All simulation modes emitted the same Geant4 material
property and optical boundary warnings. This study compares readout methods
on common transport.
