# Timing export and event displays

From the repository root, use one final digitized output:

```sh
source sourcegeant.sh
python3 analysis/timing/make_event_displays.py \
  --input /path/to/digi_DREMTubesout_Run4.root \
  --events 20 --toa-min 16 --toa-max 24
```

This produces **both 2D and 3D PNGs** and a local `index.html` gallery. No separate
raw or processed ROOT file, JSON sidecar, or new digitization is needed. The
exporter reads `digitized`, simulation scalars in `DREMTubesout`, and embedded
`parameters/SimulationMetadata` from that single final file.

The default window is **16 <= channel ToA <= 24 ns**, including both boundaries.
All positive-input channels with finite ToA in the window are shown, for both
scintillation and Cherenkov, with SiPM fibres and PMT towers distinguished.
There is no top-ten cut. PE totals are all-time channel totals;
the window selects channels, rather than clipping their arrival histograms.
PMT ToA is a pre-sensor cumulative PE time; SiPM ToA is the digitized threshold
crossing. Empty selected events get empty displays.

In **3D**, point colour uses the measured SiPM waveform `charge` in single-PE
reference-area equivalents, and the PMT input PE count (`input` in the export,
`nDetectedPE` in ROOT). The colour scale is linear, starts at zero (or the lowest
value if negative), and spans the visible channels in both signal panels for
each event. SiPM channels without a finite charge are grey. Marker size follows
the total input PE in both views.

The **3D distance axis runs from 0 to 2500 mm**, with points outside this range
omitted from that view. In **2D**, all time-selected channels remain visible;
estimates **above 2500 mm are grey**, while other colours show ToA. The complete
estimated distances remain in `timing-channels.json`. No estimate is moved to
the display boundary. `summary.json` records the displayed 3D count and the
counts above 2500 mm and below zero separately.

`--events` selects the first N actual EventIDs in ascending order, independently
of multithreaded entry order (default 20). Use `--events -1` for all events.
`--toa-min` and `--toa-max` change the window. `--root` overrides the ROOT
executable; otherwise the matching digitizer build's ROOT runtime is preferred.
Python with Matplotlib and ROOT are required; Geant4 is not needed.

Outputs default to:

```text
analysis/event-displays/<input stem>/toa_16_24ns/
  timing-channels.json   # selected channels, embedded provenance, derived depths
  event-0000.png        # 2D transverse and longitudinal projections
  event-3d-0000.png     # 3D view within 0–2500 mm
  summary.json
  export.log
  index.html
```

Choose another destination with `--output-dir /path/to/displays`. Repeating a
command in the same destination replaces its generated display/export files;
the source ROOT file is always opened read-only. Source geometry and attenuation
settings are taken from the file, and attenuation is labelled on the figures.

## Meaning of the third coordinate

Digitized channels have measured transverse coordinates and ToA, but no unique
production-depth truth. The longitudinal coordinate is an **apparent distance
from the readout**. It assumes the recorded axial propagation model and a planar
shower front moving at the primary particle speed:

```text
d = (ToA - t_reference) / (n/c - Rzz/(beta*c))
t_reference = source_time + (Rzx*x + Rzy*y + Rzz*L/2 - source_z)/(beta*c)
```

The rotation, fibre length, refractive indices, and source position/time come
from embedded metadata. Current +Z electron/positron, charged-pion, and muon
point/transverse-plane beams are supported; unsupported models fail explicitly.
Shower, emission, and threshold delays are not corrected. Values outside [0,L]
remain in the export and 2D views. The wireframe/shaded interval marks the
physical calorimeter within the display range. Dot size follows
log(1 + total input PE), not deposited MeV.
PMTs are placed at their recorded-geometry tower centres.

## Export without plotting

```sh
root -l -b -q 'analysis/timing/ExportTiming.C("digitized.root","timing.json",20,16.,24.)'
```

This exports all time-selected channel measurements and metadata; apparent depth
is added by the display script. It does not need the `processed` tree even
inside the final file.

For **top-ten SiPM PE-arrival histograms**, enable `"keep_processed": true` in the digitizer `output` section. For these files, the existing exporter also has a
single-file interface:

```sh
root -l -b -q 'analysis/timing/ExportTopSiPM.C("digitized.root","top10.json","0,1,2")'
```

This reads the compact PE/time distributions retained in the final file's own
`processed` tree. It keeps all-time histograms and applies no ToA gate. The
four-argument paired-file call remains available for comparisons; the three-
argument call now means `(digitized file, output JSON, selected event IDs)`.

## Validation

```sh
python3 -m unittest discover -s tests -p test_event_displays.py -v
```

Tests cover digitized-only inputs without a processed tree, unordered EventIDs,
inclusive window edges, nonfinite ToAs, empty events, PMT centres, malformed
collections, source-file preservation, analytic depth inversion, PMT colour
values, and the 0–2500 mm 3D range. The pipeline layout regression also
checks that the new single-file top-ten export equals the paired-file result.
