"""Compare SiPM settings on matched raw pion runs and a shared e+/e- reference.

From the repository root, with the digitizer built and requirements-sdana.txt installed:

python3 analysis/compare_sipm_response.py \
    --configs digitization/config.json digitization/config_hidra.json \
    --pions build/test_pions/DREMTubesout_Run*.root \
    --reference build/production/tb2026_20261210_221431/electrons/DREMTubesout_Run2.root \
    --output-dir build/my-scan

Use a fresh output directory for each scan. --summarize-only reads the existing
digitized files under <output-dir>/<config stem>/ and its calibration/ subdirectory.
The reported spread of event responses is a sample standard deviation, with no fit
or event cuts. The calibration is a one-point estimate for comparing settings.
"""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys

import awkward as ak
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot
from uproot.source.file import MemmapSource
from uproot.source.futures import TrivialExecutor

PIPELINE = Path(__file__).resolve().parents[1] / "digitization/run_pipeline.py"
SIGNALS = {"Scin": ("scintillation", "pe_per_MeV"), "Cher": ("cherenkov", "pe_per_photon")}


def read_run(path, config, reference):
    with uproot.open(path, handler=MemmapSource, decompression_executor=TrivialExecutor(),
                     interpretation_executor=TrivialExecutor()) as file:
        stored = json.loads(file["parameters/PipelineConfiguration"].member("fTitle"))
        metadata = json.loads(file["parameters/SimulationMetadata"].member("fTitle"))
        expected = dict(config, output=config["output"].copy())
        if metadata.get("readout", {}).get("smearing") == "step":
            expected["output"].setdefault("keep_processed", False)
        if stored != expected:
            raise ValueError(f"{path} has different settings than the supplied JSON")
        sim, digi = file["DREMTubesout"], file["digitized"]
        truth = sim.arrays(["EventID", "PrimaryPDGID", "PrimaryParticleEnergy",
                            "PrimaryX", "PrimaryY", "EnergyDepCalo"], library="np")
        ids = truth["EventID"]
        if len(ids) < 2 or len(np.unique(ids)) != len(ids) or not np.array_equal(
                ids, digi["EventID"].array(library="np")):
            raise ValueError(f"Missing, duplicate or unaligned events in {path}")
        pdg = np.unique(truth["PrimaryPDGID"])
        energies = np.unique(truth["PrimaryParticleEnergy"])
        if (len(pdg) != 1 or abs(pdg[0]) != (11 if reference else 211)
                or len(energies) != 1 or not 0 < energies[0] < np.inf):
            raise ValueError(f"Unexpected beam in {path}")
        totals = {}
        for signal in SIGNALS:
            for branch in ("SiPM.charge", "SiPM.nDetectedPE", "PMT.nDetectedPE"):
                name = signal + branch
                values = ak.to_numpy(ak.sum(digi[name].array(), axis=1))
                if not np.all(np.isfinite(values)):
                    raise ValueError(f"Nonfinite {name} in {path}")
                totals[name] = values
        return float(energies[0]) / 1000, metadata, truth, totals


def calibrate(config, energy, totals):
    # Express SiPM charge in PMT-equivalent PE before combining the two readouts.
    # This accounts for unequal light yields and the measured charge per input PE.
    post = config["postprocess"]
    factors = {}
    for signal, (kind, key) in SIGNALS.items():
        pmt, sipm = post["pmt"][kind], post["sipm"][kind]
        pe = totals[signal + "SiPM.nDetectedPE"].mean()
        charge = totals[signal + "SiPM.charge"].mean()
        if min(pe, charge, pmt[key], sipm[key]) <= 0:
            raise ValueError(f"Cannot calibrate {signal} with zero yield or reference signal")
        scale = (pe / charge) * (pmt[key] / sipm[key])
        per_gev = (charge * scale + totals[signal + "PMT.nDetectedPE"].mean()) / energy
        factors[signal] = (scale, per_gev)
    return factors


def compare(args):
    rows, calibrations, matched = [], {}, {}
    for source in args.configs:
        label = source.stem
        folder = args.output_dir / label
        config = json.loads(source.read_text())
        if not args.summarize_only:
            folder.mkdir(parents=True)
            command = [sys.executable, str(PIPELINE), "run", "--config", str(source)]
            subprocess.run(command + [str(args.reference), "--events", str(args.reference_events),
                                       "--output-dir", str(folder / "calibration")], check=True)
            subprocess.run(command + [str(p) for p in args.pions] +
                           ["--output-dir", str(folder)], check=True)
        refs = list((folder / "calibration").glob("digi_*.root"))
        pions = sorted(folder.glob("digi_*.root"))
        if len(refs) != 1 or not pions:
            raise ValueError(f"Expected one calibration and at least one pion file in {folder}")
        seen = set()
        for path in refs + pions:
            reference = path == refs[0]
            energy, metadata, truth, totals = read_run(path, config, reference)
            key = (reference, energy)
            if key in seen:
                raise ValueError(f"Duplicate beam energy in {folder}")
            seen.add(key)
            previous, events = matched.setdefault(key, (metadata, truth))
            if previous != metadata or any(not np.array_equal(events[k], v) for k, v in truth.items()):
                raise ValueError(f"Simulation or event mismatch at {path}")
            if reference:
                factors = calibrate(config, energy, totals)
                calibrations[label] = dict(reference=str(path.resolve()), energy_GeV=energy,
                                           events=len(truth["EventID"]), config=config,
                                           factors={s: dict(pmt_pe_per_charge=a, pmt_pe_per_GeV=b)
                                                    for s, (a, b) in factors.items()})
                continue
            row = dict(config=label, energy_GeV=energy, events=len(truth["EventID"]))
            responses = {}
            for signal, (scale, per_gev) in factors.items():
                charge = totals[signal + "SiPM.charge"]
                row[signal + "_mean_sipm_charge_PE"] = charge.mean()
                row[signal + "_mean_pmt_PE"] = totals[signal + "PMT.nDetectedPE"].mean()
                responses[signal] = (charge * scale + totals[signal + "PMT.nDetectedPE"]) / (per_gev * energy)
            responses["DR"] = (responses["Scin"] - args.chi * responses["Cher"]) / (1 - args.chi)
            for name, response in responses.items():
                row[name + "_mean_E_over_beam"] = response.mean()
                row[name + "_sd_E_over_beam"] = response.std(ddof=1)
            row["source"] = str(path.resolve())
            rows.append(row)
        if label == args.configs[0].stem:
            expected = seen
        elif seen != expected:
            raise ValueError(f"Different beam energies for {label}")
    return sorted(rows, key=lambda row: row["energy_GeV"]), calibrations


def save(args, rows, calibrations):
    out = args.output_dir
    with (out / "response.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    (out / "calibration.json").write_text(json.dumps(dict(chi=args.chi, scans=calibrations), indent=2) + "\n")
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
    for label in calibrations:
        points = [row for row in rows if row["config"] == label]
        x = np.array([p["energy_GeV"] for p in points])
        axes[0, 0].plot(x, [p["Scin_mean_sipm_charge_PE"] for p in points] / x, "o-", label=label)
        for ax, name in zip(axes.flat[1:], ("Scin", "Cher", "DR")):
            ax.errorbar(x, [p[name + "_mean_E_over_beam"] for p in points],
                        yerr=[p[name + "_sd_E_over_beam"] / np.sqrt(p["events"]) for p in points],
                        fmt="o-", capsize=3)
    for ax, title in zip(axes.flat, ("Scintillation SiPM charge", "Scintillation", "Cherenkov",
                                     f"Dual readout  ·  χ = {args.chi:g}")):
        ax.set_title(title, loc="left")
        ax.grid(axis="y", alpha=0.25)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_ylabel("Mean charge / beam energy [PE/GeV]" if ax is axes[0, 0] else "Mean reconstructed E / beam E")
    for ax in axes[1]:
        ax.set_xlabel("Pion beam energy [GeV]")
    ref = next(iter(calibrations.values()))
    fig.suptitle("Pion response across SiPM configurations", fontsize=17, y=0.98)
    fig.legend(loc="upper center", bbox_to_anchor=(0.5, 0.94), ncol=len(calibrations), frameon=False)
    fig.text(0.5, 0.018, f"Separate {ref['energy_GeV']:g} GeV electromagnetic calibrations  ·  "
             "Error bars show pion statistical uncertainty on the mean only.", ha="center")
    fig.tight_layout(rect=(0, 0.045, 1, 0.90), h_pad=2)
    fig.savefig(out / "response.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--configs", nargs="+", required=True, type=Path)
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--reference-events", type=int, default=500)
    parser.add_argument("--pions", type=Path, nargs="+")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--chi", type=float, default=0.33)
    parser.add_argument("--summarize-only", action="store_true")
    args = parser.parse_args()
    if not args.summarize_only and (not args.pions or not args.reference):
        parser.error("Provide --pions and --reference for a new scan")
    if len({c.stem for c in args.configs}) != len(args.configs) or not 0 <= args.chi < 1:
        parser.error("Use distinct configuration names and 0 <= chi < 1")
    save(args, *compare(args))
