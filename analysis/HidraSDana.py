#!/usr/bin/env python3
"""Analyse SiPM waveform charge and PMT photoelectrons in final HiDRa ROOT files.

Usage: python3 analysis/HidraSDana.py INPUT.root [INPUT2.root ...]
Requires Python 3.9+, numpy, scipy, matplotlib, uproot 5 and awkward 2.
Run with --help for calibration options. No ROOT/PyROOT runtime is required.
"""

import argparse
import copy
import csv
from dataclasses import dataclass
from datetime import datetime
import json
import math
import os
from pathlib import Path
import sys
import warnings

try:
    import awkward as ak
    import numpy as np
    import scipy
    from scipy.optimize import OptimizeWarning, curve_fit
    import uproot
    from uproot.source.file import MemmapSource
    from uproot.source.futures import TrivialExecutor
except ImportError as error:
    raise SystemExit(
        f"Missing analysis dependency: {error}. Install with "
        "python3 -m pip install -r analysis/requirements-sdana.txt"
    ) from error


BRANCHES = {
    "sipm_s": "ScinSiPM.charge", "sipm_c": "CherSiPM.charge",
    "pmt_s": "ScinPMT.nDetectedPE", "pmt_c": "CherPMT.nDetectedPE",
}
TRUTH_BRANCHES = ("EventID", "PrimaryPDGID", "PrimaryParticleEnergy",
                  "EscapedEnergyl", "EscapedEnergyd")
DEFAULTS = {"sipm_s_pe_per_gev": 116.755, "sipm_c_pe_per_gev": 29.654,
            "pmt_s_pe_per_gev": 116.755, "pmt_c_pe_per_gev": 29.654, "chi": 0.38}
ESTIMATORS = ("s", "c", "dr", "dr_corrected")
LABELS = {"s": "Scintillation", "c": "Cherenkov", "dr": "Dual readout",
          "dr_corrected": "Dual readout / mean containment"}
COLORS = {"s": "#D55E00", "c": "#0072B2", "dr": "#009E73", "dr_corrected": "#AA4499"}
BINS, CORE_SIGMAS, MAX_ITERATIONS, MIN_ENTRIES = 100, 2.0, 5, 30
CHUNK_ENTRIES = 1000


def signal_branches(calibration):
    observable = calibration.get("sipm_observable", "charge")
    if observable not in ("charge", "nDetectedPE"):
        raise ValueError("sipm_observable must be charge or nDetectedPE")
    return {**BRANCHES, "sipm_s": "ScinSiPM." + observable,
            "sipm_c": "CherSiPM." + observable}


def signal_units(calibration):
    return {key: "single-PE reference-area equivalents" if branch.endswith(".charge") else "PE"
            for key, branch in signal_branches(calibration).items()}


@dataclass
class Response:
    counts: np.ndarray
    edges: np.ndarray
    moments: dict
    fit: dict


@dataclass
class Sample:
    source: str
    pdg: int
    energy_gev: float
    entries: int
    containment: dict
    mean_signals: dict
    responses: dict

    def summary(self):
        return dict(source=self.source, pdg=self.pdg, energy_gev=self.energy_gev,
                    entries=self.entries, containment=self.containment,
                    mean_signals=self.mean_signals,
                    responses={key: dict(moments=value.moments, fit=value.fit)
                               for key, value in self.responses.items()})


def parser():
    result = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    result.add_argument("inputs", nargs="+", type=Path, help="explicit final digitized ROOT files")
    result.add_argument("--config", type=Path, help="JSON calibration/settings; CLI overrides it")
    result.add_argument("--output-dir", type=Path, help="parent of a new analysis directory")
    result.add_argument("--sipm-observable", choices=("charge", "nDetectedPE"),
                        help="SiPM observable: charge (default), or input nDetectedPE")
    for key in BRANCHES:
        unit = ("single-PE charge equivalents/GeV in charge mode, PE/GeV in nDetectedPE mode"
                if key.startswith("sipm_") else "PE/GeV")
        result.add_argument("--" + key.replace("_", "-") + "-pe-per-gev", type=float,
                            help=f"{key} conversion [{unit}], default "
                                 f"{DEFAULTS[key + '_pe_per_gev']}")
    result.add_argument("--chi", type=float, help="dual-readout coefficient, default 0.38")
    return result


def settings(args):
    value = dict(DEFAULTS)
    config_directory = Path.cwd()
    if args.config:
        config_directory = args.config.expanduser().resolve().parent
        with args.config.expanduser().open() as stream:
            config = json.load(stream)
        if not isinstance(config, dict):
            raise ValueError("configuration must be a JSON object")
        unknown = set(config) - set(DEFAULTS) - {"output_dir", "sipm_observable"}
        if unknown:
            raise ValueError("unknown configuration settings: " + ", ".join(sorted(unknown)))
        value.update(config)
    value["sipm_observable"] = args.sipm_observable or value.get("sipm_observable", "charge")
    signal_branches(value)  # Validate the selected observable before reading inputs.
    for key in DEFAULTS:
        override = getattr(args, key)
        if override is not None:
            value[key] = override
        number = value[key]
        if (isinstance(number, bool) or not isinstance(number, (int, float))
                or not math.isfinite(number)):
            raise ValueError(f"{key} must be a finite number")
        if key == "chi":
            if not 0 <= number < 1:
                raise ValueError("chi must satisfy 0 <= chi < 1")
        elif number <= 0:
            raise ValueError(f"{key} must be positive [PE/GeV]")
        value[key] = float(number)
    if args.output_dir is not None:
        destination = args.output_dir.expanduser()
    elif "output_dir" in value:
        if not isinstance(value["output_dir"], str) or not value["output_dir"]:
            raise ValueError("output_dir must be a nonempty path string")
        destination = Path(value["output_dir"]).expanduser()
        if not destination.is_absolute():
            destination = config_directory / destination
    else:
        destination = Path(__file__).resolve().parent / "sd-analysis"
    value["output_dir"] = str(destination.resolve())
    return value


def sum_detected_pe(values, branch):
    """One event total from each flat per-channel PE vector, retaining zeros."""
    if values.layout.purelist_depth != 2:
        raise ValueError(f"{branch}: expected one flat PE vector per event")
    flat = ak.to_numpy(ak.flatten(values, axis=1), allow_missing=False)
    if (flat.dtype.kind not in "iuf" or not np.isfinite(flat).all()
            or np.any(flat < 0) or np.any(flat != np.floor(flat))):
        raise ValueError(f"{branch}: detected PE counts must be finite nonnegative integers")
    return ak.to_numpy(ak.sum(ak.values_astype(values, np.float64), axis=1),
                       allow_missing=False)


def sum_charge(values, branch):
    """Sum finite continuous charge, retaining negative noise fluctuations and zeros."""
    if values.layout.purelist_depth != 2:
        raise ValueError(f"{branch}: expected one flat charge vector per event")
    flat = ak.to_numpy(ak.flatten(values, axis=1), allow_missing=False)
    if flat.dtype.kind not in "iuf" or not np.isfinite(flat).all():
        raise ValueError(f"{branch}: charge must contain finite real values")
    return ak.to_numpy(ak.sum(ak.values_astype(values, np.float64), axis=1),
                       allow_missing=False)


def reconstruct(totals, calibration):
    s = (totals["sipm_s"] / calibration["sipm_s_pe_per_gev"]
         + totals["pmt_s"] / calibration["pmt_s_pe_per_gev"])
    c = (totals["sipm_c"] / calibration["sipm_c_pe_per_gev"]
         + totals["pmt_c"] / calibration["pmt_c_pe_per_gev"])
    dr = (s - calibration["chi"] * c) / (1 - calibration["chi"])
    if not all(np.isfinite(v).all() for v in (s, c, dr)):
        raise ValueError("conversion factors produce nonfinite reconstructed energies")
    return dict(s=s, c=c, dr=dr)


def gaussian(x, amplitude, mean, sigma):
    return amplitude * np.exp(-0.5 * ((x - mean) / sigma) ** 2)


def relative_resolution(mean, sigma, covariance):
    gradient = np.array([-sigma / mean**2, 1 / mean])
    variance = float(gradient @ np.asarray(covariance)[1:, 1:] @ gradient)
    return float(sigma / mean), math.sqrt(max(0.0, variance))


def failed_fit(reason):
    return dict(status=reason, amplitude=None, mean=None, mean_error=None, sigma=None,
                sigma_error=None, covariance=None, fit_low=None, fit_high=None,
                chi2=None, ndf=None, iterations=0, range_converged=False,
                resolution=None, resolution_error=None)


def fit_response(values):
    values = np.asarray(values, dtype=float)
    if values.ndim != 1 or not len(values) or not np.isfinite(values).all():
        raise ValueError("response must contain a nonempty finite vector of event energies")
    low, high = float(values.min()), float(values.max())
    padding = 0.05 * (high - low) if high > low else max(0.5, abs(low) * 0.05)
    counts, edges = np.histogram(values, bins=BINS, range=(low - padding, high + padding))
    n = len(values)
    rms = float(np.std(values))
    moments = dict(entries=n, mean=float(np.mean(values)), rms=rms,
                   mean_error=rms / math.sqrt(n),
                   rms_error=rms / math.sqrt(2 * (n - 1)) if n > 1 else None)
    response = Response(counts, edges, moments, failed_fit("insufficient_entries"))
    if n < MIN_ENTRIES:
        return response
    if high == low:
        response.fit = failed_fit("degenerate_distribution")
        return response
    centers = (edges[:-1] + edges[1:]) / 2
    center = float(centers[np.argmax(counts)])
    sigma = float(np.diff(np.quantile(values, [0.16, 0.84]))[0] / 2)
    sigma = sigma if sigma > 0 else rms
    parameters = np.array([float(counts.max()), center, sigma])
    converged = False
    try:
        for iteration in range(1, MAX_ITERATIONS + 1):
            fit_low, fit_high = center - CORE_SIGMAS * sigma, center + CORE_SIGMAS * sigma
            mask = (centers >= fit_low) & (centers <= fit_high)
            if np.count_nonzero(counts[mask]) < 6:
                response.fit = failed_fit("insufficient_core_bins")
                return response
            with warnings.catch_warnings():
                warnings.simplefilter("error", OptimizeWarning)
                fitted, covariance = curve_fit(
                    gaussian, centers[mask], counts[mask], p0=parameters,
                    sigma=np.sqrt(np.maximum(counts[mask], 1)), absolute_sigma=True,
                    bounds=([0, -np.inf, np.finfo(float).eps], [np.inf, np.inf, np.inf]),
                    maxfev=20000)
            converged = (abs(fitted[1] - center) <= 1e-3 * sigma
                         and abs(fitted[2] - sigma) <= 1e-3 * sigma)
            parameters = fitted
            center, sigma = float(fitted[1]), float(fitted[2])
            if converged:
                break
        if (not np.isfinite(parameters).all() or not np.isfinite(covariance).all()
                or np.any(np.diag(covariance) < 0) or not low <= center <= high
                or sigma > high - low):
            raise ValueError("invalid Gaussian parameters or covariance")
        if center <= 0:
            response.fit = failed_fit("nonpositive_fit_mean")
            return response
        resolution, error = relative_resolution(center, sigma, covariance)
        chi2 = float(np.sum((counts[mask] - gaussian(centers[mask], *parameters)) ** 2
                            / np.maximum(counts[mask], 1)))
        response.fit = dict(
            status="ok", amplitude=float(parameters[0]), mean=center,
            mean_error=float(np.sqrt(covariance[1, 1])), sigma=sigma,
            sigma_error=float(np.sqrt(covariance[2, 2])), covariance=covariance.tolist(),
            fit_low=float(fit_low), fit_high=float(fit_high), chi2=chi2,
            ndf=int(mask.sum() - 3), iterations=iteration, range_converged=bool(converged),
            resolution=resolution, resolution_error=error)
    except (RuntimeError, ValueError, OptimizeWarning, FloatingPointError) as error:
        response.fit = failed_fit("fit_failed")
        response.fit["message"] = str(error)
    return response


def scale_response(response, factor):
    """Scale a fitted distribution exactly; a common factor leaves sigma/mu fixed."""
    if not math.isfinite(factor) or factor <= 0:
        raise ValueError("response scale must be finite and positive")
    moments, fit = copy.deepcopy(response.moments), copy.deepcopy(response.fit)
    for key in ("mean", "rms", "mean_error", "rms_error"):
        if moments[key] is not None:
            moments[key] *= factor
    if fit["status"] == "ok":
        for key in ("mean", "mean_error", "sigma", "sigma_error", "fit_low", "fit_high"):
            fit[key] *= factor
        transform = np.diag([1, factor, factor])
        fit["covariance"] = (transform @ np.asarray(fit["covariance"]) @ transform).tolist()
    fit["method"] = "scaled_raw_dual_readout_fit"
    return Response(response.counts.copy(), response.edges * factor, moments, fit)


def read_provenance(root):
    provenance = {}
    for name in ("SimulationMetadata", "PostProcessConfiguration", "DigitizerConfiguration",
                 "DigitizerRandomSeed", "PipelineSchemaVersion", "DigitizerSchemaVersion", "ProcessedTreeLayout"):
        key = "parameters/" + name
        if key not in root:
            continue
        obj = root[key]
        if obj.has_member("fTitle"):
            value = obj.member("fTitle")
        elif obj.has_member("fVal"):
            value = obj.member("fVal")
        else:
            value = str(obj)
        if name in ("SimulationMetadata", "PostProcessConfiguration"):
            value = json.loads(value)
            if not isinstance(value, dict):
                raise ValueError(f"{key} must contain a JSON object")
        provenance[name] = value
    return provenance


def require_branches(tree, names):
    missing = set(names) - set(tree.keys())
    if missing:
        raise ValueError(f"{tree.name}: missing branches: {', '.join(sorted(missing))}")


def read_input(path, calibration):
    """Read the selected signal vectors and truth; reduce vectors in bounded chunks."""
    branches = signal_branches(calibration)
    pieces = {key: [] for key in (*TRUTH_BRANCHES, *branches)}
    # Avoid the asynchronous fsspec local-file reader, which stalls in some
    # installations. Memory mapping and synchronous executors also bound work.
    with uproot.open(path, handler=MemmapSource, decompression_executor=TrivialExecutor(),
                     interpretation_executor=TrivialExecutor()) as root:
        for name in ("DREMTubesout", "digitized"):
            if name not in root:
                raise ValueError(f"{path}: missing tree {name}")
        truth, digitized = root["DREMTubesout"], root["digitized"]
        require_branches(truth, TRUTH_BRANCHES)
        require_branches(digitized, ("EventID", *branches.values()))
        if truth.num_entries != digitized.num_entries:
            raise ValueError(f"{path}: mismatched truth/digitized entry counts")
        if not truth.num_entries:
            raise ValueError(f"{path}: empty input has no beam-energy point")
        provenance = read_provenance(root)
        enabled = provenance.get("SimulationMetadata", {}).get("geometry", {}).get(
            "truth_leakage_enabled")
        if enabled is False:
            raise ValueError(f"{path}: truth leakage recording is explicitly disabled")
        notices = [] if enabled is True else [
            "Truth leakage recording could not be verified from metadata; using stored leakage branches."]
        for start in range(0, truth.num_entries, CHUNK_ENTRIES):
            stop = min(start + CHUNK_ENTRIES, truth.num_entries)
            t = truth.arrays(TRUTH_BRANCHES, entry_start=start, entry_stop=stop, library="np")
            d = digitized.arrays(["EventID", *branches.values()], entry_start=start,
                                 entry_stop=stop, library="ak")
            if not np.array_equal(t["EventID"], ak.to_numpy(d["EventID"])):
                raise ValueError(f"{path}: EventID alignment mismatch in entries {start}:{stop}")
            for key, value in t.items():
                if value.ndim != 1 or value.dtype.kind not in "iuf" or not np.isfinite(value).all():
                    raise ValueError(f"{path}: {key} must contain finite numeric scalars")
                if key in ("EventID", "PrimaryPDGID") and np.any(value != np.floor(value)):
                    raise ValueError(f"{path}: {key} must contain integers")
                if key == "PrimaryParticleEnergy" and np.any(value <= 0):
                    raise ValueError(f"{path}: beam energies must be positive")
                if key.startswith("EscapedEnergy") and np.any(value < 0):
                    raise ValueError(f"{path}: escaped energies must be nonnegative")
                pieces[key].append(value)
            for key, branch in branches.items():
                reducer = sum_charge if branch.endswith(".charge") else sum_detected_pe
                pieces[key].append(reducer(d[branch], branch))
        entries = int(truth.num_entries)
    arrays = {key: np.concatenate(parts) for key, parts in pieces.items()}
    responses = reconstruct(arrays, calibration)
    samples = []
    points = sorted(set(zip(arrays["PrimaryPDGID"].tolist(), arrays["PrimaryParticleEnergy"].tolist())))
    for pdg, energy_mev in points:
        selected = ((arrays["PrimaryPDGID"] == pdg)
                    & (arrays["PrimaryParticleEnergy"] == energy_mev))
        lateral = arrays["EscapedEnergyl"][selected] / energy_mev
        downstream = arrays["EscapedEnergyd"][selected] / energy_mev
        fractions = 1 - lateral - downstream
        mean = float(fractions.mean())
        if not math.isfinite(mean) or not 0 < mean <= 1:
            raise ValueError(f"{path}: invalid average containment {mean} at {energy_mev / 1000:g} GeV")
        n = int(selected.sum())
        fits = {key: fit_response(value[selected]) for key, value in responses.items()}
        fits["dr_corrected"] = scale_response(fits["dr"], 1 / mean)
        samples.append(Sample(
            source=str(path), pdg=int(pdg), energy_gev=float(energy_mev / 1000), entries=n,
            containment=dict(mean=mean, rms=float(fractions.std()),
                             mean_error=float(fractions.std(ddof=1) / math.sqrt(n)) if n > 1 else None,
                             lateral_mean=float(lateral.mean()), downstream_mean=float(downstream.mean()),
                             minimum=float(fractions.min()), maximum=float(fractions.max()),
                             outside_physical_range=int(np.count_nonzero((fractions < 0) | (fractions > 1))),
                             truth_recording_verified=enabled is True),
            mean_signals={key: float(arrays[key][selected].mean()) for key in branches},
            responses=fits))
    stat = path.stat()
    record = dict(path=str(path), bytes=stat.st_size, mtime_ns=stat.st_mtime_ns,
                  entries=entries, provenance=provenance, warnings=notices)
    return record, samples


def resolution_model(energy, stochastic, constant):
    return np.sqrt(stochastic**2 / energy + constant**2)


def fit_resolution(energy, resolution, errors):
    energy, resolution, errors = (np.asarray(v, dtype=float) for v in (energy, resolution, errors))
    valid = (np.isfinite(energy) & np.isfinite(resolution) & np.isfinite(errors)
             & (energy > 0) & (resolution > 0) & (errors > 0))
    energy, resolution, errors = energy[valid], resolution[valid], errors[valid]
    result = dict(status="insufficient_energy_points", points=int(len(energy)), stochastic=None,
                  stochastic_error=None, constant=None, constant_error=None,
                  covariance=None, chi2=None, ndf=None)
    if len(np.unique(energy)) < 3:
        return result
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", OptimizeWarning)
            coefficients, covariance = curve_fit(
                resolution_model, energy, resolution, sigma=errors, absolute_sigma=True,
                p0=[float(np.median(resolution * np.sqrt(energy))), float(resolution.min() / 2)],
                bounds=(0, np.inf), maxfev=20000)
        if not np.isfinite(covariance).all() or np.any(np.diag(covariance) < 0):
            raise ValueError("invalid resolution-fit covariance")
        result.update(status="ok", stochastic=float(coefficients[0]), constant=float(coefficients[1]),
                      stochastic_error=float(np.sqrt(covariance[0, 0])),
                      constant_error=float(np.sqrt(covariance[1, 1])), covariance=covariance.tolist(),
                      chi2=float(np.sum(((resolution - resolution_model(energy, *coefficients)) / errors)**2)),
                      ndf=int(len(energy) - 2))
    except (RuntimeError, ValueError, OptimizeWarning, FloatingPointError) as error:
        result.update(status="fit_failed", message=str(error))
    return result


def resolution_fits(samples):
    results = {}
    for pdg in sorted({s.pdg for s in samples}):
        species = [s for s in samples if s.pdg == pdg]
        models = {}
        for key in ("s", "c", "dr"):
            valid = [s for s in species if s.responses[key].fit["status"] == "ok"]
            models[key] = fit_resolution(
                [s.energy_gev for s in valid], [s.responses[key].fit["resolution"] for s in valid],
                [s.responses[key].fit["resolution_error"] for s in valid])
        models["dr_corrected"] = copy.deepcopy(models["dr"])
        results[str(pdg)] = models
    return results


def reserve_output(parent):
    parent = Path(parent)
    parent.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now().astimezone().strftime("analysis_%Y-%m-%d_%H-%M-%S")
    for attempt in range(10000):
        directory = parent / (stamp + (f"_{attempt}" if attempt else ""))
        try:
            directory.mkdir()
            return directory
        except FileExistsError:
            continue
    raise RuntimeError("could not reserve an unused analysis output directory")


def summary_rows(samples):
    for sample in samples:
        for key, response in sample.responses.items():
            fit = response.fit
            yield dict(source=sample.source, pdg=sample.pdg, energy_gev=sample.energy_gev,
                       entries=sample.entries, estimator=key, containment_mean=sample.containment["mean"],
                       status=fit["status"], mean=fit["mean"], mean_error=fit["mean_error"],
                       sigma=fit["sigma"], sigma_error=fit["sigma_error"],
                       covariance_mean_sigma=fit["covariance"][1][2] if fit["covariance"] else None,
                       resolution=fit["resolution"], resolution_error=fit["resolution_error"],
                       fit_low=fit["fit_low"], fit_high=fit["fit_high"], chi2=fit["chi2"], ndf=fit["ndf"],
                       moment_mean=response.moments["mean"], moment_rms=response.moments["rms"])


def save_tables(directory, samples, report):
    rows = [{**row, "sipm_observable": report["settings"]["sipm_observable"]}
            for row in summary_rows(samples)]
    with (directory / "summary.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with uproot.recreate(directory / "HidraSDana.root") as root:
        for sample in samples:
            # repr preserves distinct floating-point energy points in ROOT names.
            folder = f"pdg_{sample.pdg}/energy_{repr(sample.energy_gev)}_GeV"
            for key, response in sample.responses.items():
                root[f"{folder}/{key}"] = (response.counts.astype(float), response.edges)
        schema = {key: ("string" if key in ("source", "estimator", "status", "sipm_observable") else
                        "int64" if key in ("pdg", "entries") else "float64") for key in rows[0]}
        tree = root.mktree("fit_results", schema)
        tree.extend({key: ([row[key] for row in rows] if kind == "string" else
                           np.array([np.nan if row[key] is None else row[key] for row in rows], dtype=kind))
                     for key, kind in schema.items()})
        root["analysis_summary"] = json.dumps(report, allow_nan=False)
    write_json(directory / "summary.json", report)


def write_json(path, value):
    with path.open("w") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def plot_results(directory, samples, models, sipm_observable="charge"):
    os.environ.setdefault("MPLCONFIGDIR", str(directory / ".mpl-cache"))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    artifacts = []
    signals = "SiPM charge + PMT PE" if sipm_observable == "charge" else "SiPM input PE + PMT PE"

    def save(figure, name):
        for extension in ("pdf", "png"):
            filename = name + "." + extension
            figure.savefig(directory / filename, dpi=160)
            artifacts.append(filename)
        plt.close(figure)

    with plt.rc_context({"font.size": 10, "axes.grid": True, "grid.alpha": 0.2,
                         "axes.spines.top": False, "axes.spines.right": False}):
        for index, sample in enumerate(samples):
            fig, axes = plt.subplots(2, 2, figsize=(11, 8), layout="constrained")
            for axis, key in zip(axes.flat, ESTIMATORS):
                response = sample.responses[key]
                axis.stairs(response.counts, response.edges, color=COLORS[key], linewidth=1.5)
                fit = response.fit
                if fit["status"] == "ok":
                    x = np.linspace(fit["fit_low"], fit["fit_high"], 300)
                    axis.plot(x, gaussian(x, fit["amplitude"], fit["mean"], fit["sigma"]), color="black")
                    axis.axvspan(fit["fit_low"], fit["fit_high"], color=COLORS[key], alpha=0.08)
                    text = (f"μ = {fit['mean']:.4g} ± {fit['mean_error']:.2g} GeV\n"
                            f"σ = {fit['sigma']:.4g} ± {fit['sigma_error']:.2g} GeV\n"
                            f"σ/μ = {fit['resolution']:.4g} ± {fit['resolution_error']:.2g}\n"
                            f"χ²/ndf = {fit['chi2']:.1f}/{fit['ndf']}")
                else:
                    text = "Gaussian: " + fit["status"].replace("_", " ")
                axis.text(0.97, 0.96, text, transform=axis.transAxes, ha="right", va="top", fontsize=9)
                axis.set(title=LABELS[key], xlabel="Reconstructed energy [GeV]", ylabel="Events / bin")
                axis.set_ylim(bottom=0, top=max(1, float(response.counts.max()) * 1.4))
            fig.suptitle(f"HiDRa · PDG {sample.pdg} · {sample.energy_gev:g} GeV · {sample.entries:,} events\n"
                         f"{signals} · Mean containment = {sample.containment['mean']:.5f} (simulation truth)")
            save(fig, f"response_{index:03d}_pdg_{sample.pdg}_{sample.energy_gev:g}GeV")

        for pdg in sorted({s.pdg for s in samples}):
            species = [s for s in samples if s.pdg == pdg]
            for quantity in ("linearity", "resolution"):
                fig, axis = plt.subplots(figsize=(8, 6), layout="constrained")
                for key in ESTIMATORS:
                    valid = [s for s in species if s.responses[key].fit["status"] == "ok"]
                    if not valid:
                        continue
                    energy = np.array([s.energy_gev for s in valid])
                    fits = [s.responses[key].fit for s in valid]
                    x = energy if quantity == "linearity" else 1 / np.sqrt(energy)
                    y = ([f["mean"] / e for f, e in zip(fits, energy)] if quantity == "linearity"
                         else [f["resolution"] for f in fits])
                    errors = ([f["mean_error"] / e for f, e in zip(fits, energy)] if quantity == "linearity"
                              else [f["resolution_error"] for f in fits])
                    corrected = key == "dr_corrected"
                    label = LABELS[key]
                    model = models[str(pdg)][key]
                    if quantity == "resolution" and model["status"] == "ok":
                        label += f"\na = {model['stochastic']:.3g}, b = {model['constant']:.3g}"
                        grid = np.linspace(energy.min(), energy.max(), 200)
                        axis.plot(1 / np.sqrt(grid), resolution_model(grid, model["stochastic"], model["constant"]),
                                  color=COLORS[key], linestyle="--" if corrected else "-")
                    axis.errorbar(x, y, yerr=errors, color=COLORS[key], fmt="s" if corrected else "o",
                                  markersize=8 if corrected else 4, markerfacecolor="none" if corrected else COLORS[key],
                                  capsize=3, label=label)
                axis.set_title(f"HiDRa · PDG {pdg} · {quantity.capitalize()}\n{signals}")
                if quantity == "linearity":
                    axis.axhline(1, color="0.4", linestyle=":", linewidth=1)
                    axis.set(xlabel="Beam energy [GeV]", ylabel="Gaussian mean / beam energy")
                else:
                    axis.set(xlabel=r"$1/\sqrt{E_{\mathrm{beam}}}$ [GeV$^{-1/2}$]", ylabel=r"$\sigma / \mu$")
                    axis.set_ylim(bottom=0)
                    fig.supxlabel("Mean-containment correction preserves σ/μ; the two dual-readout curves coincide.", fontsize=9)
                handles, _ = axis.get_legend_handles_labels()
                if handles:
                    axis.legend(fontsize=9)
                else:
                    axis.text(0.5, 0.5, "No valid Gaussian fits", transform=axis.transAxes, ha="center")
                save(fig, f"{quantity}_pdg_{pdg}")
    return artifacts, matplotlib.__version__


def analyse(inputs, calibration):
    calibration = {**calibration, "sipm_observable": calibration.get("sipm_observable", "charge")}
    branches = signal_branches(calibration)
    units = signal_units(calibration)
    paths = [Path(p).expanduser().resolve() for p in inputs]
    if len(set(paths)) != len(paths):
        raise ValueError("duplicate input file")
    records, samples, seen = [], [], {}
    for path in paths:
        if not path.is_file():
            raise ValueError(f"input does not exist: {path}")
        record, points = read_input(path, calibration)
        records.append(record)
        for sample in points:
            key = sample.pdg, sample.energy_gev
            if key in seen:
                raise ValueError(f"duplicate particle/energy point PDG {key[0]}, {key[1]:g} GeV: "
                                 f"{seen[key]} and {path}; supply one file per point")
            seen[key] = str(path)
            samples.append(sample)
    if not samples:
        raise ValueError("no particle/energy points supplied")
    samples.sort(key=lambda s: (s.pdg, s.energy_gev))
    models = resolution_fits(samples)
    directory = reserve_output(calibration["output_dir"])
    notices = [notice for record in records for notice in record["warnings"]]
    if any(calibration[key] == DEFAULTS[key] for key in DEFAULTS if key != "chi"):
        notices.append("Legacy conversion factors are initial values; validate calibration for the selected "
                       "SiPM observable and PMT PE counts."
                       + (" Charge factors use single-PE reference-area equivalents/GeV."
                          if calibration["sipm_observable"] == "charge" else ""))
    for sample in samples:
        if sample.containment["outside_physical_range"]:
            notices.append(f"PDG {sample.pdg}, {sample.energy_gev:g} GeV: some individual containment "
                           "fractions lie outside [0, 1]; all events were retained.")
        for key, response in sample.responses.items():
            if response.fit["status"] != "ok":
                notices.append(f"PDG {sample.pdg}, {sample.energy_gev:g} GeV, {key}: " + response.fit["status"])
    report = dict(
        schema_version=2, status="running", started=datetime.now().astimezone().isoformat(),
        settings={**calibration, "histogram_bins": BINS, "gaussian_core_sigmas": CORE_SIGMAS,
                  "gaussian_max_iterations": MAX_ITERATIONS, "minimum_fit_entries": MIN_ENTRIES},
        signal_branches=branches, signal_units=units,
        definitions=dict(energy_unit="GeV", calibration_units={key: unit + "/GeV" for key, unit in units.items()},
                         dual_readout="(S - chi*C)/(1 - chi)",
                         mean_containment="mean(1 - (EscapedEnergyl + EscapedEnergyd)/PrimaryParticleEnergy)",
                         corrected_dual_readout="dual_readout/mean_containment at each PDG and beam energy",
                         resolution="Gaussian sigma/mean, with mean-sigma covariance",
                         resolution_model="sqrt(stochastic**2/E_beam_GeV + constant**2)",
                         containment_uncertainty="Correction treated as a fixed sample-derived scale; "
                         "containment mean error is descriptive and is not added as independent fit uncertainty.",
                         sipm_observable=calibration["sipm_observable"],
                         sipm_signal=("Integrated waveform charge in single-PE reference-area equivalents"
                                      if calibration["sipm_observable"] == "charge" else
                                      "Input detected PE totals, including arrivals outside the waveform window"),
                         fit_method="Gaussian count-weighted least squares; bin errors sqrt(max(count, 1))"),
        software=dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                      uproot=uproot.__version__, awkward=ak.__version__),
        inputs=records, samples=[s.summary() for s in samples], resolution_fits=models, warnings=notices)
    try:
        plots, version = plot_results(directory, samples, models, calibration["sipm_observable"])
        report["software"]["matplotlib"] = version
        report.update(status="complete", finished=datetime.now().astimezone().isoformat(),
                      artifacts=dict(root="HidraSDana.root", csv="summary.csv", json="summary.json", plots=plots))
        save_tables(directory, samples, report)
    except Exception as error:
        report.update(status="failed", error=str(error))
        write_json(directory / "summary.json", report)
        raise
    for notice in notices:
        print("Warning: " + notice, file=sys.stderr)
    print(f"Analysed {len(samples)} particle/energy points from {len(paths)} files.")
    print(f"Results: {directory}")
    return directory


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        analyse(args.inputs, settings(args))
    except (OSError, ValueError, KeyError, TypeError, RuntimeError) as error:
        print(f"HidraSDana: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
