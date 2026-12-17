#!/usr/bin/env python3
"""Electron-calibrated pion response and resolution, with explicit calculations.

Run from the repository root:
    python3 analysis/analyze_pion_scan.py --input-dir analysis/pions_2000 \
        --electron-calibration /path/to/electron/results/calibration.json --chi 0.33

Uses analysis/requirements-sdana.txt; ROOT/PyROOT and Geant4 are not required.
All input files are read-only. Each invocation creates a new results directory.
Charge means SiPM waveform-area PE equivalents; nDetectedPE means input PE.
"""

import argparse
import csv
from datetime import datetime
import hashlib
import html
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
        f"Missing dependency: {error}. Install analysis/requirements-sdana.txt."
    ) from error

from pion_root_output import (
    CHANNEL_THRESHOLD_GEV, TIME_MIN_NS, TIME_MAX_NS, write_calibrated_root_file,
)


# 1. Settings. Energy values below are in GeV; responses are dimensionless.
DEFAULT_CHI = 0.33
DEFAULT_Y_MIN = 0.5
DEFAULT_Y_MAX = 1.1
READ_CHUNK_EVENTS = 500
ENERGY_HISTOGRAM_BINS = 100
GAUSSIAN_CORE_SIGMAS = 2.0
GAUSSIAN_MAX_ITERATIONS = 5
GAUSSIAN_CONVERGENCE_FRACTION = 0.001
MINIMUM_GAUSSIAN_EVENTS = 30
MINIMUM_OCCUPIED_CORE_BINS = 6
SCINTILLATION_COLOUR = "#d55e00"
CHERENKOV_COLOUR = "#0072b2"
DUAL_READOUT_COLOUR = "#009e73"


# 2. Load the electron conversion factors and read pion signals and truth.
def load_electron_calibration(path):
    raw_json = path.read_bytes()
    calibration = json.loads(raw_json)
    if not isinstance(calibration, dict):
        raise ValueError("Electron calibration must be a JSON object")
    required_factors = [
        "scintillation_charge_pe_per_gev",
        "cherenkov_charge_pe_per_gev",
        "scintillation_detected_pe_per_gev",
        "cherenkov_detected_pe_per_gev",
    ]
    for name in required_factors:
        if name not in calibration:
            raise ValueError(f"Missing electron calibration factor: {name}")
        value = calibration[name]
        if isinstance(value, bool) or not isinstance(value, (int, float)):
            raise ValueError(f"Calibration {name} must be a number")
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"Calibration {name} must be finite and positive")
    source = {
        "path": str(path.resolve()),
        "sha256": hashlib.sha256(raw_json).hexdigest(),
    }
    return calibration, source


def validate_options(chi, y_min, y_max):
    if not math.isfinite(chi) or not 0 <= chi < 1:
        raise ValueError("chi must be finite and satisfy 0 <= chi < 1")
    if not math.isfinite(y_min) or not math.isfinite(y_max) or y_min >= y_max:
        raise ValueError("Plot limits must be finite with y_min < y_max")


def sum_channel_values(values, branch_name, detected_pe=False):
    """Keep every event, including empty channel vectors, which sum to zero."""
    if values.layout.purelist_depth != 2:
        raise ValueError(f"{branch_name}: expected one flat channel vector per event")

    all_channel_values = ak.to_numpy(ak.flatten(values, axis=1), allow_missing=False)
    if all_channel_values.dtype.kind not in "iuf":
        raise ValueError(f"{branch_name}: expected numeric channel values")
    if not np.all(np.isfinite(all_channel_values)):
        raise ValueError(f"{branch_name}: nonfinite signal value")

    if detected_pe:
        if np.any(all_channel_values < 0):
            raise ValueError(f"{branch_name}: detected PE cannot be negative")
        if np.any(all_channel_values != np.floor(all_channel_values)):
            raise ValueError(f"{branch_name}: detected PE must be integer counts")

    # Finite negative charge fluctuations are retained, rather than cut away.
    floating_values = ak.values_astype(values, np.float64)
    event_totals = ak.sum(floating_values, axis=1)
    return ak.to_numpy(event_totals, allow_missing=False)

def read_provenance(root_file):
    """Copy the saved settings; no external parameter directory is needed."""
    provenance = {}
    names = [
        "SimulationMetadata", "PostProcessConfiguration", "DigitizerConfiguration",
        "PipelineSchemaVersion", "DigitizerSchemaVersion", "DigitizerRandomSeed",
        "ProcessedTreeLayout",
    ]
    for name in names:
        key = "parameters/" + name
        if key not in root_file:
            continue
        stored_object = root_file[key]
        if stored_object.has_member("fTitle"):
            value = stored_object.member("fTitle")
        elif stored_object.has_member("fVal"):
            value = stored_object.member("fVal")
        else:
            value = str(stored_object)
        if name in ["SimulationMetadata", "PostProcessConfiguration"]:
            value = json.loads(value)
        provenance[name] = value
    return provenance

def require_branches(tree, required_names):
    for name in required_names:
        if name not in tree:
            raise ValueError(f"{tree.name}: missing branch {name}")


def read_pion_file(path):
    scintillation_charge_parts = []
    cherenkov_charge_parts = []
    scintillation_sipm_pe_parts = []
    cherenkov_sipm_pe_parts = []
    scintillation_pmt_pe_parts = []
    cherenkov_pmt_pe_parts = []

    # Synchronous reads avoid the local asynchronous-reader stall encountered
    # with some installed uproot/fsspec combinations.
    with uproot.open(
        path,
        handler=MemmapSource,
        decompression_executor=TrivialExecutor(),
        interpretation_executor=TrivialExecutor(),
    ) as root_file:
        if "DREMTubesout" not in root_file or "digitized" not in root_file:
            raise ValueError(f"{path}: requires DREMTubesout and digitized trees")
        truth_tree = root_file["DREMTubesout"]
        signal_tree = root_file["digitized"]
        truth_names = [
            "EventID", "PrimaryPDGID", "PrimaryParticleEnergy",
            "EscapedEnergyl", "EscapedEnergyd",
        ]
        signal_names = [
            "EventID", "ScinSiPM.charge", "CherSiPM.charge",
            "ScinSiPM.nDetectedPE", "CherSiPM.nDetectedPE",
            "ScinPMT.nDetectedPE", "CherPMT.nDetectedPE",
        ]
        require_branches(truth_tree, truth_names)
        require_branches(signal_tree, signal_names)
        event_count = truth_tree.num_entries
        if event_count == 0:
            raise ValueError(f"{path}: empty pion run")
        if signal_tree.num_entries != event_count:
            raise ValueError(f"{path}: truth/digitized entry counts differ")

        provenance = read_provenance(root_file)
        metadata = provenance.get("SimulationMetadata", {})
        leakage_enabled = metadata.get("geometry", {}).get("truth_leakage_enabled")
        if leakage_enabled is not True:
            raise ValueError(f"{path}: enabled truth leakage recording is required")

        truth = truth_tree.arrays(truth_names, library="np")
        for name in truth_names:
            if not np.all(np.isfinite(truth[name])):
                raise ValueError(f"{path}: nonfinite truth {name}")
        event_ids = truth["EventID"]
        pdg_ids = truth["PrimaryPDGID"]
        beam_energy_mev = truth["PrimaryParticleEnergy"]
        escaped_lateral_mev = truth["EscapedEnergyl"]
        escaped_downstream_mev = truth["EscapedEnergyd"]
        if np.any(event_ids != np.floor(event_ids)) or len(np.unique(event_ids)) != event_count:
            raise ValueError(f"{path}: EventIDs must be unique integers")
        if not np.all(pdg_ids == pdg_ids[0]) or abs(pdg_ids[0]) != 211:
            raise ValueError(f"{path}: expected one charged-pion species")
        if not np.all(beam_energy_mev == beam_energy_mev[0]) or beam_energy_mev[0] <= 0:
            raise ValueError(f"{path}: expected one positive truth beam energy")
        if np.any(escaped_lateral_mev < 0) or np.any(escaped_downstream_mev < 0):
            raise ValueError(f"{path}: escaped energies must be nonnegative")

        # Use the requested non-escaped truth energy, without further correction.
        absorbed_energy_mev = beam_energy_mev - escaped_lateral_mev - escaped_downstream_mev
        absorbed_energy_gev = absorbed_energy_mev / 1000.0
        beam_energy_gev = float(beam_energy_mev[0] / 1000.0)
        absorbed_fraction = absorbed_energy_gev / beam_energy_gev

        for start in range(0, event_count, READ_CHUNK_EVENTS):
            stop = min(start + READ_CHUNK_EVENTS, event_count)
            signals = signal_tree.arrays(
                signal_names, entry_start=start, entry_stop=stop, library="ak"
            )
            if not np.array_equal(event_ids[start:stop], ak.to_numpy(signals["EventID"])):
                raise ValueError(f"{path}: EventID alignment mismatch at entries {start}:{stop}")

            scintillation_charge = signals["ScinSiPM.charge"]
            cherenkov_charge = signals["CherSiPM.charge"]
            scintillation_sipm_pe = signals["ScinSiPM.nDetectedPE"]
            cherenkov_sipm_pe = signals["CherSiPM.nDetectedPE"]
            scintillation_pmt_pe = signals["ScinPMT.nDetectedPE"]
            cherenkov_pmt_pe = signals["CherPMT.nDetectedPE"]
            if not ak.all(ak.num(scintillation_charge, axis=1) == ak.num(scintillation_sipm_pe, axis=1)):
                raise ValueError(f"{path}: scintillation SiPM charge/PE fibre lengths differ")
            if not ak.all(ak.num(cherenkov_charge, axis=1) == ak.num(cherenkov_sipm_pe, axis=1)):
                raise ValueError(f"{path}: Cherenkov SiPM charge/PE fibre lengths differ")

            scintillation_charge_totals = sum_channel_values(scintillation_charge, "ScinSiPM.charge")
            cherenkov_charge_totals = sum_channel_values(cherenkov_charge, "CherSiPM.charge")
            scintillation_sipm_pe_totals = sum_channel_values(
                scintillation_sipm_pe, "ScinSiPM.nDetectedPE", detected_pe=True
            )
            cherenkov_sipm_pe_totals = sum_channel_values(
                cherenkov_sipm_pe, "CherSiPM.nDetectedPE", detected_pe=True
            )
            scintillation_pmt_pe_totals = sum_channel_values(
                scintillation_pmt_pe, "ScinPMT.nDetectedPE", detected_pe=True
            )
            cherenkov_pmt_pe_totals = sum_channel_values(
                cherenkov_pmt_pe, "CherPMT.nDetectedPE", detected_pe=True
            )
            scintillation_charge_parts.append(scintillation_charge_totals)
            cherenkov_charge_parts.append(cherenkov_charge_totals)
            scintillation_sipm_pe_parts.append(scintillation_sipm_pe_totals)
            cherenkov_sipm_pe_parts.append(cherenkov_sipm_pe_totals)
            scintillation_pmt_pe_parts.append(scintillation_pmt_pe_totals)
            cherenkov_pmt_pe_parts.append(cherenkov_pmt_pe_totals)

    return {
        "input_file": str(path.resolve()),
        "input_bytes": path.stat().st_size,
        "input_mtime_ns": path.stat().st_mtime_ns,
        "events": int(event_count),
        "pdg_id": int(pdg_ids[0]),
        "energy_gev": beam_energy_gev,
        "event_ids": event_ids,
        "scintillation_sipm_charge": np.concatenate(scintillation_charge_parts),
        "cherenkov_sipm_charge": np.concatenate(cherenkov_charge_parts),
        "scintillation_sipm_pe": np.concatenate(scintillation_sipm_pe_parts),
        "cherenkov_sipm_pe": np.concatenate(cherenkov_sipm_pe_parts),
        "scintillation_pmt_pe": np.concatenate(scintillation_pmt_pe_parts),
        "cherenkov_pmt_pe": np.concatenate(cherenkov_pmt_pe_parts),
        "escaped_lateral_gev": escaped_lateral_mev / 1000.0,
        "escaped_downstream_gev": escaped_downstream_mev / 1000.0,
        "absorbed_energy_gev": absorbed_energy_gev,
        "absorbed_fraction": absorbed_fraction,
        "provenance": provenance,
    }


# 3. Reconstruct the paired event energies. PMTs always use the PE factors.
def reconstruct_event_energies(sample, calibration, chi):
    validate_options(chi, DEFAULT_Y_MIN, DEFAULT_Y_MAX)
    scintillation_charge_factor = calibration["scintillation_charge_pe_per_gev"]
    cherenkov_charge_factor = calibration["cherenkov_charge_pe_per_gev"]
    scintillation_pe_factor = calibration["scintillation_detected_pe_per_gev"]
    cherenkov_pe_factor = calibration["cherenkov_detected_pe_per_gev"]

    scintillation_sipm_energy_charge = sample["scintillation_sipm_charge"] / scintillation_charge_factor
    cherenkov_sipm_energy_charge = sample["cherenkov_sipm_charge"] / cherenkov_charge_factor
    scintillation_sipm_energy_pe = sample["scintillation_sipm_pe"] / scintillation_pe_factor
    cherenkov_sipm_energy_pe = sample["cherenkov_sipm_pe"] / cherenkov_pe_factor

    scintillation_pmt_energy = sample["scintillation_pmt_pe"] / scintillation_pe_factor
    cherenkov_pmt_energy = sample["cherenkov_pmt_pe"] / cherenkov_pe_factor

    scintillation_energy_charge = scintillation_sipm_energy_charge + scintillation_pmt_energy
    cherenkov_energy_charge = cherenkov_sipm_energy_charge + cherenkov_pmt_energy
    scintillation_energy_pe = scintillation_sipm_energy_pe + scintillation_pmt_energy
    cherenkov_energy_pe = cherenkov_sipm_energy_pe + cherenkov_pmt_energy

    dual_readout_energy_charge = (scintillation_energy_charge - chi * cherenkov_energy_charge) / (1.0 - chi)
    dual_readout_energy_pe = (scintillation_energy_pe - chi * cherenkov_energy_pe) / (1.0 - chi)
    return {
        "scintillation_charge": scintillation_energy_charge,
        "cherenkov_charge": cherenkov_energy_charge,
        "dual_readout_charge": dual_readout_energy_charge,
        "scintillation_pe": scintillation_energy_pe,
        "cherenkov_pe": cherenkov_energy_pe,
        "dual_readout_pe": dual_readout_energy_pe,
    }


def response_from_fit(fit, beam_energy_gev):
    """The linearity estimator is the Gaussian mean, never a fallback moment."""
    if fit["status"] != "ok":
        return None, None
    response = fit["mean_gev"] / beam_energy_gev
    uncertainty = fit["mean_error_gev"] / beam_energy_gev
    return response, uncertainty


def summarize_linearity(sample, observable):
    beam_energy = sample["energy_gev"]
    scintillation_fit = sample["energy_fits"]["scintillation_" + observable]["fit"]
    cherenkov_fit = sample["energy_fits"]["cherenkov_" + observable]["fit"]
    dual_readout_fit = sample["energy_fits"]["dual_readout_" + observable]["fit"]
    scintillation_response, scintillation_error = response_from_fit(scintillation_fit, beam_energy)
    cherenkov_response, cherenkov_error = response_from_fit(cherenkov_fit, beam_energy)
    dual_readout_response, dual_readout_error = response_from_fit(dual_readout_fit, beam_energy)

    # Truth is the arithmetic mean of ALL events, independently of Gaussian fits.
    mean_absorbed_fraction = float(np.mean(sample["absorbed_fraction"]))
    absorbed_fraction_error = None
    if sample["events"] > 1:
        absorbed_fraction_error = float(np.std(sample["absorbed_fraction"], ddof=1) / math.sqrt(sample["events"]))
    energies = sample["reconstructed_energies"]
    return {
        "energy_gev": beam_energy,
        "observable": observable,
        "events": sample["events"],
        "scintillation_response": scintillation_response,
        "scintillation_response_error": scintillation_error,
        "cherenkov_response": cherenkov_response,
        "cherenkov_response_error": cherenkov_error,
        "dual_readout_response": dual_readout_response,
        "dual_readout_response_error": dual_readout_error,
        "truth_absorbed_fraction": mean_absorbed_fraction,
        "truth_absorbed_fraction_error": absorbed_fraction_error,
        "mean_absorbed_energy_gev": float(np.mean(sample["absorbed_energy_gev"])),
        "sample_mean_scintillation_response": float(np.mean(energies["scintillation_" + observable]) / beam_energy),
        "sample_mean_cherenkov_response": float(np.mean(energies["cherenkov_" + observable]) / beam_energy),
        "sample_mean_dual_readout_response": float(np.mean(energies["dual_readout_" + observable]) / beam_energy),
    }


# 4. Gaussian core fits and stochastic-plus-constant fits, as in the electron study.
def gaussian(energy, amplitude, mean, sigma):
    standardized_energy = (energy - mean) / sigma
    return amplitude * np.exp(-0.5 * standardized_energy**2)

def relative_resolution(mean, sigma, covariance):
    """Propagate both fitted variances and their covariance into sigma/mean."""
    resolution = sigma / mean
    derivative_mean = -sigma / mean**2
    derivative_sigma = 1.0 / mean
    variance_mean = covariance[1, 1]
    variance_sigma = covariance[2, 2]
    covariance_mean_sigma = covariance[1, 2]
    variance_resolution = (
        derivative_mean**2 * variance_mean
        + derivative_sigma**2 * variance_sigma
        + 2.0 * derivative_mean * derivative_sigma * covariance_mean_sigma
    )
    if variance_resolution < -1e-12:
        raise ValueError("Negative propagated resolution variance")
    uncertainty = math.sqrt(max(0.0, variance_resolution))
    return float(resolution), uncertainty

def fit_gaussian_core(event_energies):
    event_energies = np.asarray(event_energies, dtype=float)
    if event_energies.ndim != 1 or len(event_energies) == 0:
        raise ValueError("Gaussian fit needs a nonempty vector of event energies")
    if not np.all(np.isfinite(event_energies)):
        raise ValueError("Gaussian fit received nonfinite event energies")

    lowest_energy = float(np.min(event_energies))
    highest_energy = float(np.max(event_energies))
    energy_span = highest_energy - lowest_energy
    padding = 0.05 * energy_span
    if energy_span == 0:
        padding = max(0.5, 0.05 * abs(lowest_energy))
    counts, edges = np.histogram(
        event_energies,
        bins=ENERGY_HISTOGRAM_BINS,
        range=(lowest_energy - padding, highest_energy + padding),
    )
    fit = {
        "status": "insufficient_events", "mean_gev": None, "sigma_gev": None,
        "mean_error_gev": None, "sigma_error_gev": None, "amplitude": None,
        "resolution": None, "resolution_error": None, "covariance": None,
        "fit_low_gev": None, "fit_high_gev": None, "chi_squared": None,
        "degrees_of_freedom": None, "iterations": 0, "converged": False,
    }
    result = {
        "events": len(event_energies),
        "sample_mean_gev": float(np.mean(event_energies)),
        "sample_rms_gev": float(np.std(event_energies)),
        "histogram_counts": counts,
        "histogram_edges_gev": edges,
        "fit": fit,
    }
    if len(event_energies) < MINIMUM_GAUSSIAN_EVENTS:
        return result
    if energy_span == 0:
        fit["status"] = "degenerate_distribution"
        return result

    centres = (edges[:-1] + edges[1:]) / 2.0
    mean = float(centres[np.argmax(counts)])
    lower_quantile, upper_quantile = np.quantile(event_energies, [0.16, 0.84])
    sigma = float((upper_quantile - lower_quantile) / 2.0)
    if sigma <= 0:
        sigma = result["sample_rms_gev"]
    parameters = [float(np.max(counts)), mean, sigma]

    try:
        for iteration in range(1, GAUSSIAN_MAX_ITERATIONS + 1):
            fit_low = mean - GAUSSIAN_CORE_SIGMAS * sigma
            fit_high = mean + GAUSSIAN_CORE_SIGMAS * sigma
            inside_core = (centres >= fit_low) & (centres <= fit_high)
            if np.count_nonzero(counts[inside_core]) < MINIMUM_OCCUPIED_CORE_BINS:
                fit["status"] = "insufficient_occupied_core_bins"
                return result

            core_energies = centres[inside_core]
            core_counts = counts[inside_core]
            count_errors = np.sqrt(np.maximum(core_counts, 1))
            with warnings.catch_warnings():
                warnings.simplefilter("error", OptimizeWarning)
                fitted_parameters, covariance = curve_fit(
                    gaussian,
                    core_energies,
                    core_counts,
                    p0=parameters,
                    sigma=count_errors,
                    absolute_sigma=True,
                    bounds=([0.0, -np.inf, np.finfo(float).eps], [np.inf, np.inf, np.inf]),
                    maxfev=20000,
                )

            next_mean = float(fitted_parameters[1])
            next_sigma = float(fitted_parameters[2])
            mean_stable = abs(next_mean - mean) <= GAUSSIAN_CONVERGENCE_FRACTION * sigma
            sigma_stable = abs(next_sigma - sigma) <= GAUSSIAN_CONVERGENCE_FRACTION * sigma
            fit["converged"] = bool(mean_stable and sigma_stable)
            fit["iterations"] = iteration
            parameters = fitted_parameters
            mean = next_mean
            sigma = next_sigma
            if fit["converged"]:
                break

        if not np.all(np.isfinite(parameters)) or not np.all(np.isfinite(covariance)):
            raise ValueError("Nonfinite Gaussian parameters or covariance")
        if np.any(np.diag(covariance) < 0):
            raise ValueError("Invalid Gaussian covariance")
        if mean <= 0 or not lowest_energy <= mean <= highest_energy or sigma > energy_span:
            raise ValueError("Gaussian mean or width outside the observed distribution")

        resolution, resolution_error = relative_resolution(mean, sigma, covariance)
        expected_counts = gaussian(core_energies, *parameters)
        residuals = (core_counts - expected_counts) / count_errors
        fit.update({
            "status": "ok",
            "mean_gev": mean,
            "sigma_gev": sigma,
            "mean_error_gev": float(np.sqrt(covariance[1, 1])),
            "sigma_error_gev": float(np.sqrt(covariance[2, 2])),
            "amplitude": float(parameters[0]),
            "resolution": resolution,
            "resolution_error": resolution_error,
            "covariance": covariance,
            "fit_low_gev": float(fit_low),
            "fit_high_gev": float(fit_high),
            "chi_squared": float(np.sum(residuals**2)),
            "degrees_of_freedom": len(core_counts) - 3,
        })
    except (RuntimeError, ValueError, OptimizeWarning, FloatingPointError) as error:
        fit["status"] = "fit_failed"
        fit["message"] = str(error)
    return result

def resolution_model(truth_energy_gev, stochastic, constant):
    stochastic_variance = stochastic**2 / truth_energy_gev
    constant_variance = constant**2
    return np.sqrt(stochastic_variance + constant_variance)

def fit_resolution_trend(samples, estimator):
    energies = []
    resolutions = []
    uncertainties = []
    for sample in samples:
        fit = sample["energy_fits"][estimator]["fit"]
        if fit["status"] != "ok":
            continue
        if fit["resolution"] <= 0 or fit["resolution_error"] <= 0:
            continue
        energies.append(sample["energy_gev"])
        resolutions.append(fit["resolution"])
        uncertainties.append(fit["resolution_error"])

    energies = np.asarray(energies)
    resolutions = np.asarray(resolutions)
    uncertainties = np.asarray(uncertainties)
    result = {
        "status": "insufficient_energy_points",
        "energy_gev": energies,
        "resolution": resolutions,
        "resolution_error": uncertainties,
        "stochastic_sqrt_gev": None,
        "stochastic_error_sqrt_gev": None,
        "constant": None,
        "constant_error": None,
        "covariance": None,
        "chi_squared": None,
        "degrees_of_freedom": None,
    }
    if len(np.unique(energies)) < 3:
        return result

    initial_stochastic = float(np.median(resolutions * np.sqrt(energies)))
    initial_constant = float(np.min(resolutions) / 2.0)
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", OptimizeWarning)
            parameters, covariance = curve_fit(
                resolution_model,
                energies,
                resolutions,
                p0=[initial_stochastic, initial_constant],
                sigma=uncertainties,
                absolute_sigma=True,
                bounds=(0, np.inf),
                maxfev=20000,
            )
        if not np.all(np.isfinite(parameters)) or not np.all(np.isfinite(covariance)):
            raise ValueError("Nonfinite resolution-model parameters or covariance")
        if np.any(np.diag(covariance) < 0):
            raise ValueError("Invalid resolution-model covariance")
        predicted_resolutions = resolution_model(energies, *parameters)
        residuals = (resolutions - predicted_resolutions) / uncertainties
        result.update({
            "status": "ok",
            "stochastic_sqrt_gev": float(parameters[0]),
            "stochastic_error_sqrt_gev": float(np.sqrt(covariance[0, 0])),
            "constant": float(parameters[1]),
            "constant_error": float(np.sqrt(covariance[1, 1])),
            "covariance": covariance,
            "chi_squared": float(np.sum(residuals**2)),
            "degrees_of_freedom": len(energies) - 2,
        })
    except (RuntimeError, ValueError, OptimizeWarning, FloatingPointError) as error:
        result["status"] = "fit_failed"
        result["message"] = str(error)
    return result


# 5. Plot response, resolution and the full energy distributions.
def save_figure(figure, output_directory, name):
    import matplotlib.pyplot as plt

    figure.tight_layout()
    figure.savefig(output_directory / (name + ".png"), dpi=160)
    figure.savefig(output_directory / (name + ".pdf"))
    plt.close(figure)


def plot_linearity(rows, observable, chi, y_min, y_max, output_directory):
    import matplotlib.pyplot as plt

    selected_rows = []
    for row in rows:
        if row["observable"] == observable:
            selected_rows.append(row)

    figure, axis = plt.subplots(figsize=(10, 6))
    curves = [
        ("scintillation_response", "S (Gaussian mean)", SCINTILLATION_COLOUR, "o"),
        ("cherenkov_response", "C (Gaussian mean)", CHERENKOV_COLOUR, "s"),
        ("dual_readout_response", "Dual readout (Gaussian mean)", DUAL_READOUT_COLOUR, "^"),
        ("truth_absorbed_fraction", "Truth absorbed energy (sample mean)", "black", "D"),
    ]
    for key, label, colour, marker in curves:
        energies = []
        responses = []
        uncertainties = []
        for row in selected_rows:
            if row[key] is None:
                continue
            energies.append(row["energy_gev"])
            responses.append(row[key])
            uncertainty = row[key + "_error"]
            uncertainties.append(np.nan if uncertainty is None else uncertainty)
        axis.errorbar(
            energies, responses, yerr=uncertainties, color=colour,
            marker=marker, linestyle="-", capsize=3, label=label,
        )

    axis.axhline(0.99, color="grey", linestyle="--", linewidth=1)
    axis.axhline(1.0, color="grey", linestyle="--", linewidth=1)
    axis.axhline(1.01, color="grey", linestyle="--", linewidth=1)
    axis.set_ylim(y_min, y_max)
    axis.set_xlabel("Truth beam energy [GeV]")
    axis.set_ylabel("Response / truth beam energy")
    sipm_label = "waveform charge" if observable == "charge" else "detected PE"
    axis.set_title(f"Pions: SiPM {sipm_label} + PMT detected PE; χ = {chi:g}")
    axis.grid(alpha=0.25)
    axis.legend(loc="lower right")
    save_figure(figure, output_directory, "linearity_" + observable)


def plot_resolution(models, observable, chi, output_directory):
    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(10, 6))
    curves = [
        ("scintillation_" + observable, "S", SCINTILLATION_COLOUR, "o"),
        ("cherenkov_" + observable, "C", CHERENKOV_COLOUR, "s"),
        ("dual_readout_" + observable, "Dual readout", DUAL_READOUT_COLOUR, "^"),
    ]
    for key, label, colour, marker in curves:
        model = models[key]
        if model["status"] == "ok":
            stochastic_percent = 100.0 * model["stochastic_sqrt_gev"]
            constant_percent = 100.0 * model["constant"]
            label += f": a={stochastic_percent:.2f}% √GeV, b={constant_percent:.2f}%"
            grid = np.linspace(min(model["energy_gev"]), max(model["energy_gev"]), 300)
            prediction = resolution_model(grid, model["stochastic_sqrt_gev"], model["constant"])
            axis.plot(grid, prediction, color=colour)
        else:
            label += ": " + model["status"]
        axis.errorbar(
            model["energy_gev"], model["resolution"], yerr=model["resolution_error"],
            fmt=marker, color=colour, capsize=3, label=label,
        )
    sipm_label = "waveform charge" if observable == "charge" else "detected PE"
    axis.set_title(f"Pion resolution: SiPM {sipm_label} + PMT detected PE; χ = {chi:g}\n"
                   + r"Fits: $\sqrt{a^2/E_{truth} + b^2}$")
    axis.set_xlabel("Truth beam energy [GeV]")
    axis.set_ylabel(r"Gaussian $\sigma_{reco}/\mu_{reco}$")
    axis.set_ylim(bottom=0)
    axis.grid(alpha=0.25)
    axis.legend()
    save_figure(figure, output_directory, "resolution_" + observable)


def plot_energy_distributions(sample, observable, chi, output_directory):
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 3, figsize=(15, 5))
    panels = [
        ("scintillation_" + observable, "S", SCINTILLATION_COLOUR),
        ("cherenkov_" + observable, "C", CHERENKOV_COLOUR),
        ("dual_readout_" + observable, "Dual readout", DUAL_READOUT_COLOUR),
    ]
    for axis, (key, label, colour) in zip(axes, panels):
        result = sample["energy_fits"][key]
        fit = result["fit"]
        axis.stairs(result["histogram_counts"], result["histogram_edges_gev"], color=colour)
        if fit["status"] == "ok":
            grid = np.linspace(fit["fit_low_gev"], fit["fit_high_gev"], 300)
            prediction = gaussian(grid, fit["amplitude"], fit["mean_gev"], fit["sigma_gev"])
            axis.plot(grid, prediction, color="black")
            axis.axvspan(fit["fit_low_gev"], fit["fit_high_gev"], color=colour, alpha=0.08)
            annotation = (
                f"μ = {fit['mean_gev']:.4g} GeV\n"
                f"σ = {fit['sigma_gev']:.4g} GeV\n"
                f"σ/μ = {fit['resolution']:.4g}\n"
                f"χ²/ndf = {fit['chi_squared']:.1f}/{fit['degrees_of_freedom']}"
            )
            if not fit["converged"]:
                annotation += "\nRange not converged after iteration limit"
        else:
            annotation = "Fit unavailable:\n" + fit["status"]
        axis.text(0.03, 0.96, annotation, transform=axis.transAxes, va="top", fontsize=9)
        axis.set_title(label)
        axis.set_xlabel("Reconstructed energy [GeV]")
        axis.set_ylabel("Events / bin")
        axis.set_ylim(bottom=0, top=max(result["histogram_counts"]) * 1.65 + 1)
    energy_label = f"{sample['energy_gev']:g}"
    figure.suptitle(f"{energy_label} GeV pions — {observable}; {sample['events']} events; χ = {chi:g}")
    save_figure(figure, output_directory, f"energy_{energy_label}GeV_{observable}")


# 6. Save tables, fit diagnostics and a local figure index.
def json_number(value):
    """Convert NumPy values to ordinary JSON without allowing NaN or Infinity."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, np.generic):
        return value.item()
    raise TypeError(f"Cannot serialize {type(value).__name__}")

def write_json(path, content):
    with path.open("w") as stream:
        json.dump(content, stream, indent=2, default=json_number, allow_nan=False)
        stream.write("\n")

def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def reserve_output_directory(parent):
    parent.mkdir(parents=True, exist_ok=True)
    timestamp = datetime.now().astimezone().strftime("analysis_%Y-%m-%d_%H-%M-%S")
    for suffix in range(10000):
        name = timestamp if suffix == 0 else f"{timestamp}_{suffix}"
        directory = parent / name
        try:
            directory.mkdir()
            return directory
        except FileExistsError:
            continue
    raise ValueError("Could not create a new results directory")


def save_tables(samples, calibration, calibration_source, linearity_rows, models,
                chi, y_min, y_max, output_directory, notices, root_outputs):
    import matplotlib

    write_json(output_directory / "electron_calibration.json", calibration)
    write_csv(output_directory / "linearity.csv", linearity_rows)
    event_rows = []
    fit_rows = []
    sample_summaries = []
    for sample in samples:
        energies = sample["reconstructed_energies"]
        for index in range(sample["events"]):
            event_rows.append({
                "input_file": sample["input_file"],
                "event_id": int(sample["event_ids"][index]),
                "beam_energy_gev": sample["energy_gev"],
                "scintillation_sipm_charge_pe_equivalents": sample["scintillation_sipm_charge"][index],
                "cherenkov_sipm_charge_pe_equivalents": sample["cherenkov_sipm_charge"][index],
                "scintillation_sipm_pe": sample["scintillation_sipm_pe"][index],
                "cherenkov_sipm_pe": sample["cherenkov_sipm_pe"][index],
                "scintillation_pmt_pe": sample["scintillation_pmt_pe"][index],
                "cherenkov_pmt_pe": sample["cherenkov_pmt_pe"][index],
                "scintillation_energy_charge_gev": energies["scintillation_charge"][index],
                "cherenkov_energy_charge_gev": energies["cherenkov_charge"][index],
                "dual_readout_energy_charge_gev": energies["dual_readout_charge"][index],
                "scintillation_energy_pe_gev": energies["scintillation_pe"][index],
                "cherenkov_energy_pe_gev": energies["cherenkov_pe"][index],
                "dual_readout_energy_pe_gev": energies["dual_readout_pe"][index],
                "escaped_lateral_gev": sample["escaped_lateral_gev"][index],
                "escaped_downstream_gev": sample["escaped_downstream_gev"][index],
                "absorbed_energy_gev": sample["absorbed_energy_gev"][index],
                "absorbed_fraction": sample["absorbed_fraction"][index],
            })
            event_rows[-1]["chi"] = chi
            for name, values in sample["event_features"].items():
                value = values[index]
                event_rows[-1][name] = value if np.isfinite(value) else None

        for estimator, result in sample["energy_fits"].items():
            row = {
                "energy_gev": sample["energy_gev"], "events": sample["events"],
                "estimator": estimator, "sample_mean_gev": result["sample_mean_gev"],
                "sample_rms_gev": result["sample_rms_gev"],
            }
            for name, value in result["fit"].items():
                if name == "message":
                    continue
                if name == "covariance" and value is not None:
                    value = json.dumps(value, default=json_number)
                row[name] = value
            row["message"] = result["fit"].get("message", "")
            fit_rows.append(row)

        invalid_fraction = (sample["absorbed_fraction"] < 0) | (sample["absorbed_fraction"] > 1)
        sample_summaries.append({
            "input_file": sample["input_file"], "input_bytes": sample["input_bytes"],
            "input_mtime_ns": sample["input_mtime_ns"], "events": sample["events"],
            "energy_gev": sample["energy_gev"], "pdg_id": sample["pdg_id"],
            "mean_absorbed_energy_gev": float(np.mean(sample["absorbed_energy_gev"])),
            "mean_absorbed_fraction": float(np.mean(sample["absorbed_fraction"])),
            "absorbed_fraction_outside_zero_one": int(np.count_nonzero(invalid_fraction)),
            "energy_distributions": sample["energy_fits"],
            "provenance": sample["provenance"],
            "root_output": sample["root_output"],
        })
    write_csv(output_directory / "event_energies.csv", event_rows)
    write_csv(output_directory / "gaussian_fits.csv", fit_rows)

    model_rows = []
    for estimator, model in models.items():
        model_rows.append({
            "estimator": estimator, "status": model["status"],
            "points": len(model["energy_gev"]),
            "stochastic_sqrt_gev": model["stochastic_sqrt_gev"],
            "stochastic_error_sqrt_gev": model["stochastic_error_sqrt_gev"],
            "constant": model["constant"], "constant_error": model["constant_error"],
            "chi_squared": model["chi_squared"],
            "degrees_of_freedom": model["degrees_of_freedom"],
            "covariance": json.dumps(model["covariance"], default=json_number),
            "message": model.get("message", ""),
        })
    write_csv(output_directory / "resolution_models.csv", model_rows)

    summary = {
        "schema_version": 2,
        "created_at": datetime.now().astimezone().isoformat(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "root_export_module_sha256": hashlib.sha256(
            Path(__file__).with_name("pion_root_output.py").read_bytes()
        ).hexdigest(),
        "settings": {
            "chi": chi, "linearity_y_min": y_min, "linearity_y_max": y_max,
            "linearity_reference_lines": [0.99, 1.0, 1.01],
            "linearity_estimator": "Gaussian fitted mean / truth beam energy",
            "truth_energy_definition": "(PrimaryParticleEnergy-EscapedEnergyl-EscapedEnergyd)/1000",
            "truth_curve": "arithmetic mean of absorbed_energy_gev / beam_energy_gev over all events",
            "pmt_conversion": "electron detected-PE factors in both versions",
            "charge_version": "SiPM charge / electron charge factor + PMT PE / electron PE factor",
            "pe_version": "SiPM PE / electron PE factor + PMT PE / electron PE factor",
            "dual_readout_definition": "(S-chi*C)/(1-chi), computed per event",
            "resolution_definition": "Gaussian sigma / Gaussian mean",
            "resolution_model": "sqrt(a*a / beam_energy_gev + b*b)",
            "uncertainties": "Gaussian fit covariance; truth mean standard error; calibration and chi held fixed",
            "gaussian_histogram_bins": ENERGY_HISTOGRAM_BINS,
            "gaussian_core_sigmas": GAUSSIAN_CORE_SIGMAS,
            "gaussian_max_iterations": GAUSSIAN_MAX_ITERATIONS,
            "gaussian_convergence_fraction": GAUSSIAN_CONVERGENCE_FRACTION,
            "gaussian_minimum_events": MINIMUM_GAUSSIAN_EVENTS,
            "gaussian_minimum_occupied_core_bins": MINIMUM_OCCUPIED_CORE_BINS,
            "scope": "event energies use all SiPM/PMT signals without timing cuts, leakage corrections or pion recalibration",
            "barycentre_weights": "positive calibrated energies; separate S, C and pooled S+C in charge/PE versions",
            "barycentre_time_window_ns": [TIME_MIN_NS, TIME_MAX_NS],
            "barycentre_time_window_inclusive": True,
            "barycentre_time_cut_scope": "time barycentres only; no cut on spatial barycentres, threshold counts or energy",
            "sipm_count_threshold_gev": CHANNEL_THRESHOLD_GEV,
            "sipm_count_comparison": "strictly greater than threshold; separately for S/C and charge/PE",
        },
        "calibration_source": calibration_source,
        "electron_calibration": calibration,
        "versions": {"python": sys.version.split()[0], "numpy": np.__version__,
                     "scipy": scipy.__version__, "uproot": uproot.__version__,
                     "awkward": ak.__version__, "matplotlib": matplotlib.__version__},
        "linearity": linearity_rows,
        "samples": sample_summaries,
        "resolution_models": models,
        "warnings": notices,
        "root_outputs": root_outputs,
    }
    write_json(output_directory / "summary.json", summary)
    return summary


def write_figure_index(output_directory, chi):
    parts = [
        '<!doctype html><meta charset="utf-8"><title>Pion scan analysis</title>',
        '<style>body{font:16px system-ui;max-width:1300px;margin:2rem auto;padding:0 1rem}',
        'img{max-width:100%}section{margin-bottom:3rem}</style>',
        f'<h1>Electron-calibrated pion scan — χ = {chi:g}</h1>',
        '<p>Both versions include PMT detected PE. Reconstructed response curves use Gaussian means;',
        ' the absorbed-truth curve uses the arithmetic mean of all events. No leakage correction is applied.</p>',
        '<p><a href="electron_calibration.json">Electron calibration</a> · ',
        '<a href="summary.json">Full numerical summary</a> · <a href="event_energies.csv">Event energies</a></p>',
    ]
    for name in ["linearity_charge", "linearity_pe", "resolution_charge", "resolution_pe"]:
        title = html.escape(name.replace("_", " ").capitalize())
        parts.append(f'<section><h2>{title}</h2><a href="{name}.pdf">PDF</a><br><img src="{name}.png"></section>')
    parts.append('<h2>Per-energy Gaussian fit diagnostics</h2>')
    for path in sorted((output_directory / "distributions").glob("*.png")):
        relative = "distributions/" + path.name
        parts.append(
            f'<details><summary>{html.escape(path.stem)}</summary>'
            f'<a href="{relative[:-4]}.pdf">PDF</a><br><img src="{relative}"></details>'
        )
    parts.append('<h2>Calibrated event ROOT files</h2>')
    for path in sorted((output_directory / "root").glob("*.root")):
        parts.append(f'<p><a href="root/{html.escape(path.name)}">{html.escape(path.name)}</a></p>')
    (output_directory / "index.html").write_text("\n".join(parts) + "\n")


# 7. Run the analysis in reading, reconstruction, fitting and plotting order.
def analyse(input_directory, calibration_path, output_parent, chi=DEFAULT_CHI,
            y_min=DEFAULT_Y_MIN, y_max=DEFAULT_Y_MAX):
    validate_options(chi, y_min, y_max)
    calibration, calibration_source = load_electron_calibration(calibration_path)
    files = sorted(input_directory.glob("digi_*.root"))
    if not files:
        raise ValueError(f"No digi_*.root files in {input_directory}")
    samples = []
    seen_files = set()
    seen_energies = set()
    notices = []
    for path in files:
        if path.resolve() in seen_files:
            raise ValueError(f"Duplicate input file: {path}")
        seen_files.add(path.resolve())
        sample = read_pion_file(path)
        if sample["energy_gev"] in seen_energies:
            raise ValueError(f"Duplicate truth energy {sample['energy_gev']:g} GeV")
        seen_energies.add(sample["energy_gev"])
        if samples and sample["pdg_id"] != samples[0]["pdg_id"]:
            raise ValueError("Input scan mixes positive and negative pions")
        samples.append(sample)
        invalid_truth = (sample["absorbed_fraction"] < 0) | (sample["absorbed_fraction"] > 1)
        if np.any(invalid_truth):
            notices.append(f"{sample['energy_gev']:g} GeV: absorbed truth fraction outside [0,1]; values retained")
        print(f"Read {path.name}: {sample['events']} events at {sample['energy_gev']:g} GeV", flush=True)
    samples.sort(key=lambda sample: sample["energy_gev"])

    linearity_rows = []
    for sample in samples:
        sample["reconstructed_energies"] = reconstruct_event_energies(sample, calibration, chi)
        energies = sample["reconstructed_energies"]
        sample["energy_fits"] = {
            "scintillation_charge": fit_gaussian_core(energies["scintillation_charge"]),
            "cherenkov_charge": fit_gaussian_core(energies["cherenkov_charge"]),
            "dual_readout_charge": fit_gaussian_core(energies["dual_readout_charge"]),
            "scintillation_pe": fit_gaussian_core(energies["scintillation_pe"]),
            "cherenkov_pe": fit_gaussian_core(energies["cherenkov_pe"]),
            "dual_readout_pe": fit_gaussian_core(energies["dual_readout_pe"]),
        }
        linearity_rows.append(summarize_linearity(sample, "charge"))
        linearity_rows.append(summarize_linearity(sample, "pe"))
        for name, result in sample["energy_fits"].items():
            fit = result["fit"]
            if fit["status"] != "ok":
                notices.append(f"{sample['energy_gev']:g} GeV {name}: {fit['status']}")
            elif not fit["converged"]:
                notices.append(f"{sample['energy_gev']:g} GeV {name}: fit range did not converge within iteration limit")

    models = {
        "scintillation_charge": fit_resolution_trend(samples, "scintillation_charge"),
        "cherenkov_charge": fit_resolution_trend(samples, "cherenkov_charge"),
        "dual_readout_charge": fit_resolution_trend(samples, "dual_readout_charge"),
        "scintillation_pe": fit_resolution_trend(samples, "scintillation_pe"),
        "cherenkov_pe": fit_resolution_trend(samples, "cherenkov_pe"),
        "dual_readout_pe": fit_resolution_trend(samples, "dual_readout_pe"),
    }
    for name, model in models.items():
        if model["status"] != "ok":
            notices.append(f"Resolution trend {name}: {model['status']}")

    output_directory = reserve_output_directory(output_parent)
    distributions = output_directory / "distributions"
    distributions.mkdir()
    os.environ.setdefault("MPLCONFIGDIR", str(output_directory / ".mpl-cache"))
    import matplotlib
    matplotlib.use("Agg")

    root_outputs = []
    for sample in samples:
        info, features = write_calibrated_root_file(
            sample, calibration, calibration_source, chi, output_directory / "root"
        )
        sample["root_output"] = info
        sample["event_features"] = features
        root_outputs.append(info)
        print(f"Saved {info['path']}: {info['events']} calibrated events", flush=True)

    summary = save_tables(
        samples, calibration, calibration_source, linearity_rows, models,
        chi, y_min, y_max, output_directory, notices, root_outputs,
    )
    plot_linearity(linearity_rows, "charge", chi, y_min, y_max, output_directory)
    plot_linearity(linearity_rows, "pe", chi, y_min, y_max, output_directory)
    plot_resolution(models, "charge", chi, output_directory)
    plot_resolution(models, "pe", chi, output_directory)
    for sample in samples:
        plot_energy_distributions(sample, "charge", chi, distributions)
        plot_energy_distributions(sample, "pe", chi, distributions)
        print(f"Saved figures for {sample['energy_gev']:g} GeV", flush=True)
    write_figure_index(output_directory, chi)
    for notice in notices:
        print("Warning: " + notice, flush=True)
    print(f"\nResults: {output_directory}", flush=True)
    return output_directory, summary


def main(argv=None):
    analysis_directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", type=Path, default=analysis_directory / "pions_2000")
    parser.add_argument("--electron-calibration", type=Path, required=True,
                        help="calibration.json produced by analyze_electron_scan.py")
    parser.add_argument("--chi", type=float, default=DEFAULT_CHI)
    parser.add_argument("--y-min", type=float, default=DEFAULT_Y_MIN)
    parser.add_argument("--y-max", type=float, default=DEFAULT_Y_MAX)
    parser.add_argument("--output-dir", type=Path, default=analysis_directory / "pion-scan-results",
                        help="parent of a new timestamped results directory")
    args = parser.parse_args(argv)
    try:
        analyse(
            args.input_dir.expanduser().resolve(),
            args.electron_calibration.expanduser().resolve(),
            args.output_dir.expanduser().resolve(),
            args.chi, args.y_min, args.y_max,
        )
    except (ValueError, KeyError, OSError, TypeError) as error:
        print(f"Pion analysis failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
