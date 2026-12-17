#!/usr/bin/env python3
"""Compare SiPM charge, detected PE, timing and energy resolution in an electron scan.

Run from the repository root:
    python3 analysis/analyze_electron_scan.py --input-dir analysis/electrons_2000

Dependencies are listed in analysis/requirements-sdana.txt. ROOT and Geant4 are
not needed. Input ROOT files are opened read-only; results go into a new folder.

The calculations below deliberately use explicit signal names and intermediate
variables. Charge means integrated waveform charge in single-PE equivalents;
nDetectedPE means the input PE count, before the simulated SiPM response.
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


# 1. Analysis settings. Energies are in GeV and times are in ns.
CALIBRATION_ENERGY_GEV = 20.0
EXPECTED_SCINTILLATION_PE_PER_GEV = 224.0
EXPECTED_CHERENKOV_PE_PER_GEV = 54.0
TOA_MIN_NS = 10.0
TOA_MAX_NS = 30.0
TOA_BIN_WIDTH_NS = 0.1
ENERGY_HISTOGRAM_BINS = 100
GAUSSIAN_CORE_SIGMAS = 2.0
GAUSSIAN_MAX_ITERATIONS = 5
GAUSSIAN_CONVERGENCE_FRACTION = 0.001
MINIMUM_GAUSSIAN_EVENTS = 30
MINIMUM_OCCUPIED_CORE_BINS = 6
READ_CHUNK_EVENTS = 500

SCINTILLATION_COLOUR = "#d55e00"
CHERENKOV_COLOUR = "#0072b2"
AVERAGE_COLOUR = "#009e73"


# 2. Read the stored signals and reduce each fibre vector to one event total.
def sum_fibre_values(values, branch_name, detected_pe=False):
    """Keep every event, including empty fibre vectors, which sum to zero."""
    if values.layout.purelist_depth != 2:
        raise ValueError(f"{branch_name}: expected one flat fibre vector per event")

    all_fibre_values = ak.to_numpy(ak.flatten(values, axis=1), allow_missing=False)
    if all_fibre_values.dtype.kind not in "iuf":
        raise ValueError(f"{branch_name}: expected numeric fibre values")
    if not np.all(np.isfinite(all_fibre_values)):
        raise ValueError(f"{branch_name}: nonfinite signal value")

    if detected_pe:
        if np.any(all_fibre_values < 0):
            raise ValueError(f"{branch_name}: detected PE cannot be negative")
        if np.any(all_fibre_values != np.floor(all_fibre_values)):
            raise ValueError(f"{branch_name}: detected PE must be integer counts")

    # Finite negative charge fluctuations are retained, rather than cut away.
    floating_values = ak.values_astype(values, np.float64)
    event_totals = ak.sum(floating_values, axis=1)
    return ak.to_numpy(event_totals, allow_missing=False)


def new_timing_accumulator():
    settings = [TOA_MIN_NS, TOA_MAX_NS, TOA_BIN_WIDTH_NS]
    if not all(math.isfinite(value) for value in settings):
        raise ValueError("Timing settings must be finite")
    if TOA_MAX_NS <= TOA_MIN_NS or TOA_BIN_WIDTH_NS <= 0:
        raise ValueError("Timing bounds and bin width must define a positive range")
    requested_bins = (TOA_MAX_NS - TOA_MIN_NS) / TOA_BIN_WIDTH_NS
    number_of_bins = round(requested_bins)
    if number_of_bins < 1 or not math.isclose(requested_bins, number_of_bins, abs_tol=1e-9):
        raise ValueError("Timing bin width must divide the selected interval exactly")
    edges = np.linspace(TOA_MIN_NS, TOA_MAX_NS, number_of_bins + 1)
    return {
        "total_channels": 0,
        "nonfinite_channels": 0,
        "outside_window_channels": 0,
        "selected_channels": 0,
        "sum_time_ns": 0.0,
        "histogram_edges_ns": edges,
        "histogram_counts": np.zeros(number_of_bins, dtype=np.int64),
    }


def accumulate_timing(timing, fibre_times):
    """Each finite fibre ToA inside the strict window contributes once."""
    times = ak.to_numpy(ak.flatten(fibre_times, axis=1), allow_missing=False)
    if times.dtype.kind not in "iuf":
        raise ValueError("ToA values must be numeric")

    finite = np.isfinite(times)
    inside_window = finite & (times > TOA_MIN_NS) & (times < TOA_MAX_NS)
    selected_times = times[inside_window]
    counts, unused_edges = np.histogram(selected_times, bins=timing["histogram_edges_ns"])

    timing["total_channels"] += len(times)
    timing["nonfinite_channels"] += int(np.count_nonzero(~finite))
    timing["outside_window_channels"] += int(np.count_nonzero(finite & ~inside_window))
    timing["selected_channels"] += len(selected_times)
    timing["sum_time_ns"] += float(np.sum(selected_times))
    timing["histogram_counts"] += counts


def finish_timing_statistics(timing):
    """Report the pooled mean and the centre of the most populated 0.1 ns bin."""
    timing["mean_ns"] = None
    timing["mpv_ns"] = None
    timing["tied_peak_centres_ns"] = []
    timing["bin_width_ns"] = TOA_BIN_WIDTH_NS

    if timing["selected_channels"] == 0:
        return timing

    timing["mean_ns"] = timing["sum_time_ns"] / timing["selected_channels"]
    counts = timing["histogram_counts"]
    edges = timing["histogram_edges_ns"]
    centres = (edges[:-1] + edges[1:]) / 2.0
    peak_indices = np.flatnonzero(counts == np.max(counts))
    timing["mpv_ns"] = float(centres[peak_indices[0]])
    if len(peak_indices) > 1:
        timing["tied_peak_centres_ns"] = centres[peak_indices].tolist()
    return timing


def new_energy_weighted_timing_accumulator():
    edges = new_timing_accumulator()["histogram_edges_ns"]
    return {
        "total_channels": 0,
        "nonfinite_channels": 0,
        "outside_window_channels": 0,
        "nonpositive_charge_channels": 0,
        "selected_channels": 0,
        "selected_charge_pe_equivalents": 0.0,
        "sum_charge_time_pe_ns": 0.0,
        "histogram_edges_ns": edges,
        "histogram_charge_pe_equivalents": np.zeros(len(edges) - 1),
    }


def accumulate_energy_weighted_timing(timing, fibre_times, fibre_charges):
    """Accumulate matched fibre charge and ToA before the calibration is known.

    A common positive calibration factor cancels from the weighted mean and
    histogram peak. Keeping charge sums lets us convert all weights to GeV
    after the 20 GeV sample has been read, without rereading the ROOT files.
    """
    if not ak.all(ak.num(fibre_times, axis=1) == ak.num(fibre_charges, axis=1)):
        raise ValueError("Energy-weighted timing requires matched charge/ToA fibres")
    times = ak.to_numpy(ak.flatten(fibre_times, axis=1), allow_missing=False)
    charges = ak.to_numpy(ak.flatten(fibre_charges, axis=1), allow_missing=False)
    if not np.all(np.isfinite(charges)):
        raise ValueError("Energy-weighted timing received nonfinite charge")

    finite_times = np.isfinite(times)
    inside_window = finite_times & (times > TOA_MIN_NS) & (times < TOA_MAX_NS)
    positive_charge = charges > 0
    selected = inside_window & positive_charge
    selected_times = times[selected]
    selected_charges = charges[selected]
    weighted_histogram, unused_edges = np.histogram(
        selected_times, bins=timing["histogram_edges_ns"], weights=selected_charges
    )

    timing["total_channels"] += len(times)
    timing["nonfinite_channels"] += int(np.count_nonzero(~finite_times))
    timing["outside_window_channels"] += int(np.count_nonzero(finite_times & ~inside_window))
    timing["nonpositive_charge_channels"] += int(np.count_nonzero(inside_window & ~positive_charge))
    timing["selected_channels"] += int(np.count_nonzero(selected))
    timing["selected_charge_pe_equivalents"] += float(np.sum(selected_charges))
    timing["sum_charge_time_pe_ns"] += float(np.sum(selected_charges * selected_times))
    timing["histogram_charge_pe_equivalents"] += weighted_histogram


def finish_energy_weighted_timing(timing, charge_pe_per_gev):
    """Weight each ToA by that fibre's calibrated charge energy, Q_i / k."""
    if not math.isfinite(charge_pe_per_gev) or charge_pe_per_gev <= 0:
        raise ValueError("Energy-weighted timing calibration must be finite and positive")
    timing["charge_pe_per_gev"] = charge_pe_per_gev
    timing["total_selected_energy_gev"] = timing["selected_charge_pe_equivalents"] / charge_pe_per_gev
    timing["sum_energy_time_gev_ns"] = timing["sum_charge_time_pe_ns"] / charge_pe_per_gev
    timing["histogram_energy_gev"] = timing["histogram_charge_pe_equivalents"] / charge_pe_per_gev
    timing["mean_ns"] = None
    timing["mpv_ns"] = None
    timing["tied_peak_centres_ns"] = []
    timing["bin_width_ns"] = TOA_BIN_WIDTH_NS
    if timing["total_selected_energy_gev"] == 0:
        return timing

    timing["mean_ns"] = timing["sum_energy_time_gev_ns"] / timing["total_selected_energy_gev"]
    edges = timing["histogram_edges_ns"]
    centres = (edges[:-1] + edges[1:]) / 2.0
    histogram = timing["histogram_energy_gev"]
    peak_indices = np.flatnonzero(histogram == np.max(histogram))
    timing["mpv_ns"] = float(centres[peak_indices[0]])
    if len(peak_indices) > 1:
        timing["tied_peak_centres_ns"] = centres[peak_indices].tolist()
    return timing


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


def read_electron_file(path):
    """Read one monoenergetic electron/positron run, without assuming entry order."""
    scintillation_charge_parts = []
    cherenkov_charge_parts = []
    scintillation_pe_parts = []
    cherenkov_pe_parts = []
    scintillation_timing = new_timing_accumulator()
    cherenkov_timing = new_timing_accumulator()
    scintillation_weighted_timing = new_energy_weighted_timing_accumulator()
    cherenkov_weighted_timing = new_energy_weighted_timing_accumulator()

    # Synchronous memory-mapped reading avoids a local asynchronous-reader stall
    # seen with some installed uproot/fsspec combinations.
    with uproot.open(
        path,
        handler=MemmapSource,
        decompression_executor=TrivialExecutor(),
        interpretation_executor=TrivialExecutor(),
    ) as root_file:
        if "DREMTubesout" not in root_file or "digitized" not in root_file:
            raise ValueError(f"{path}: requires DREMTubesout and digitized trees")
        truth_tree = root_file["DREMTubesout"]
        digitized_tree = root_file["digitized"]
        truth_names = ["EventID", "PrimaryPDGID", "PrimaryParticleEnergy"]
        signal_names = [
            "EventID",
            "ScinSiPM.charge", "ScinSiPM.nDetectedPE", "ScinSiPM.ToA",
            "CherSiPM.charge", "CherSiPM.nDetectedPE", "CherSiPM.ToA",
        ]
        require_branches(truth_tree, truth_names)
        require_branches(digitized_tree, signal_names)
        event_count = truth_tree.num_entries
        if event_count == 0:
            raise ValueError(f"{path}: empty run")
        if digitized_tree.num_entries != event_count:
            raise ValueError(f"{path}: truth/digitized entry counts differ")

        truth = truth_tree.arrays(truth_names, library="np")
        for name in truth_names:
            if not np.all(np.isfinite(truth[name])):
                raise ValueError(f"{path}: nonfinite truth {name}")
        event_ids = truth["EventID"]
        pdg_ids = truth["PrimaryPDGID"]
        truth_energy_mev = truth["PrimaryParticleEnergy"]
        if np.any(event_ids != np.floor(event_ids)) or len(np.unique(event_ids)) != event_count:
            raise ValueError(f"{path}: EventIDs must be unique integers")
        if not np.all(pdg_ids == pdg_ids[0]) or abs(pdg_ids[0]) != 11:
            raise ValueError(f"{path}: expected one electron/positron species")
        if not np.all(truth_energy_mev == truth_energy_mev[0]) or truth_energy_mev[0] <= 0:
            raise ValueError(f"{path}: expected one positive truth beam energy")
        energy_gev = float(truth_energy_mev[0] / 1000.0)
        provenance = read_provenance(root_file)

        for start in range(0, event_count, READ_CHUNK_EVENTS):
            stop = min(start + READ_CHUNK_EVENTS, event_count)
            signals = digitized_tree.arrays(
                signal_names, entry_start=start, entry_stop=stop, library="ak"
            )
            digitized_ids = ak.to_numpy(signals["EventID"])
            if not np.array_equal(event_ids[start:stop], digitized_ids):
                raise ValueError(f"{path}: EventID alignment mismatch at entries {start}:{stop}")

            scintillation_charge = signals["ScinSiPM.charge"]
            scintillation_pe = signals["ScinSiPM.nDetectedPE"]
            scintillation_toa = signals["ScinSiPM.ToA"]
            cherenkov_charge = signals["CherSiPM.charge"]
            cherenkov_pe = signals["CherSiPM.nDetectedPE"]
            cherenkov_toa = signals["CherSiPM.ToA"]

            scintillation_lengths = ak.num(scintillation_charge, axis=1)
            cherenkov_lengths = ak.num(cherenkov_charge, axis=1)
            if not ak.all(scintillation_lengths == ak.num(scintillation_pe, axis=1)):
                raise ValueError(f"{path}: scintillation charge/PE fibre lengths differ")
            if not ak.all(scintillation_lengths == ak.num(scintillation_toa, axis=1)):
                raise ValueError(f"{path}: scintillation charge/ToA fibre lengths differ")
            if not ak.all(cherenkov_lengths == ak.num(cherenkov_pe, axis=1)):
                raise ValueError(f"{path}: Cherenkov charge/PE fibre lengths differ")
            if not ak.all(cherenkov_lengths == ak.num(cherenkov_toa, axis=1)):
                raise ValueError(f"{path}: Cherenkov charge/ToA fibre lengths differ")

            scintillation_charge_totals = sum_fibre_values(scintillation_charge, "ScinSiPM.charge")
            cherenkov_charge_totals = sum_fibre_values(cherenkov_charge, "CherSiPM.charge")
            scintillation_pe_totals = sum_fibre_values(scintillation_pe, "ScinSiPM.nDetectedPE", detected_pe=True)
            cherenkov_pe_totals = sum_fibre_values(cherenkov_pe, "CherSiPM.nDetectedPE", detected_pe=True)

            scintillation_charge_parts.append(scintillation_charge_totals)
            cherenkov_charge_parts.append(cherenkov_charge_totals)
            scintillation_pe_parts.append(scintillation_pe_totals)
            cherenkov_pe_parts.append(cherenkov_pe_totals)
            accumulate_timing(scintillation_timing, scintillation_toa)
            accumulate_timing(cherenkov_timing, cherenkov_toa)
            accumulate_energy_weighted_timing(
                scintillation_weighted_timing, scintillation_toa, scintillation_charge
            )
            accumulate_energy_weighted_timing(
                cherenkov_weighted_timing, cherenkov_toa, cherenkov_charge
            )

    return {
        "input_file": str(path.resolve()),
        "input_bytes": path.stat().st_size,
        "input_mtime_ns": path.stat().st_mtime_ns,
        "energy_gev": energy_gev,
        "pdg_id": int(pdg_ids[0]),
        "events": int(event_count),
        "event_ids": event_ids,
        "scintillation_charge": np.concatenate(scintillation_charge_parts),
        "cherenkov_charge": np.concatenate(cherenkov_charge_parts),
        "scintillation_detected_pe": np.concatenate(scintillation_pe_parts),
        "cherenkov_detected_pe": np.concatenate(cherenkov_pe_parts),
        "scintillation_timing": finish_timing_statistics(scintillation_timing),
        "cherenkov_timing": finish_timing_statistics(cherenkov_timing),
        "scintillation_energy_weighted_timing": scintillation_weighted_timing,
        "cherenkov_energy_weighted_timing": cherenkov_weighted_timing,
        "provenance": provenance,
    }


# 3. Calibrate at one working point, then use the same factors at every energy.
def derive_calibration(samples):
    calibration_sample = None
    for sample in samples:
        if math.isclose(sample["energy_gev"], CALIBRATION_ENERGY_GEV, rel_tol=0, abs_tol=1e-9):
            if calibration_sample is not None:
                raise ValueError("More than one calibration-energy sample")
            calibration_sample = sample
    if calibration_sample is None:
        raise ValueError(f"Missing {CALIBRATION_ENERGY_GEV:g} GeV calibration sample")

    mean_scintillation_charge = float(np.mean(calibration_sample["scintillation_charge"]))
    mean_cherenkov_charge = float(np.mean(calibration_sample["cherenkov_charge"]))
    mean_scintillation_pe = float(np.mean(calibration_sample["scintillation_detected_pe"]))
    mean_cherenkov_pe = float(np.mean(calibration_sample["cherenkov_detected_pe"]))

    scintillation_charge_pe_per_gev = mean_scintillation_charge / CALIBRATION_ENERGY_GEV
    cherenkov_charge_pe_per_gev = mean_cherenkov_charge / CALIBRATION_ENERGY_GEV
    scintillation_detected_pe_per_gev = mean_scintillation_pe / CALIBRATION_ENERGY_GEV
    cherenkov_detected_pe_per_gev = mean_cherenkov_pe / CALIBRATION_ENERGY_GEV

    calibration = {
        "energy_gev": CALIBRATION_ENERGY_GEV,
        "input_file": calibration_sample["input_file"],
        "events": calibration_sample["events"],
        "scintillation_charge_pe_per_gev": scintillation_charge_pe_per_gev,
        "cherenkov_charge_pe_per_gev": cherenkov_charge_pe_per_gev,
        "scintillation_detected_pe_per_gev": scintillation_detected_pe_per_gev,
        "cherenkov_detected_pe_per_gev": cherenkov_detected_pe_per_gev,
    }
    for name in [
        "scintillation_charge_pe_per_gev", "cherenkov_charge_pe_per_gev",
        "scintillation_detected_pe_per_gev", "cherenkov_detected_pe_per_gev",
    ]:
        if not math.isfinite(calibration[name]) or calibration[name] <= 0:
            raise ValueError(f"Calibration {name} must be finite and positive")
    return calibration


def reconstruct_event_energies(sample, calibration):
    scintillation_charge_factor = calibration["scintillation_charge_pe_per_gev"]
    cherenkov_charge_factor = calibration["cherenkov_charge_pe_per_gev"]
    scintillation_pe_factor = calibration["scintillation_detected_pe_per_gev"]
    cherenkov_pe_factor = calibration["cherenkov_detected_pe_per_gev"]

    scintillation_energy_charge = sample["scintillation_charge"] / scintillation_charge_factor
    cherenkov_energy_charge = sample["cherenkov_charge"] / cherenkov_charge_factor
    scintillation_energy_pe = sample["scintillation_detected_pe"] / scintillation_pe_factor
    cherenkov_energy_pe = sample["cherenkov_detected_pe"] / cherenkov_pe_factor

    # Average the paired energies of the same event, preserving S-C correlation.
    average_energy_charge = (scintillation_energy_charge + cherenkov_energy_charge) / 2.0
    average_energy_pe = (scintillation_energy_pe + cherenkov_energy_pe) / 2.0
    return {
        "scintillation_charge": scintillation_energy_charge,
        "cherenkov_charge": cherenkov_energy_charge,
        "average_charge": average_energy_charge,
        "scintillation_pe": scintillation_energy_pe,
        "cherenkov_pe": cherenkov_energy_pe,
        "average_pe": average_energy_pe,
    }


def ratio_or_none(numerator, denominator):
    if denominator == 0:
        return None
    return float(numerator / denominator)


def summarize_response(sample):
    mean_scintillation_charge = float(np.mean(sample["scintillation_charge"]))
    mean_cherenkov_charge = float(np.mean(sample["cherenkov_charge"]))
    mean_scintillation_pe = float(np.mean(sample["scintillation_detected_pe"]))
    mean_cherenkov_pe = float(np.mean(sample["cherenkov_detected_pe"]))
    energies = sample["reconstructed_energies"]
    mean_scintillation_energy_charge = float(np.mean(energies["scintillation_charge"]))
    mean_cherenkov_energy_charge = float(np.mean(energies["cherenkov_charge"]))
    mean_scintillation_energy_pe = float(np.mean(energies["scintillation_pe"]))
    mean_cherenkov_energy_pe = float(np.mean(energies["cherenkov_pe"]))
    truth_energy = sample["energy_gev"]

    scintillation_raw_ratio = ratio_or_none(mean_scintillation_charge, mean_scintillation_pe)
    cherenkov_raw_ratio = ratio_or_none(mean_cherenkov_charge, mean_cherenkov_pe)
    scintillation_calibrated_ratio = ratio_or_none(
        mean_scintillation_energy_charge, mean_scintillation_energy_pe
    )
    cherenkov_calibrated_ratio = ratio_or_none(
        mean_cherenkov_energy_charge, mean_cherenkov_energy_pe
    )
    return {
        "energy_gev": truth_energy,
        "events": sample["events"],
        "mean_scintillation_charge_pe_equivalents": mean_scintillation_charge,
        "mean_cherenkov_charge_pe_equivalents": mean_cherenkov_charge,
        "mean_scintillation_detected_pe": mean_scintillation_pe,
        "mean_cherenkov_detected_pe": mean_cherenkov_pe,
        "scintillation_raw_charge_over_pe": scintillation_raw_ratio,
        "cherenkov_raw_charge_over_pe": cherenkov_raw_ratio,
        "scintillation_calibrated_charge_over_pe": scintillation_calibrated_ratio,
        "cherenkov_calibrated_charge_over_pe": cherenkov_calibrated_ratio,
        "scintillation_charge_response": mean_scintillation_energy_charge / truth_energy,
        "cherenkov_charge_response": mean_cherenkov_energy_charge / truth_energy,
        "scintillation_pe_response": mean_scintillation_energy_pe / truth_energy,
        "cherenkov_pe_response": mean_cherenkov_energy_pe / truth_energy,
    }


# 4. Gaussian core fits and the stochastic-plus-constant resolution model.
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


# 5. Plot the requested quantities and the distributions used to calculate them.
def save_figure(figure, output_directory, name):
    import matplotlib.pyplot as plt

    figure.tight_layout()
    figure.savefig(output_directory / (name + ".png"), dpi=160)
    figure.savefig(output_directory / (name + ".pdf"))
    plt.close(figure)


def plot_raw_ratios(response_rows, output_directory):
    import matplotlib.pyplot as plt

    energies = []
    scintillation_ratios = []
    cherenkov_ratios = []
    for row in response_rows:
        energies.append(row["energy_gev"])
        scintillation_ratios.append(row["scintillation_raw_charge_over_pe"])
        cherenkov_ratios.append(row["cherenkov_raw_charge_over_pe"])

    figure, axis = plt.subplots(figsize=(8, 5))
    axis.plot(energies, scintillation_ratios, "o-", color=SCINTILLATION_COLOUR, label="Scintillation")
    axis.plot(energies, cherenkov_ratios, "s-", color=CHERENKOV_COLOUR, label="Cherenkov")
    axis.axhline(1.0, color="grey", linestyle="--", linewidth=1)
    axis.set_xlabel("Truth beam energy [GeV]")
    axis.set_ylabel("Mean total charge / mean total detected PE")
    axis.set_title("SiPM charge response relative to input PE")
    axis.grid(alpha=0.25)
    axis.legend()
    save_figure(figure, output_directory, "raw_charge_over_pe")


def plot_calibrated_ratios(response_rows, output_directory):
    import matplotlib.pyplot as plt

    energies = []
    scintillation_ratios = []
    cherenkov_ratios = []
    for row in response_rows:
        energies.append(row["energy_gev"])
        scintillation_ratios.append(row["scintillation_calibrated_charge_over_pe"])
        cherenkov_ratios.append(row["cherenkov_calibrated_charge_over_pe"])

    figure, axis = plt.subplots(figsize=(8, 5))
    axis.plot(energies, scintillation_ratios, "o-", color=SCINTILLATION_COLOUR, label="Scintillation")
    axis.plot(energies, cherenkov_ratios, "s-", color=CHERENKOV_COLOUR, label="Cherenkov")
    axis.axhline(1.0, color="grey", linestyle="--", linewidth=1)
    axis.axvline(CALIBRATION_ENERGY_GEV, color="grey", linestyle=":", linewidth=1)
    axis.set_xlabel("Truth beam energy [GeV]")
    axis.set_ylabel("Mean charge energy / mean detected-PE energy")
    axis.set_title(f"Independent calibrations at {CALIBRATION_ENERGY_GEV:g} GeV; anchor equals one")
    axis.grid(alpha=0.25)
    axis.legend()
    save_figure(figure, output_directory, "calibrated_charge_over_pe")


def plot_calibrated_response(response_rows, output_directory):
    import matplotlib.pyplot as plt

    energies = []
    scintillation_charge_response = []
    scintillation_pe_response = []
    cherenkov_charge_response = []
    cherenkov_pe_response = []
    for row in response_rows:
        energies.append(row["energy_gev"])
        scintillation_charge_response.append(row["scintillation_charge_response"])
        scintillation_pe_response.append(row["scintillation_pe_response"])
        cherenkov_charge_response.append(row["cherenkov_charge_response"])
        cherenkov_pe_response.append(row["cherenkov_pe_response"])

    figure, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
    scintillation_axis, cherenkov_axis = axes
    scintillation_axis.plot(energies, scintillation_charge_response, "o-", color=SCINTILLATION_COLOUR, label="Charge")
    scintillation_axis.plot(energies, scintillation_pe_response, "s--", color="black", label="Detected PE")
    cherenkov_axis.plot(energies, cherenkov_charge_response, "o-", color=CHERENKOV_COLOUR, label="Charge")
    cherenkov_axis.plot(energies, cherenkov_pe_response, "s--", color="black", label="Detected PE")
    scintillation_axis.set_title("Scintillation")
    cherenkov_axis.set_title("Cherenkov")
    scintillation_axis.set_ylabel("Mean reconstructed energy / truth energy")
    for axis in axes:
        axis.set_xlabel("Truth beam energy [GeV]")
        axis.set_ylim(0.95, 1.05)
        axis.axhline(0.99, color="grey", linestyle="--", linewidth=1)
        axis.axhline(1.0, color="grey", linestyle="--", linewidth=1)
        axis.axhline(1.01, color="grey", linestyle="--", linewidth=1)
        axis.axvline(CALIBRATION_ENERGY_GEV, color="grey", linestyle=":", linewidth=1)
        axis.grid(alpha=0.25)
        axis.legend()
    figure.suptitle(f"Four fixed SiPM calibrations derived at {CALIBRATION_ENERGY_GEV:g} GeV")
    save_figure(figure, output_directory, "calibrated_response")


def plot_timing_trends(samples, output_directory):
    import matplotlib.pyplot as plt

    energies = []
    scintillation_means = []
    scintillation_mpvs = []
    cherenkov_means = []
    cherenkov_mpvs = []
    for sample in samples:
        energies.append(sample["energy_gev"])
        scintillation_means.append(sample["scintillation_timing"]["mean_ns"])
        scintillation_mpvs.append(sample["scintillation_timing"]["mpv_ns"])
        cherenkov_means.append(sample["cherenkov_timing"]["mean_ns"])
        cherenkov_mpvs.append(sample["cherenkov_timing"]["mpv_ns"])

    figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    scintillation_axis, cherenkov_axis = axes
    scintillation_axis.plot(energies, scintillation_means, "o-", color=SCINTILLATION_COLOUR, label="Mean")
    scintillation_axis.plot(energies, scintillation_mpvs, "s--", color="black", label="Histogram MPV")
    cherenkov_axis.plot(energies, cherenkov_means, "o-", color=CHERENKOV_COLOUR, label="Mean")
    cherenkov_axis.plot(energies, cherenkov_mpvs, "s--", color="black", label="Histogram MPV")
    scintillation_axis.set_title("Scintillation")
    cherenkov_axis.set_title("Cherenkov")
    for axis in axes:
        axis.set_xlabel("Truth beam energy [GeV]")
        axis.set_ylabel("Fibre time of arrival [ns]")
        axis.grid(alpha=0.25)
        axis.legend()
    figure.suptitle(
        f"Equal weight per fibre; {TOA_MIN_NS:g} < ToA < {TOA_MAX_NS:g} ns; "
        f"MPV bin width {TOA_BIN_WIDTH_NS:g} ns"
    )
    save_figure(figure, output_directory, "toa_vs_energy")


def plot_energy_weighted_timing_trends(samples, output_directory):
    import matplotlib.pyplot as plt

    energies = []
    scintillation_means = []
    scintillation_mpvs = []
    cherenkov_means = []
    cherenkov_mpvs = []
    for sample in samples:
        energies.append(sample["energy_gev"])
        scintillation_means.append(sample["scintillation_energy_weighted_timing"]["mean_ns"])
        scintillation_mpvs.append(sample["scintillation_energy_weighted_timing"]["mpv_ns"])
        cherenkov_means.append(sample["cherenkov_energy_weighted_timing"]["mean_ns"])
        cherenkov_mpvs.append(sample["cherenkov_energy_weighted_timing"]["mpv_ns"])

    figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    scintillation_axis, cherenkov_axis = axes
    scintillation_axis.plot(energies, scintillation_means, "o-", color=SCINTILLATION_COLOUR, label="Energy-weighted mean")
    scintillation_axis.plot(energies, scintillation_mpvs, "s--", color="black", label="Energy-weighted histogram MPV")
    cherenkov_axis.plot(energies, cherenkov_means, "o-", color=CHERENKOV_COLOUR, label="Energy-weighted mean")
    cherenkov_axis.plot(energies, cherenkov_mpvs, "s--", color="black", label="Energy-weighted histogram MPV")
    scintillation_axis.set_title("Scintillation")
    cherenkov_axis.set_title("Cherenkov")
    for axis in axes:
        axis.set_xlabel("Truth beam energy [GeV]")
        axis.set_ylabel("Fibre time of arrival [ns]")
        axis.grid(alpha=0.25)
        axis.legend(fontsize=9)
    figure.suptitle(
        f"Weight = positive fibre charge / {CALIBRATION_ENERGY_GEV:g} GeV calibration; "
        f"{TOA_MIN_NS:g} < ToA < {TOA_MAX_NS:g} ns; MPV bins {TOA_BIN_WIDTH_NS:g} ns"
    )
    save_figure(figure, output_directory, "toa_energy_weighted_vs_energy")


def plot_resolution_trends(models, observable, output_directory):
    import matplotlib.pyplot as plt

    figure, axis = plt.subplots(figsize=(9, 6))
    curves = [
        ("scintillation_" + observable, "S", SCINTILLATION_COLOUR, "o"),
        ("cherenkov_" + observable, "C", CHERENKOV_COLOUR, "s"),
        ("average_" + observable, "(S+C)/2", AVERAGE_COLOUR, "^"),
    ]
    for key, label, colour, marker in curves:
        model = models[key]
        if model["status"] == "ok":
            stochastic_percent = 100.0 * model["stochastic_sqrt_gev"]
            constant_percent = 100.0 * model["constant"]
            label += f": a={stochastic_percent:.2f}% √GeV, b={constant_percent:.2f}%"
            curve_energies = np.linspace(min(model["energy_gev"]), max(model["energy_gev"]), 300)
            curve_resolutions = resolution_model(
                curve_energies, model["stochastic_sqrt_gev"], model["constant"]
            )
            axis.plot(curve_energies, curve_resolutions, color=colour)
        else:
            label += ": " + model["status"]
        axis.errorbar(
            model["energy_gev"], model["resolution"], yerr=model["resolution_error"],
            fmt=marker, color=colour, capsize=3, label=label,
        )

    observable_label = "waveform charge" if observable == "charge" else "detected PE"
    axis.set_title("SiPM " + observable_label + " energy resolution\n" + r"Fits: $\sqrt{a^2/E_{truth} + b^2}$")
    axis.set_xlabel("Truth beam energy [GeV]")
    axis.set_ylabel(r"Gaussian $\sigma_{reco}/\mu_{reco}$")
    axis.set_ylim(bottom=0)
    axis.grid(alpha=0.25)
    axis.legend(fontsize=10)
    save_figure(figure, output_directory, "resolution_" + observable)


def plot_energy_distributions(sample, observable, output_directory):
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 3, figsize=(15, 5))
    panels = [
        ("scintillation_" + observable, "S", SCINTILLATION_COLOUR),
        ("cherenkov_" + observable, "C", CHERENKOV_COLOUR),
        ("average_" + observable, "(S+C)/2", AVERAGE_COLOUR),
    ]
    for axis, (key, label, colour) in zip(axes, panels):
        result = sample["energy_fits"][key]
        fit = result["fit"]
        axis.stairs(result["histogram_counts"], result["histogram_edges_gev"], color=colour)
        if fit["status"] == "ok":
            fitted_energies = np.linspace(fit["fit_low_gev"], fit["fit_high_gev"], 300)
            fitted_counts = gaussian(fitted_energies, fit["amplitude"], fit["mean_gev"], fit["sigma_gev"])
            axis.plot(fitted_energies, fitted_counts, color="black", label="Gaussian core fit")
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
    figure.suptitle(
        f"{energy_label} GeV truth beam — {observable}; {sample['events']} events; "
        f"fixed {CALIBRATION_ENERGY_GEV:g} GeV calibration"
    )
    save_figure(figure, output_directory, f"energy_{energy_label}GeV_{observable}")


def plot_timing_distributions(sample, output_directory):
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    panels = [
        (sample["scintillation_timing"], "Scintillation", SCINTILLATION_COLOUR),
        (sample["cherenkov_timing"], "Cherenkov", CHERENKOV_COLOUR),
    ]
    for axis, (timing, label, colour) in zip(axes, panels):
        axis.stairs(timing["histogram_counts"], timing["histogram_edges_ns"], color=colour)
        if timing["mean_ns"] is not None:
            axis.axvline(timing["mean_ns"], color=colour, linestyle="--", label=f"Mean {timing['mean_ns']:.3f} ns")
            axis.axvline(timing["mpv_ns"], color="black", linestyle=":", label=f"MPV {timing['mpv_ns']:.2f} ns")
            axis.legend()
        axis.set_title(f"{label}; {timing['selected_channels']:,} selected fibres")
        axis.set_xlabel("Fibre time of arrival [ns]")
        axis.set_ylabel(f"Fibres / {TOA_BIN_WIDTH_NS:g} ns")
        axis.set_xlim(TOA_MIN_NS, TOA_MAX_NS)
        axis.grid(alpha=0.2)
    energy_label = f"{sample['energy_gev']:g}"
    figure.suptitle(f"{energy_label} GeV truth beam — strict {TOA_MIN_NS:g} < ToA < {TOA_MAX_NS:g} ns")
    save_figure(figure, output_directory, f"timing_{energy_label}GeV")


def plot_energy_weighted_timing_distributions(sample, output_directory):
    import matplotlib.pyplot as plt

    figure, axes = plt.subplots(1, 2, figsize=(12, 5))
    panels = [
        (sample["scintillation_energy_weighted_timing"], "Scintillation", SCINTILLATION_COLOUR),
        (sample["cherenkov_energy_weighted_timing"], "Cherenkov", CHERENKOV_COLOUR),
    ]
    for axis, (timing, label, colour) in zip(axes, panels):
        axis.stairs(timing["histogram_energy_gev"], timing["histogram_edges_ns"], color=colour)
        if timing["mean_ns"] is not None:
            axis.axvline(timing["mean_ns"], color=colour, linestyle="--", label=f"Weighted mean {timing['mean_ns']:.3f} ns")
            axis.axvline(timing["mpv_ns"], color="black", linestyle=":", label=f"Weighted MPV {timing['mpv_ns']:.2f} ns")
            axis.legend()
        axis.set_title(f"{label}; {timing['selected_channels']:,} positive-energy fibres")
        axis.set_xlabel("Fibre time of arrival [ns]")
        axis.set_ylabel(f"Summed calibrated fibre energy [GeV / {TOA_BIN_WIDTH_NS:g} ns]")
        axis.set_xlim(TOA_MIN_NS, TOA_MAX_NS)
        axis.grid(alpha=0.2)
    energy_label = f"{sample['energy_gev']:g}"
    figure.suptitle(f"{energy_label} GeV truth beam — charge-energy-weighted timing")
    save_figure(figure, output_directory, f"timing_energy_weighted_{energy_label}GeV")


# 6. Save numerical results, provenance and a simple local figure index.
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


def save_tables(samples, calibration, response_rows, models, output_directory, notices):
    import matplotlib

    write_json(output_directory / "calibration.json", calibration)
    write_csv(output_directory / "response.csv", response_rows)

    timing_rows = []
    weighted_timing_rows = []
    fit_rows = []
    event_rows = []
    sample_summaries = []
    for sample in samples:
        for key, label in [("scintillation_timing", "S"), ("cherenkov_timing", "C")]:
            timing = sample[key]
            timing_rows.append({
                "energy_gev": sample["energy_gev"], "signal": label,
                "total_channels": timing["total_channels"],
                "selected_channels": timing["selected_channels"],
                "nonfinite_channels": timing["nonfinite_channels"],
                "outside_window_channels": timing["outside_window_channels"],
                "mean_ns": timing["mean_ns"], "mpv_ns": timing["mpv_ns"],
                "bin_width_ns": TOA_BIN_WIDTH_NS,
                "tied_peak_centres_ns": json.dumps(timing["tied_peak_centres_ns"]),
            })

        weighted_signals = [
            ("scintillation_energy_weighted_timing", "S"),
            ("cherenkov_energy_weighted_timing", "C"),
        ]
        for key, label in weighted_signals:
            timing = sample[key]
            weighted_timing_rows.append({
                "energy_gev": sample["energy_gev"], "signal": label,
                "total_channels": timing["total_channels"],
                "selected_channels": timing["selected_channels"],
                "nonfinite_channels": timing["nonfinite_channels"],
                "outside_window_channels": timing["outside_window_channels"],
                "nonpositive_charge_channels": timing["nonpositive_charge_channels"],
                "total_selected_energy_gev": timing["total_selected_energy_gev"],
                "mean_ns": timing["mean_ns"], "mpv_ns": timing["mpv_ns"],
                "bin_width_ns": TOA_BIN_WIDTH_NS,
                "tied_peak_centres_ns": json.dumps(timing["tied_peak_centres_ns"]),
            })

        for estimator, result in sample["energy_fits"].items():
            fit_row = {
                "energy_gev": sample["energy_gev"], "events": sample["events"],
                "estimator": estimator, "sample_mean_gev": result["sample_mean_gev"],
                "sample_rms_gev": result["sample_rms_gev"],
            }
            for name, value in result["fit"].items():
                if name == "message":
                    continue
                if name == "covariance" and value is not None:
                    value = json.dumps(value, default=json_number)
                fit_row[name] = value
            fit_row["message"] = result["fit"].get("message", "")
            fit_rows.append(fit_row)

        energies = sample["reconstructed_energies"]
        for index in range(sample["events"]):
            event_rows.append({
                "input_file": sample["input_file"], "event_id": int(sample["event_ids"][index]),
                "truth_energy_gev": sample["energy_gev"],
                "scintillation_charge_pe_equivalents": sample["scintillation_charge"][index],
                "cherenkov_charge_pe_equivalents": sample["cherenkov_charge"][index],
                "scintillation_detected_pe": sample["scintillation_detected_pe"][index],
                "cherenkov_detected_pe": sample["cherenkov_detected_pe"][index],
                "scintillation_energy_charge_gev": energies["scintillation_charge"][index],
                "cherenkov_energy_charge_gev": energies["cherenkov_charge"][index],
                "average_energy_charge_gev": energies["average_charge"][index],
                "scintillation_energy_pe_gev": energies["scintillation_pe"][index],
                "cherenkov_energy_pe_gev": energies["cherenkov_pe"][index],
                "average_energy_pe_gev": energies["average_pe"][index],
            })

        sample_summaries.append({
            "input_file": sample["input_file"], "input_bytes": sample["input_bytes"],
            "input_mtime_ns": sample["input_mtime_ns"], "energy_gev": sample["energy_gev"],
            "pdg_id": sample["pdg_id"], "events": sample["events"],
            "scintillation_timing": sample["scintillation_timing"],
            "cherenkov_timing": sample["cherenkov_timing"],
            "scintillation_energy_weighted_timing": sample["scintillation_energy_weighted_timing"],
            "cherenkov_energy_weighted_timing": sample["cherenkov_energy_weighted_timing"],
            "energy_distributions": sample["energy_fits"],
            "provenance": sample["provenance"],
        })

    write_csv(output_directory / "timing.csv", timing_rows)
    write_csv(output_directory / "timing_energy_weighted.csv", weighted_timing_rows)
    write_csv(output_directory / "gaussian_fits.csv", fit_rows)
    write_csv(output_directory / "event_totals.csv", event_rows)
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
        })
    write_csv(output_directory / "resolution_models.csv", model_rows)

    summary = {
        "schema_version": 2,
        "created_at": datetime.now().astimezone().isoformat(),
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "settings": {
            "calibration_energy_gev": CALIBRATION_ENERGY_GEV,
            "expected_scintillation_pe_per_gev": EXPECTED_SCINTILLATION_PE_PER_GEV,
            "expected_cherenkov_pe_per_gev": EXPECTED_CHERENKOV_PE_PER_GEV,
            "toa_min_ns": TOA_MIN_NS, "toa_max_ns": TOA_MAX_NS,
            "toa_window_inclusive": False, "toa_bin_width_ns": TOA_BIN_WIDTH_NS,
            "timing_weight": "one per finite selected fibre",
            "additional_timing_weight": "fibre charge / respective 20 GeV charge calibration; positive charge only",
            "energy_weighted_mean_definition": "sum(fibre_energy_gev * toa_ns) / sum(fibre_energy_gev)",
            "energy_weighted_mpv_definition": "centre of largest summed-energy bin; earliest bin wins ties",
            "mpv_definition": "centre of most populated bin; earliest bin wins ties",
            "raw_ratio_definition": "mean event charge / mean event detected PE",
            "gaussian_histogram_bins": ENERGY_HISTOGRAM_BINS,
            "gaussian_core_sigmas": GAUSSIAN_CORE_SIGMAS,
            "gaussian_max_iterations": GAUSSIAN_MAX_ITERATIONS,
            "gaussian_convergence_fraction": GAUSSIAN_CONVERGENCE_FRACTION,
            "gaussian_minimum_events": MINIMUM_GAUSSIAN_EVENTS,
            "gaussian_minimum_occupied_core_bins": MINIMUM_OCCUPIED_CORE_BINS,
            "resolution_definition": "Gaussian sigma / Gaussian mean",
            "resolution_model": "sqrt(a*a / truth_energy_gev + b*b)",
            "resolution_errors": "fit covariance; calibration factors held fixed",
            "response_and_timing_errors": "descriptive central values without statistical error bars",
            "scope": "all SiPM fibres; no PMTs, energy-event cuts or containment correction",
        },
        "versions": {"python": sys.version.split()[0], "numpy": np.__version__,
                     "scipy": scipy.__version__, "uproot": uproot.__version__,
                     "awkward": ak.__version__, "matplotlib": matplotlib.__version__},
        "calibration": calibration,
        "response": response_rows,
        "samples": sample_summaries,
        "resolution_models": models,
        "warnings": notices,
    }
    write_json(output_directory / "summary.json", summary)
    return summary


def write_figure_index(output_directory):
    overview_names = [
        "raw_charge_over_pe", "calibrated_charge_over_pe", "calibrated_response",
        "toa_vs_energy", "toa_energy_weighted_vs_energy", "resolution_charge", "resolution_pe",
    ]
    parts = [
        '<!doctype html><meta charset="utf-8"><title>Electron scan analysis</title>',
        '<style>body{font:16px system-ui;max-width:1300px;margin:2rem auto;padding:0 1rem}',
        'img{max-width:100%}section{margin-bottom:3rem}</style>',
        '<h1>Digitized electron scan</h1>',
        f'<p>SiPM signals only. Calibration at {CALIBRATION_ENERGY_GEV:g} GeV. '
        f'Timing: strict {TOA_MIN_NS:g} &lt; ToA &lt; {TOA_MAX_NS:g} ns.',
        ' Timing and response points are descriptive; resolution errors come from Gaussian fit covariance.</p>',
        '<p><a href="calibration.json">Calibration</a> · <a href="summary.json">Full numerical summary</a>',
        ' · <a href="event_totals.csv">Event totals</a></p>',
    ]
    for name in overview_names:
        title = html.escape(name.replace("_", " ").capitalize())
        parts.append(f'<section><h2>{title}</h2><a href="{name}.pdf">PDF</a><br><img src="{name}.png"></section>')
    parts.append('<h2>Per-energy fit and timing diagnostics</h2>')
    for path in sorted((output_directory / "distributions").glob("*.png")):
        relative = "distributions/" + path.name
        parts.append(
            f'<details><summary>{html.escape(path.stem)}</summary>'
            f'<a href="{relative[:-4]}.pdf">PDF</a><br><img src="{relative}"></details>'
        )
    (output_directory / "index.html").write_text("\n".join(parts) + "\n")


# 7. Run the analysis in the same order as the requested comparisons.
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


def analyse(input_directory, output_parent):
    files = sorted(input_directory.glob("digi_*.root"))
    if not files:
        raise ValueError(f"No digi_*.root files in {input_directory}")

    samples = []
    seen_energies = set()
    seen_files = set()
    notices = []
    for path in files:
        if path.resolve() in seen_files:
            raise ValueError(f"Duplicate input file: {path}")
        seen_files.add(path.resolve())
        sample = read_electron_file(path)
        if sample["energy_gev"] in seen_energies:
            raise ValueError(f"Duplicate truth energy {sample['energy_gev']:g} GeV")
        seen_energies.add(sample["energy_gev"])
        if samples and sample["pdg_id"] != samples[0]["pdg_id"]:
            raise ValueError("Input scan mixes electron and positron species")
        samples.append(sample)
        print(f"Read {path.name}: {sample['events']} events at {sample['energy_gev']:g} GeV", flush=True)
    samples.sort(key=lambda sample: sample["energy_gev"])
    calibration = derive_calibration(samples)

    print(f"\nCalibration at {CALIBRATION_ENERGY_GEV:g} GeV:", flush=True)
    print(
        f"  S charge: {calibration['scintillation_charge_pe_per_gev']:.6f} PE-equivalents/GeV "
        f"(reference {EXPECTED_SCINTILLATION_PE_PER_GEV:g})"
    )
    print(
        f"  C charge: {calibration['cherenkov_charge_pe_per_gev']:.6f} PE-equivalents/GeV "
        f"(reference {EXPECTED_CHERENKOV_PE_PER_GEV:g})"
    )
    print(f"  S detected PE: {calibration['scintillation_detected_pe_per_gev']:.6f} PE/GeV")
    print(f"  C detected PE: {calibration['cherenkov_detected_pe_per_gev']:.6f} PE/GeV\n", flush=True)

    response_rows = []
    for sample in samples:
        sample["reconstructed_energies"] = reconstruct_event_energies(sample, calibration)
        sample["scintillation_energy_weighted_timing"] = finish_energy_weighted_timing(
            sample["scintillation_energy_weighted_timing"],
            calibration["scintillation_charge_pe_per_gev"],
        )
        sample["cherenkov_energy_weighted_timing"] = finish_energy_weighted_timing(
            sample["cherenkov_energy_weighted_timing"],
            calibration["cherenkov_charge_pe_per_gev"],
        )
        energies = sample["reconstructed_energies"]
        sample["energy_fits"] = {
            "scintillation_charge": fit_gaussian_core(energies["scintillation_charge"]),
            "cherenkov_charge": fit_gaussian_core(energies["cherenkov_charge"]),
            "average_charge": fit_gaussian_core(energies["average_charge"]),
            "scintillation_pe": fit_gaussian_core(energies["scintillation_pe"]),
            "cherenkov_pe": fit_gaussian_core(energies["cherenkov_pe"]),
            "average_pe": fit_gaussian_core(energies["average_pe"]),
        }
        response = summarize_response(sample)
        response_rows.append(response)
        for name, value in response.items():
            if value is None:
                notices.append(f"{sample['energy_gev']:g} GeV: undefined {name} (zero denominator)")
        for name, result in sample["energy_fits"].items():
            fit = result["fit"]
            if fit["status"] != "ok":
                notices.append(f"{sample['energy_gev']:g} GeV {name}: {fit['status']}")
            elif not fit["converged"]:
                notices.append(f"{sample['energy_gev']:g} GeV {name}: fit range did not converge within iteration limit")
        for name in ["scintillation_timing", "cherenkov_timing",
                     "scintillation_energy_weighted_timing", "cherenkov_energy_weighted_timing"]:
            if sample[name]["selected_channels"] == 0:
                notices.append(f"{sample['energy_gev']:g} GeV {name}: no contributing ToAs in strict window")

    models = {
        "scintillation_charge": fit_resolution_trend(samples, "scintillation_charge"),
        "cherenkov_charge": fit_resolution_trend(samples, "cherenkov_charge"),
        "average_charge": fit_resolution_trend(samples, "average_charge"),
        "scintillation_pe": fit_resolution_trend(samples, "scintillation_pe"),
        "cherenkov_pe": fit_resolution_trend(samples, "cherenkov_pe"),
        "average_pe": fit_resolution_trend(samples, "average_pe"),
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

    summary = save_tables(samples, calibration, response_rows, models, output_directory, notices)
    plot_raw_ratios(response_rows, output_directory)
    plot_calibrated_ratios(response_rows, output_directory)
    plot_calibrated_response(response_rows, output_directory)
    plot_timing_trends(samples, output_directory)
    plot_energy_weighted_timing_trends(samples, output_directory)
    plot_resolution_trends(models, "charge", output_directory)
    plot_resolution_trends(models, "pe", output_directory)
    for sample in samples:
        plot_energy_distributions(sample, "charge", distributions)
        plot_energy_distributions(sample, "pe", distributions)
        plot_timing_distributions(sample, distributions)
        plot_energy_weighted_timing_distributions(sample, distributions)
        print(f"Saved figures for {sample['energy_gev']:g} GeV", flush=True)
    write_figure_index(output_directory)
    for notice in notices:
        print("Warning: " + notice, flush=True)
    print(f"\nResults: {output_directory}", flush=True)
    return output_directory, summary


def main(argv=None):
    analysis_directory = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", type=Path, default=analysis_directory / "electrons_2000")
    parser.add_argument("--output-dir", type=Path, default=analysis_directory / "electron-scan-results",
                        help="parent of a new timestamped results directory")
    args = parser.parse_args(argv)
    try:
        analyse(args.input_dir.expanduser().resolve(), args.output_dir.expanduser().resolve())
    except (ValueError, KeyError, OSError, TypeError) as error:
        print(f"Electron analysis failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
