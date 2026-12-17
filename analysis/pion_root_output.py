"""Preserve a digitized ROOT file and add calibrated channels and event features.

Each output is a binary copy of its input with one additional TTree named
calibrated. The original simulation, processed, digitized and parameter objects
are retained. New variable-length arrays keep the original channel ordering.
"""
import hashlib
import json
import os
from pathlib import Path
import shutil

import awkward as ak
import numpy as np
import uproot
from uproot.source.file import MemmapSource
from uproot.source.futures import TrivialExecutor

CHANNEL_THRESHOLD_GEV = 0.010
TIME_MIN_NS = 16.0
TIME_MAX_NS = 24.0
EXPORT_CHUNK_EVENTS = 500


def module_centres(metadata):
    """Return local X/Y tower centres in mm, using the run's saved geometry."""
    geometry = metadata["geometry"]
    nx = geometry["n_modules_x"]
    ny = geometry["n_modules_y"]
    radius = geometry["tube_radius_mm"]
    pitch_x = 2.0 * radius * geometry["fibers_columns"]
    pitch_y = geometry["packing_factor"] * radius * geometry["fibers_rows"]
    if geometry["rotated_modules"]:
        pitch_x, pitch_y = pitch_y, pitch_x
    module_map = geometry["module_map"]
    active = geometry["active_modules"]
    if nx <= 0 or ny <= 0 or active <= 0 or len(module_map) != nx * ny:
        raise ValueError("Invalid saved module-map dimensions")
    if not np.isfinite([pitch_x, pitch_y]).all() or min(pitch_x, pitch_y) <= 0:
        raise ValueError("Invalid saved module pitches")
    x = np.full(active, np.nan)
    y = np.full(active, np.nan)
    for slot, tower in enumerate(module_map):
        if tower == -1:
            continue
        if tower < 0 or tower >= active or np.isfinite(x[tower]):
            raise ValueError("Invalid or duplicated saved module ID")
        x[tower] = pitch_x * ((nx - 1) / 2.0 - slot % nx)
        y[tower] = pitch_y * (slot // nx - (ny - 1) / 2.0)
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Saved module map omits an active tower")
    return x, y


def weighted_barycentre(energies, coordinates, time_window=False):
    """Use positive energies, renormalizing after any coordinate/time selection."""
    selected = (energies > 0) & np.isfinite(coordinates)
    if time_window:
        selected = selected & (coordinates >= TIME_MIN_NS) & (coordinates <= TIME_MAX_NS)
    weights = ak.where(selected, energies, 0.0)
    safe_coordinates = ak.where(selected, coordinates, 0.0)
    energy_sum = ak.to_numpy(ak.sum(weights, axis=1))
    weighted_sum = ak.to_numpy(ak.sum(weights * safe_coordinates, axis=1))
    barycentre = np.full(len(energy_sum), np.nan)
    np.divide(weighted_sum, energy_sum, out=barycentre, where=energy_sum > 0)
    return barycentre, energy_sum


def event_barycentres(scintillation, cherenkov, observable):
    """Save S, C and S+C barycentres, using both SiPM fibres and PMT towers."""
    combined = {}
    for name in ["energy", "x", "y", "time"]:
        combined[name] = ak.concatenate([scintillation[name], cherenkov[name]], axis=1)
    groups = [("scintillation", scintillation), ("cherenkov", cherenkov), ("combined", combined)]
    result = {}
    for name, channels in groups:
        x, spatial_energy = weighted_barycentre(channels["energy"], channels["x"])
        y, unused_energy = weighted_barycentre(channels["energy"], channels["y"])
        time, timing_energy = weighted_barycentre(channels["energy"], channels["time"], time_window=True)
        result[f"{name}_barycentre_x_{observable}_mm"] = x
        result[f"{name}_barycentre_y_{observable}_mm"] = y
        result[f"{name}_barycentre_time_{observable}_ns"] = time
        result[f"{name}_barycentre_xy_energy_{observable}_gev"] = spatial_energy
        result[f"{name}_barycentre_time_energy_{observable}_gev"] = timing_energy
        result[f"{name}_barycentre_xy_valid_{observable}"] = spatial_energy > 0
        result[f"{name}_barycentre_time_valid_{observable}"] = timing_energy > 0
    return result


def calibrated_chunk(signals, metadata, calibration, chi):
    """Calibrate every channel and calculate event features without timing cuts on energy."""
    if not np.isfinite(chi) or not 0 <= chi < 1:
        raise ValueError("ROOT-export chi must be finite and satisfy 0 <= chi < 1")
    centre_x, centre_y = module_centres(metadata)
    groups = {}
    output = {"EventID": ak.to_numpy(signals["EventID"]).astype(np.int32)}
    for prefix in ["ScinSiPM", "CherSiPM", "ScinPMT", "CherPMT"]:
        is_sipm = prefix.endswith("SiPM")
        fields = ["TowerID", "nDetectedPE", "ToA"]
        if is_sipm:
            fields += ["FiberID", "charge", "x", "y"]
        for field in fields:
            if prefix + "." + field not in signals.fields:
                raise ValueError(f"Missing ROOT-export branch {prefix}.{field}")
        towers = signals[prefix + ".TowerID"]
        lengths = ak.num(towers, axis=1)
        for field in fields:
            if not ak.all(ak.num(signals[prefix + "." + field], axis=1) == lengths):
                raise ValueError(f"Mismatched ROOT-export channel vectors for {prefix}")
        flat_towers = ak.to_numpy(ak.flatten(towers))
        if flat_towers.dtype.kind not in "iu" or np.any(flat_towers < 0) or np.any(flat_towers >= len(centre_x)):
            raise ValueError(f"Invalid tower IDs in {prefix}")
        sipm_ids = metadata["geometry"]["sipm_modules"]
        if not np.all(np.isin(flat_towers, sipm_ids) == is_sipm):
            raise ValueError(f"Readout type disagrees with saved geometry for {prefix}")
        counts = signals[prefix + ".nDetectedPE"]
        flat_counts = ak.to_numpy(ak.flatten(counts))
        if not np.isfinite(flat_counts).all() or np.any(flat_counts < 0) or np.any(flat_counts != np.floor(flat_counts)):
            raise ValueError(f"Invalid detected PE in {prefix}")

        signal_name = "scintillation" if prefix.startswith("Scin") else "cherenkov"
        pe_factor = calibration[signal_name + "_detected_pe_per_gev"]
        energy_pe = counts / pe_factor
        energy_charge = energy_pe
        output[prefix + ".TowerID"] = ak.values_astype(towers, np.int32)
        output[prefix + ".energy_pe_gev"] = energy_pe
        if is_sipm:
            charges = signals[prefix + ".charge"]
            if not np.isfinite(ak.to_numpy(ak.flatten(charges))).all():
                raise ValueError(f"Nonfinite charge in {prefix}")
            energy_charge = charges / calibration[signal_name + "_charge_pe_per_gev"]
            output[prefix + ".energy_charge_gev"] = energy_charge
            fibre_ids = ak.to_numpy(ak.flatten(signals[prefix + ".FiberID"]))
            maximum_fibres = metadata["geometry"]["fibers_columns"] * metadata["geometry"]["fibers_rows"] // 2
            if fibre_ids.dtype.kind not in "iu" or np.any(fibre_ids < 0) or np.any(fibre_ids >= maximum_fibres):
                raise ValueError(f"Invalid fibre IDs in {prefix}")
            output[prefix + ".FiberID"] = ak.values_astype(signals[prefix + ".FiberID"], np.int32)
            x = signals[prefix + ".x"]
            y = signals[prefix + ".y"]
            output[f"n_{signal_name}_sipm_above_10mev_charge"] = ak.to_numpy(
                ak.sum(energy_charge > CHANNEL_THRESHOLD_GEV, axis=1)
            ).astype(np.int32)
            output[f"n_{signal_name}_sipm_above_10mev_pe"] = ak.to_numpy(
                ak.sum(energy_pe > CHANNEL_THRESHOLD_GEV, axis=1)
            ).astype(np.int32)
        else:
            x = ak.unflatten(centre_x[flat_towers], lengths)
            y = ak.unflatten(centre_y[flat_towers], lengths)
        if not np.isfinite(ak.to_numpy(ak.flatten(x))).all() or not np.isfinite(ak.to_numpy(ak.flatten(y))).all():
            raise ValueError(f"Nonfinite channel position in {prefix}")
        groups[prefix] = {"charge": energy_charge, "pe": energy_pe,
                          "x": x, "y": y, "time": signals[prefix + ".ToA"]}

    for observable in ["charge", "pe"]:
        scintillation = {}
        cherenkov = {}
        scintillation["energy"] = ak.concatenate([groups["ScinSiPM"][observable], groups["ScinPMT"][observable]], axis=1)
        cherenkov["energy"] = ak.concatenate([groups["CherSiPM"][observable], groups["CherPMT"][observable]], axis=1)
        for field in ["x", "y", "time"]:
            scintillation[field] = ak.concatenate([groups["ScinSiPM"][field], groups["ScinPMT"][field]], axis=1)
            cherenkov[field] = ak.concatenate([groups["CherSiPM"][field], groups["CherPMT"][field]], axis=1)
        scintillation_energy = ak.to_numpy(ak.sum(scintillation["energy"], axis=1))
        cherenkov_energy = ak.to_numpy(ak.sum(cherenkov["energy"], axis=1))
        output[f"scintillation_energy_{observable}_gev"] = scintillation_energy
        output[f"cherenkov_energy_{observable}_gev"] = cherenkov_energy
        output[f"dual_readout_energy_{observable}_gev"] = (scintillation_energy - chi * cherenkov_energy) / (1.0 - chi)
        output.update(event_barycentres(scintillation, cherenkov, observable))
    output["chi"] = np.full(len(output["EventID"]), chi)
    return output


def write_calibrated_root_file(sample, calibration, calibration_source, chi, output_directory):
    """Copy the complete input, then append an entry-aligned calibrated TTree."""
    source = Path(sample["input_file"])
    name = source.name
    if name.startswith("digi_"):
        name = name[5:]
    destination = output_directory / ("calibrated_" + name)
    if destination.exists() or destination.resolve() == source.resolve():
        raise ValueError(f"ROOT output already exists or aliases input: {destination}")
    temporary = destination.with_name(destination.name + ".tmp")
    if temporary.exists():
        raise ValueError(f"ROOT temporary output already exists: {temporary}")
    output_directory.mkdir(parents=True, exist_ok=True)
    feature_parts = {}
    try:
        shutil.copyfile(source, temporary)
        with uproot.open(
            temporary, handler=MemmapSource,
            decompression_executor=TrivialExecutor(), interpretation_executor=TrivialExecutor(),
        ) as original:
            if "calibrated" in original:
                raise ValueError("Input already has a calibrated tree")
            signal_tree = original["digitized"]
            if signal_tree.num_entries != sample["events"]:
                raise ValueError("ROOT-export entry count changed")
            metadata = sample["provenance"]["SimulationMetadata"]
            branches = ["EventID"]
            for prefix in ["ScinSiPM", "CherSiPM", "ScinPMT", "CherPMT"]:
                fields = ["TowerID", "nDetectedPE", "ToA"]
                if prefix.endswith("SiPM"):
                    fields += ["FiberID", "charge", "x", "y"]
                for field in fields:
                    branches.append(prefix + "." + field)
            with uproot.update(temporary) as updated:
                tree = None
                for start in range(0, sample["events"], EXPORT_CHUNK_EVENTS):
                    stop = min(start + EXPORT_CHUNK_EVENTS, sample["events"])
                    signals = signal_tree.arrays(branches, entry_start=start, entry_stop=stop, library="ak")
                    if not np.array_equal(ak.to_numpy(signals["EventID"]), sample["event_ids"][start:stop]):
                        raise ValueError("ROOT-export EventID alignment mismatch")
                    data = calibrated_chunk(signals, metadata, calibration, chi)
                    for observable in ["charge", "pe"]:
                        for signal in ["scintillation", "cherenkov", "dual_readout"]:
                            key = f"{signal}_energy_{observable}_gev"
                            expected = sample["reconstructed_energies"][signal + "_" + observable][start:stop]
                            if not np.allclose(data[key], expected, rtol=1e-12, atol=1e-10):
                                raise ValueError(f"ROOT-export event totals disagree with analysis: {key}")
                    if tree is None:
                        types = {}
                        for key, values in data.items():
                            if isinstance(values, ak.Array):
                                types[key] = "var * int32" if key.endswith(("TowerID", "FiberID")) else "var * float64"
                            else:
                                types[key] = values.dtype
                        tree = updated.mktree("calibrated", types)
                    tree.extend(data)
                    for key, values in data.items():
                        if "_barycentre_" in key or key.startswith("n_"):
                            feature_parts.setdefault(key, []).append(values)
                updated["parameters/PionAnalysisMetadata"] = json.dumps({
                    "schema_version": 1,
                    "exporter_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                    "source_file": str(source), "events": sample["events"],
                    "electron_calibration": calibration, "calibration_source": calibration_source,
                    "chi": chi, "dual_readout": "(S-chi*C)/(1-chi), evaluated per event in both versions",
                    "channel_count_threshold_gev": CHANNEL_THRESHOLD_GEV,
                    "channel_count_selection": "SiPM energy strictly > threshold; no timing selection",
                    "spatial_barycentre": "positive calibrated-energy weights; all SiPM fibres and PMT towers",
                    "combined_barycentre": "pooled S+C positive energies, not signed dual-readout weights",
                    "coordinates": "calorimeter-local mm; SiPM saved x/y; PMT saved-geometry tower centres",
                    "time_barycentre": f"positive energy weights, finite ToA, inclusive {TIME_MIN_NS:g} <= ToA <= {TIME_MAX_NS:g} ns; renormalized",
                    "time_min_ns": TIME_MIN_NS, "time_max_ns": TIME_MAX_NS, "time_window_inclusive": True,
                    "timing_measurements": "SiPM digitized threshold crossing; PMT pre-sensor cumulative PE threshold",
                    "undefined_barycentre": "NaN with valid=false and zero selected weight",
                    "channel_arrays": "TTree variable-length leaf arrays; original digitized vector order and IDs retained",
                    "energy_units": "GeV; original signal trees and metadata remain unchanged",
                }, allow_nan=False)
        os.replace(temporary, destination)
    except Exception:
        temporary.unlink(missing_ok=True)
        raise
    features = {}
    for key, parts in feature_parts.items():
        features[key] = np.concatenate(parts)
    info = {"path": "root/" + destination.name, "source_file": str(source),
            "events": sample["events"], "tree": "calibrated", "bytes": destination.stat().st_size}
    return info, features
