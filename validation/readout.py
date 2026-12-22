"""Event alignment, campaign integrity and the TB2026 channel map."""
import argparse
import csv
from pathlib import Path

import awkward as ak
import numpy as np
import uproot

from campaign import BEAMS, CASES, MODES, digest, load, points, project, require, verify

SIGNALS = {"S": ("VectorSignals", "VecSPMT", "Scin"), "C": ("VectorSignalsCher", "VecCPMT", "Cher")}
WIDTH = 512
MODULES = 80
CHANNELS = 10 * WIDTH


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--campaign", required=True, type=Path)
    return parser.parse_args().campaign.resolve()


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def open_root(path):
    # Local memory mapping and synchronous reads also work on restricted batch nodes.
    return uproot.open(str(path), handler=uproot.source.file.MemmapSource,
                       decompression_executor=uproot.source.futures.TrivialExecutor(),
                       interpretation_executor=uproot.source.futures.TrivialExecutor(),
                       array_cache=None)


def order(ids, n):
    indices = np.argsort(ids)
    require(np.array_equal(ids[indices], np.arange(n)), "Duplicate, missing or invalid EventID")
    return indices


def array(tree, name, indices):
    return ak.to_numpy(tree[name].array(), allow_missing=False)[indices]


def samples(root):
    manifest = load(root/"manifest.json")
    require(manifest["attenuation_mm"] == CASES, "Attenuation settings changed")
    for case in CASES:
        for beam in BEAMS:
            for run, energy, n in points(manifest["profile"], beam):
                yield case, beam, run, energy, n


def metadata(folder, run):
    return load(folder/f"DREMTubesout_Run{run}.metadata.json")


def entrance(geometry):
    g = geometry
    x, y = project(0, 0, g["module_length_mm"], 0, g["horizontal_rotation_deg"], g["vertical_rotation_deg"])
    offset = np.hypot(x + g["x_shift_mm"] - 7.5, y + g["y_shift_mm"] + 7.5)
    require(offset < 0.1, f"Beam misses active entrance centre by {offset:.3f} mm")
    return float(offset)


def geometry_map(folder):
    g = metadata(folder, 0)["geometry"]
    offset = entrance(g)
    modules = g["sipm_modules"]
    require(g["active_modules"] == MODULES and len(set(modules)) == len(modules) == 10
            and g["fibers_columns"]*g["fibers_rows"] == 2*WIDTH, "Unexpected TB2026 layout")
    towers = sorted(rows(folder/"towers.csv"), key=lambda row: int(row["tower_id"]))
    require([int(t["tower_id"]) for t in towers] == list(range(MODULES)), "Invalid tower numbering")
    for i, t in enumerate(towers):
        slot = modules.index(i) if i in modules else -1
        require(int(t["sipm_slot"]) == slot and t["readout"] == ("SiPM" if slot >= 0 else "PMT")
                and int(t["output_index_base"]) == (slot*WIDTH if slot >= 0 else i), "Wrong tower mapping")
    fibres = {k: {} for k in SIGNALS}
    for row in rows(folder/"fibers.csv"):
        k = row["fiber_type"]
        tower, fibre, idx = (int(row[key]) for key in ("tower_id", "copynumber", "output_index"))
        require(0 <= fibre < WIDTH and tower in modules and idx == modules.index(tower)*WIDTH + fibre
                and row["output_vector"] == SIGNALS[k][0] and idx not in fibres[k], "Wrong fibre mapping")
        x, y = map(float, (row["x"], row["y"]))
        u, v = project(x, y, g["module_length_mm"], 0, g["horizontal_rotation_deg"], g["vertical_rotation_deg"])
        dx, dy = u + g["x_shift_mm"] - 7.5, v + g["y_shift_mm"] + 7.5
        fibres[k][idx] = dict(kind=k, tower=tower, fibre=fibre, index=idx, x=x, y=y, dx=dx, dy=dy,
                              radius=float(np.hypot(dx, dy)))
    selected, footprint = [], []
    for k in SIGNALS:
        require(len(fibres[k]) == CHANNELS, "Incomplete fibre map")
        inside = [f for f in fibres[k].values() if max(abs(f["dx"]), abs(f["dy"])) <= 20]
        require(len(inside) >= 5, f"Insufficient {k} fibres within footprint")
        footprint.extend(inside)
        selected.extend(sorted(inside, key=lambda f: (f["radius"], f["index"]))[:5])
    return dict(selected=selected, footprint=footprint, offset_mm=offset), fibres, towers


def check_inputs(root, post=False):
    """Check all saved hashes before consuming any measurements."""
    manifest = load(root/"manifest.json")
    ref = root/"nominal/electron/on"
    maps = {name: digest(ref/name) for name in ("towers.csv", "fibers.csv")}
    for case, beam, run, energy, n in samples(root):
        folder = root/case/beam
        if run == 0:
            for mode in MODES:
                verify(folder/mode)
                if case == "nominal" and mode != "before":
                    binary = load(folder/mode/"complete.json")["spec"]["binary_sha256"]
                    require(binary == manifest["native_sha256"], f"Wrong production build {folder/mode}")
                for name, value in maps.items():
                    require(value == digest(folder/mode/name), f"Geometry mismatch {folder/mode/name}")
        if post:
            out = folder/"post"/str(run)
            verify(out)
            spec = load(out/"complete.json")["spec"]
            source = folder/"on"/f"DREMTubesout_Run{run}.root"
            require(spec["binary_sha256"] == manifest["digitizer_sha256"], "Unexpected digitizer")
            require(spec["source"] == digest(source) and spec["metadata"] == digest(source.with_suffix(".metadata.json")),
                    f"Stale postprocessing {out}")
    return geometry_map(ref)
