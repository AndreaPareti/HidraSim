#!/usr/bin/env python3
"""Verify every retained signal and truth branch, matched by event number."""
from collections import Counter
from contextlib import ExitStack
import re

import awkward as ak
import numpy as np

from campaign import BEAMS, CASES, MODES, card, digest, load, require, save
from readout import (CHANNELS, MODULES, SIGNALS, arguments, array, check_inputs, metadata,
                     open_root, order, samples, write_csv)

LEGACY = set("""PrimaryParticleEnergy PrimaryPDGID PrimaryX PrimaryY EnergyDepCalo EnergyScin
 EnergyCher PSEnergy BackscatterEnergy EscapedEnergyl EscapedEnergyd NofPMTScinDet NofPMTCherDet
 NofSiPMScinDet NofSiPMCherDet EventID VectorSignals VectorSignalsCher VecTowerE VecSPMT
 VecCPMT VecLeakCounter""".split())


def exact(a, b, label):
    require(a.dtype == b.dtype and a.shape == b.shape, f"Format changed: {label}")
    # Reinterpret each scalar at the original width to include signed zeros and NaN payloads.
    bits = np.dtype(f"u{a.itemsize}")
    unequal = a.view(bits) != b.view(bits)
    if unequal.any():
        i = np.unravel_index(unequal.argmax(), a.shape)
        suffix = f", channel {i[1]}" if a.ndim == 2 else ""
        raise ValueError(f"{label} changed at EventID {i[0]}{suffix}: {a[i]} vs {b[i]}")


def settings(folder, manifest, case, beam, run, n):
    ref = metadata(folder/"on", run)
    for mode in MODES:
        path = folder/mode
        m = metadata(path, run)
        macro = card(manifest["profile"], beam, mode == "off")
        require((path/"run.mac").read_text() == macro, f"Wrong macro {path}")
        commands = macro.splitlines()
        end = [i for i, line in enumerate(commands) if line.startswith("/run/beamOn ")][run]
        require(m["commands_through_run_start"] == ["/control/execute run.mac"] + commands[:end+1],
                f"Run history mismatch {path} {run}")
        require(m["threads"] == manifest["threads"] and m["run_id"] == run and m["requested_events"] == n,
                f"Run mismatch {path} {run}")
        geo = dict(m["geometry"])
        if mode == "before":  # The historical schema predates the counter flag.
            geo.setdefault("backscatter_enabled", True)
        require(geo == ref["geometry"] and geo["backscatter_enabled"] and m["physics"] == ref["physics"]
                and m["physics"]["reference_list"] == "FTFP_BERT", f"Incompatible setup {path}")
        s, c = CASES[case]
        require(m["signal_helper_defaults"] == dict(scin_attenuation_length_mm=s, cher_attenuation_length_mm=c,
                scin_pe_per_MeV=9.5, cher_pe_per_photon=0.153, birks_constant_mm_per_MeV=0.126),
                f"Incompatible legacy response {path}")
        if mode != "before":
            require(m["readout"] == ref["readout"] and m["binning"] == ref["binning"]
                    and m["geant4_version"] == ref["geant4_version"], f"Different SD setup {path}")


def audit_point(folder, run, n, beam, energy, selection):
    paired = {}
    with ExitStack() as stack:
        trees, indices = {}, {}
        for mode in MODES:
            path = folder/mode/f"DREMTubesout_Run{run}.root"
            t = stack.enter_context(open_root(path))["DREMTubesout"]
            trees[mode] = t
            ids = t["EventID"].array(library="np")
            indices[mode] = order(ids, n)
            require(LEGACY.issubset(t.keys()), f"Missing legacy branches {LEGACY-set(t.keys())} in {path}")
            require(np.all(t["PrimaryPDGID"].array(library="np") == BEAMS[beam][1])
                    and np.all(t["PrimaryParticleEnergy"].array(library="np") == energy*1000), f"Wrong beam {path}")
            for k, (sipm, pmt, name) in SIGNALS.items():
                hit = "DREMT" + name + "."
                if mode != "before":
                    require(ak.sum(ak.num(t[hit+"nDetectedPE"].array())) > 0 if mode == "on"
                            else all(ak.sum(ak.num(t[key].array())) == 0 for key in t.keys() if key.startswith(hit)),
                            f"Unexpected SD activity in {path}")
        require(set(trees["on"].keys()) == set(trees["off"].keys()), "SD mode schema changed")
        branches = sorted(key for key in trees["on"].keys() if not key.startswith(("DREMTScin.", "DREMTCher.")))
        require(set(trees["before"].keys()) == LEGACY, "Unexpected reference schema")
        for key in branches:
            ref = array(trees["on"], key, indices["on"])
            if key in ("VectorSignals", "VectorSignalsCher", "VecSPMT", "VecCPMT"):
                size = CHANNELS if key.startswith("Vector") else MODULES
                require(ref.shape == (n, size) and np.isfinite(ref).all() and (ref >= 0).all()
                        and (ref == np.floor(ref)).all(), f"Invalid {key} {folder}")
            for mode in MODES:
                if mode == "before" and key not in LEGACY:
                    continue
                value = ref if mode == "on" else array(trees[mode], key, indices[mode])
                if mode != "on":
                    exact(ref, value, f"{folder} run {run} on vs {mode} {key}")
                for k, (sipm, _, _) in SIGNALS.items():
                    if key == sipm:
                        paired[mode+k] = value[:, [f["index"] for f in selection if f["kind"] == k]].copy()
        return paired, branches


def audit(root):
    manifest = load(root/"manifest.json")
    mapping, _, _ = check_inputs(root)
    save(root/"selection.json", mapping)
    warnings, results, counts = {}, [], []
    for case, beam, run, energy, n in samples(root):
        folder = root/case/beam
        settings(folder, manifest, case, beam, run, n)
        if run == 0:
            warnings[case+"/"+beam] = {m: dict(Counter(re.findall(r"G4Exception\s*:\s*(\w+)",
                (folder/m/"run.log").read_text(errors="replace")))) for m in MODES}
        paired, branches = audit_point(folder, run, n, beam, energy, mapping["selected"])
        np.savez_compressed(folder/f"stepping_{energy}.npz", **paired)
        results.append(dict(case=case, beam=beam, energy=energy, events=n, before_branches=len(LEGACY),
                            off_branches=len(branches), sipm_entries=2*n*CHANNELS, pmt_entries=2*n*MODULES,
                            differences=0))
        for i, f in enumerate(mapping["selected"]):
            values = paired["before"+f["kind"]][:, i % 5]
            hits = int(np.count_nonzero(values))
            assess = case == "nominal" and energy == 40 and n >= 1000
            counts.append(dict(case=case, beam=beam, energy=energy, **f, events=n, matches=n, nonzero=hits,
                               occupancy=hits/n, adequate=hits >= 100 if assess else None))
        print(case, beam, energy, n, "events matched", flush=True)
    write_csv(root/"stepping.csv", results)
    write_csv(root/"illumination.csv", counts)
    require(all(r["adequate"] is not False for r in counts), "Insufficient 40 GeV illumination, see illumination.csv")
    return dict(status="passed", results=results, warnings=warnings, before=sorted(LEGACY), off=branches,
                manifest=digest(root/"manifest.json"))


def main(root):
    try:
        save(root/"stepping.json", audit(root))
    except Exception as error:
        save(root/"stepping.json", dict(status="failed", error=str(error)))
        raise


if __name__ == "__main__":
    main(arguments(__doc__))
