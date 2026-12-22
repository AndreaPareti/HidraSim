#!/usr/bin/env python3
"""Compare real postprocessed PE with legacy vectors and independently check thinning."""
import json
import numpy as np
import awkward as ak

from campaign import BEAMS, CASES, digest, load, require, save
from readout import (CHANNELS, MODULES, WIDTH, SIGNALS, arguments, check_inputs, metadata,
                     open_root, order, samples, write_csv)
from statistics_pe import shifts
from run_validation import config


def flat(x):
    return ak.to_numpy(ak.flatten(x), allow_missing=False)


def event_rows(columns):
    counts = ak.to_numpy(ak.num(columns[0]))
    require(all(np.array_equal(ak.to_numpy(ak.num(c)), counts) for c in columns[1:]),
            "Inconsistent sparse vector lengths")
    return np.repeat(np.arange(len(counts)), counts)


def valid(values, limit):
    return (values >= 0).all() and (values < limit).all() and (values == np.floor(values)).all()


def survival(pe, distance_bin, binning, target, generated, length):
    require(0 < target <= generated and length > 0, "Invalid thinning probability")
    count = binning["distance_bins"]
    require(valid(distance_bin, count+2), "Invalid distance bin")
    distance = np.maximum(0, binning["distance_start_mm"] +
                          np.clip(distance_bin - 0.5, 0, count)*binning["distance_bin_width_mm"])
    p = (target/generated) * np.exp(-distance/length)
    return pe*p, pe*p*(1-p)


def expected(raw, name, slots, md, case):
    # Dense columns 0..5119 are the legacy SiPM channels. The final 80 columns
    # are the full PMT vector, including zero placeholders for SiPM towers.
    cols = [raw["DREMT"+name+"."+tag] for tag in
            ("TowerID", "CellID", "DistanceBin", "ProductionTimeBin", "ArrivalTimeBin", "nDetectedPE")]
    rows = event_rows(cols)
    tower, fibre, distance, production, arrival, pe = map(flat, cols)
    bins = md["binning"]
    require(valid(tower, MODULES) and valid(fibre, WIDTH) and (pe > 0).all()
            and valid(production, bins["time_bins"]+2) and valid(arrival, bins["time_bins"]+2),
            "Malformed SD bin")
    slot = slots[tower]
    idx = np.where(slot < 0, CHANNELS+tower, WIDTH*slot+fibre)
    scin = name == "Scin"
    generated = md["readout"]["scin_pe_per_MeV" if scin else "cher_pe_per_photon"]
    require(generated == (20 if scin else 0.5), "Unexpected generation yield")
    mu, var = survival(pe, distance, bins, 9.5 if scin else 0.153, generated, CASES[case][0 if scin else 1])
    return [np.bincount(rows*(CHANNELS+MODULES)+idx, weights=w, minlength=len(cols[0])*(CHANNELS+MODULES))
            .reshape(len(cols[0]), -1) for w in (pe, mu, var)]


def reconstruct(post, name, slots):
    sipm, pmt = name+"SiPM.", name+"PMT."
    cols = [post[sipm+tag] for tag in ("TowerID", "FiberID", "nDetectedPE", "ToA")]
    row = event_rows(cols)
    tower, fibre = map(flat, cols[:2])
    require(valid(tower, MODULES) and valid(fibre, WIDTH) and (slots[tower] >= 0).all(),
            "Invalid processed SiPM identity")
    require(ak.all(ak.num(cols[2], axis=2) == ak.num(cols[3], axis=2)), "Time/PE mismatch")
    values = flat(ak.sum(cols[2], axis=2))
    pe = ak.to_numpy(ak.flatten(cols[2], axis=None))
    require((pe > 0).all() and np.isfinite(pe).all() and (pe == np.floor(pe)).all(), "Invalid PE bin")
    n = len(cols[0])
    idx = WIDTH*slots[tower] + fibre
    require(len(np.unique(row*CHANNELS + idx)) == len(row), "Duplicate SiPM channel")
    result = np.zeros((n, CHANNELS+MODULES))
    result[row, idx] = values
    towers = ak.to_numpy(post[pmt+"TowerID"])
    pmt_pe = ak.to_numpy(post[pmt+"nDetectedPE"])
    require(towers.shape == (n, int((slots < 0).sum()))
            and (np.sort(towers, axis=1) == np.flatnonzero(slots < 0)).all()
            and pmt_pe.shape == towers.shape and (pmt_pe >= 0).all(), "Invalid PMT channels")
    result[np.arange(n)[:, None], CHANNELS+towers] = pmt_pe
    for prefix, total in zip(("SiPM", "PMT", "Total"), totals(result).T):
        require(np.array_equal(total, ak.to_numpy(post[prefix+name])), f"PE conservation failed for {prefix}{name}")
    return result


def totals(values):
    sipm = values[:, :CHANNELS].sum(1)
    pmt = values[:, CHANNELS:].sum(1)
    return np.column_stack((sipm, pmt, sipm+pmt))


def extract(folder, case, beam, run, n, selection):
    md = metadata(folder/"on", run)
    slots = np.full(MODULES, -1, dtype=int)
    slots[md["geometry"]["sipm_modules"]] = np.arange(10)
    path = folder/"post"/str(run)/"processed.root"
    events = {}
    spatial = {}
    tower_stats = {}
    with open_root(folder/"on"/f"DREMTubesout_Run{run}.root") as source, open_root(path) as output:
        t, p = source["DREMTubesout"], output["processed"]
        ids = t["EventID"].array(library="np")
        indices = order(ids, n)
        require(np.array_equal(ids, p["EventID"].array(library="np")), "Processed EventID mismatch")
        for key, wanted in (("SimulationMetadata", md), ("PostProcessConfiguration", config(case, beam, run)["postprocess"])):
            stored = json.loads(output["parameters/"+key].member("fTitle"))
            require(stored == wanted, f"Stored {key} mismatch in {path}")
        for k, (sipm, pmt, name) in SIGNALS.items():
            selected = [f["index"] for f in selection if f["kind"] == k]
            stats = np.zeros((7, CHANNELS+MODULES))
            module_stats = np.zeros((7, MODULES))
            pieces = []
            bins = md["binning"]
            for prefix in ("Time", "Distance"):
                for suffix, key in (("Start", "start"), ("BinWidth", "bin_width"), ("NBins", "bins")):
                    unit = "" if key == "bins" else ("_ns" if prefix == "Time" else "_mm")
                    expected_value = bins[prefix.lower()+"_"+key+unit]
                    require(np.all(t["Calo"+prefix+suffix].array(library="np") == expected_value),
                            "ROOT/metadata binning mismatch")
            for start in range(0, n, 128):
                args = dict(entry_start=start, entry_stop=min(n, start+128), how=dict)
                raw = t.arrays([sipm, pmt]+[x for x in t.keys() if x.startswith("DREMT"+name+".")], **args)
                post = p.arrays([x for x in p.keys() if name in x], **args)
                legacy = np.column_stack((ak.to_numpy(raw[sipm]), ak.to_numpy(raw[pmt])))
                require((legacy[:, CHANNELS+np.flatnonzero(slots >= 0)] == 0).all(), "Double-counted SiPM tower")
                sampled = reconstruct(post, name, slots)
                generated, mu, var = expected(raw, name, slots, md, case)
                require((sampled <= generated).all(), "Postprocessing created PE")
                delta = sampled - legacy
                stats += np.stack([v.sum(axis=0) for v in (legacy, sampled, mu, legacy > 0, sampled > 0, delta, delta**2)])
                # Aggregate within each event so that occupancies and errors refer to whole towers.
                at, bt, mt = [v[:, CHANNELS:].copy() for v in (legacy, sampled, mu)]
                for channels, by_tower in zip((legacy, sampled, mu), (at, bt, mt)):
                    by_tower[:, md["geometry"]["sipm_modules"]] = channels[:, :CHANNELS].reshape(
                        len(channels), -1, WIDTH).sum(axis=2)
                dt = bt-at
                module_stats += np.stack([v.sum(axis=0) for v in (at, bt, mt, at > 0, bt > 0, dt, dt**2)])
                pieces.append(np.column_stack([totals(v) for v in (legacy, sampled, mu, var)]
                                               + [sampled[:, selected], mu[:, selected]]))
            spatial[k] = stats
            tower_stats[k] = module_stats
            data = np.concatenate(pieces)[indices]
            for i, method in enumerate(("legacy", "post", "expected", "variance")):
                events[method+k] = data[:, 3*i:3*i+3]
            events["fibres"+k], events["expected_fibres"+k] = data[:, 12:17], data[:, 17:]
    return events, spatial, tower_stats


def diagnostics(a, b, mu, var):
    sigma = float(np.sqrt(var.sum()))
    require(sigma > 0 or np.array_equal(b, mu), "Nonzero residual with no thinning variance")
    diff = b - mu
    return dict(expected_legacy_shift=float(mu.mean()/a.mean()-1) if a.mean() else None,
                expected_legacy_sem=float((mu-a).std(ddof=1)/np.sqrt(len(a))),
                expected_mean=float(mu.mean()), conditional_variance=float(var.mean()),
                conditional_pull=float(diff.sum()/sigma) if sigma else None,
                residual_variance_ratio=float((diff**2).sum()/var.sum()) if sigma else None,
                legacy_occupancy=float((a > 0).mean()), post_occupancy=float((b > 0).mean()))


def channel_rows(key, stats, n, fibres, towers):
    for k, channels in stats.items():
        for i, (a, b, mu, occ_a, occ_b, diff, square) in enumerate(channels.T):
            if channels.shape[1] == MODULES:
                tower, fibre = i, None
                x, y = towers[tower]["x"], towers[tower]["y"]
            elif i < CHANNELS:
                f = fibres[k][i]
                tower, fibre, x, y = f["tower"], f["fibre"], f["x"], f["y"]
            else:
                tower, fibre = i-CHANNELS, None
                if towers[tower]["readout"] == "SiPM":
                    continue
                x, y = towers[tower]["x"], towers[tower]["y"]
            sem = np.sqrt(max(0, square - diff**2/n)/(n*(n-1)))
            yield dict(**key, kind=k, tower=tower, fibre=fibre, x=x, y=y, legacy=a/n, post=b/n,
                       expected=mu/n, difference=diff/n, sem=sem, legacy_occupancy=occ_a/n, post_occupancy=occ_b/n)


def main(root):
    audit = load(root/"stepping.json")
    require(audit["status"] == "passed" and audit["manifest"] == digest(root/"manifest.json"),
            "Run compare_stepping.py successfully first")
    mapping, fibres, towers = check_inputs(root, post=True)
    records = []
    for case, beam, run, energy, n in samples(root):
        folder = root/case/beam
        key = dict(case=case, beam=beam, energy=energy)
        events, channels, module_stats = extract(folder, case, beam, run, n, mapping["selected"])
        np.savez_compressed(folder/f"signals_{energy}.npz", **events)
        write_csv(folder/f"channels_{energy}.csv", list(channel_rows(key, channels, n, fibres, towers)))
        write_csv(folder/f"towers_{energy}.csv", list(channel_rows(key, module_stats, n, fibres, towers)))
        for k in SIGNALS:
            a, b, mu, var = (events[tag+k] for tag in ("legacy", "post", "expected", "variance"))
            for i, shift in enumerate(shifts(a, b, 20261214+run)):
                checks = diagnostics(a[:, i], b[:, i], mu[:, i], var[:, i])
                records.append(dict(**key, kind=k, readout=("SiPM", "PMT", "Total")[i], **checks, **shift,
                                    bin_rounding_fraction=float(np.expm1(5/CASES[case][int(k=="C")]))))
        print(case, beam, energy, "PE checked", flush=True)
    write_csv(root/"signals.csv", records)
    save(root/"signals.json", records)
    from figures import plot_totals
    plot_totals(root)


if __name__ == "__main__":
    main(arguments(__doc__))
