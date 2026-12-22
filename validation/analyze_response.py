#!/usr/bin/env python3
"""Compare calibrated calorimeter response using one shared electron calibration."""
import sys
import numpy as np

from campaign import BEAMS, CASES, REPO, load, require, save
from readout import arguments, samples, write_csv
from statistics_pe import shifts
from figures import export, plt, BLUE, ORANGE, BLACK, title, summary

sys.path.insert(0, str(REPO/"analysis"))
from analyze_electron_scan import fit_gaussian_core, fit_resolution_trend, resolution_model

CHI = .33
METHODS = ("legacy", "post")


def signals(data, method):
    return np.column_stack([data[method+k][:, i] for i in [0, 2] for k in "SC"])


def calibration(data):
    factors = signals(data, "legacy").mean(axis=0)/20
    require(np.isfinite(factors).all() and (factors > 0).all(), "Invalid 20 GeV calibration")
    return factors


def reconstruct(data, method, beam, factors):
    energy = signals(data, method)/factors
    s, c = energy[:, 2], energy[:, 3]
    combined = (s+c)/2 if beam == "electron" else (s-CHI*c)/(1-CHI)
    return np.column_stack((energy, combined))


def observables(beam):
    return ["SiPM S", "SiPM C", "Total S", "Total C", "(S+C)/2" if beam == "electron" else "Dual readout"]


def serial(value):
    if isinstance(value, dict):
        return {key: serial(v) for key, v in value.items()}
    if isinstance(value, list):
        return [serial(v) for v in value]
    if isinstance(value, np.ndarray):
        return value.tolist()
    return value


def trend(group, method, kind):
    samples = []
    for r in group:
        if kind == "moments":
            fit = dict(status="ok", resolution=r[method+"_resolution"], resolution_error=r[method+"_resolution_se"])
            if fit["resolution"] is None or fit["resolution_error"] is None or r["events"] < 30:
                continue
        else:
            fit = r[method+"_fit"]
        samples.append(dict(energy_gev=r["energy"], energy_fits={method: dict(fit=fit)}))
    return fit_resolution_trend(samples, method)


def plot(folder, case, beam, groups, metric, models, kind):
    fig, axes = plt.subplots(2, 5, figsize=(16, 5.8), sharex="col", squeeze=False,
                             gridspec_kw={"height_ratios": [2, 1]})
    response = metric == "mean"
    desc = "Energy response" if response else "Energy resolution"
    fig.suptitle(title(case, beam, desc+"    ·    "+kind), weight="bold", fontsize=14)
    for i, (name, group) in enumerate(groups.items()):
        upper, lower = axes[:, i]
        upper.set_title(name)
        energy = np.array([r["energy"] for r in group])
        ratios = []
        for method, colour, marker, label in zip(METHODS, (BLACK, BLUE), ("o", "s"), ("Legacy", "Postprocessed")):
            if kind == "moments":
                values = np.array([r[method+"_"+metric] for r in group], dtype=float)
                errors = np.array([r[method+"_"+metric+"_se"] for r in group], dtype=float)
            else:
                fits = [r[method+"_fit"] for r in group]
                values = np.array([r["mean_gev" if response else "resolution"] for r in fits], dtype=float)
                errors = np.array([r["mean_error_gev" if response else "resolution_error"] for r in fits], dtype=float)
            if response:
                values /= energy
                errors /= energy
            else:
                model = models[name][kind][method]
                if model["status"] == "ok":
                    grid = np.linspace(energy.min(), energy.max(), 200)
                    upper.plot(grid, resolution_model(grid, model["stochastic_sqrt_gev"], model["constant"]),
                               c=colour, lw=1.1, ls="--" if method == "post" else "-")
            ratios.append(values)
            upper.errorbar(energy, values, yerr=errors, fmt=marker, c=colour,
                           ms=7 if method == "legacy" else 4, mfc="white" if method == "legacy" else colour,
                           ls="-" if response else "none", lw=1, capsize=2, label=label)
        if response:
            upper.axhline(1, color="grey", ls=":", lw=1)
        if i == 0:
            upper.set_ylabel("Mean energy / beam energy" if response else "SD / mean" if kind == "moments" else "σ / mean")
            lower.set_ylabel("Relative shift [%]")
            upper.legend(fontsize=8)
        lower.axhline(0, color="grey", lw=1)
        shift = 100*(ratios[1]/ratios[0]-1)
        if kind == "moments":
            margin = 1 if response else 3
            lower.axhspan(-margin, margin, color="#009E73", alpha=.13)
            for x, r in zip(energy, group):
                if r[metric+"_low"] is not None:
                    lower.vlines(x, 100*r[metric+"_low"], 100*r[metric+"_high"], color=ORANGE)
        lower.plot(energy, shift, "o", ms=4, c=ORANGE)
        lower.set_xlabel("Beam energy [GeV]")
        lower.margins(x=.12)
    export(fig, folder/"figures"/(metric+"_"+kind))


def main(root):
    require(load(root/"stepping.json")["status"] == "passed", "Stepping validation failed")
    results, calibration_table, models, fits = [], {}, {}, []
    for case in CASES:
        with np.load(root/case/"electron/signals_20.npz") as data:
            factors = calibration(data)
        calibration_table[case] = dict(zip(observables("electron")[:4], factors.tolist()))
        for beam in BEAMS:
            folder = root/case/beam
            groups = {name: [] for name in observables(beam)}
            for c, b, run, energy, n in samples(root):
                if (case, beam) != (c, b):
                    continue
                with np.load(folder/f"signals_{energy}.npz") as data:
                    energies = [reconstruct(data, m, beam, factors) for m in METHODS]
                for i, stats in enumerate(shifts(*energies, seed=20261214+run)):
                    key = dict(case=case, beam=beam, energy=energy, observable=observables(beam)[i])
                    row = dict(**key, **stats)
                    for method in METHODS:
                        row[method+"_response"] = row[method+"_mean"]/energy
                    results.append(row.copy())
                    for method, values in zip(METHODS, energies):
                        result = fit_gaussian_core(values[:, i])
                        row[method+"_fit"] = result["fit"]
                        fits.append(dict(**key, method=method, **result))
                    groups[key["observable"]].append(row)
            trends = {name: {kind: {m: trend(group, m, kind) for m in METHODS}
                             for kind in ("moments", "Gaussian")} for name, group in groups.items()}
            models[case+"/"+beam] = trends
            for kind in ("moments", "Gaussian"):
                if kind == "Gaussian" and not any(r["legacy_fit"]["status"] == "ok" for group in groups.values() for r in group):
                    continue
                for metric in ("mean", "resolution"):
                    plot(folder, case, beam, groups, metric, trends, kind)
    save(root/"calibration.json", dict(chi=CHI, pe_per_gev=calibration_table))
    save(root/"gaussian_fits.json", serial(fits))
    save(root/"resolution_models.json", serial(models))
    save(root/"response.json", results)
    write_csv(root/"response.csv", results)
    summary(root, [r for r in results if r["observable"] in ("Dual readout", "(S+C)/2")])
    from report import report
    report(root)


if __name__ == "__main__":
    main(arguments(__doc__))
