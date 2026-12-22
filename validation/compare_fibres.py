#!/usr/bin/env python3
"""Ten entrance fibres, including empty events and all three SteppingAction controls."""
import numpy as np
from campaign import load, require, save
from readout import arguments, samples, write_csv
from statistics_pe import shifts
from figures import export, illumination, label, overlay, paired, plt, title


def correlation(x, y):
    if np.ptp(x) and np.ptp(y):
        return float(np.corrcoef(x, y)[0, 1])
    return None


def matrix(values):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.corrcoef(values.T)


def panels(folder, case, beam, selected, before, legacy, post):
    for name, a, b in (("stepping", before, legacy), ("thinning", legacy, post)):
        fig, axes = plt.subplots(2, 5, figsize=(15, 6.7))
        for i, ax in enumerate(axes.flat):
            x, y = a[:, i], b[:, i]
            dots = paired(ax, x, y)
            r = correlation(x, y)
            stat = "undefined" if r is None else f"{r:.3f}"
            text = f"r = {stat}    ·    {np.count_nonzero((x>0)|(y>0))} active"
            if name == "stepping":
                text += f"\n{(x == y).sum()}/{len(x)} exact"
            ax.set_title(label(selected[i]) + "\n" + text, fontsize=9)
        fig.colorbar(dots, ax=axes, shrink=.72, label="Events at each PE pair")
        fig.supxlabel("Pre-SD SteppingAction [PE]" if name == "stepping" else "SteppingAction with SD [PE]")
        fig.supylabel("SteppingAction with SD [PE]" if name == "stepping" else "Postprocessed SD [PE]")
        fig.suptitle(title(case, beam, "40 GeV fibre pairs"), weight="bold")
        export(fig, folder/"figures"/name)

    fig, axes = plt.subplots(2, 5, figsize=(16, 6.3))
    for i, ax in enumerate(axes.flat):
        x, y = legacy[:, i], post[:, i]
        overlay(ax, x, y, before[:, i])
        delta = y-x
        ax.set_yscale("log")
        ax.set_ylim(bottom=.6)
        ax.set_title(label(selected[i]) + f"\nMean {x.mean():.2f} / {y.mean():.2f}    SD {x.std(ddof=1):.2f} / {y.std(ddof=1):.2f}"
                     + f"\nActive {(x>0).mean():.0%} / {(y>0).mean():.0%}    Δ {delta.mean():+.2f} ± {delta.std(ddof=1)/np.sqrt(len(x)):.2f}", fontsize=8)
    fig.suptitle(title(case, beam, "40 GeV    ·    legacy / postprocessed"), weight="bold")
    fig.supylabel("Events")
    axes[0, -1].legend(loc="upper right", fontsize=7)
    export(fig, folder/"figures/distributions")

    fig, axes = plt.subplots(1, 2, figsize=(12, 6))
    for ax, values, desc in zip(axes, (legacy, post), ("SteppingAction", "Postprocessed SD")):
        data = matrix(values)
        ax.grid(False)
        col = ax.imshow(data, vmin=-1, vmax=1, cmap="RdBu_r")
        for i, j in np.ndindex(data.shape):
            if np.isfinite(data[i, j]):
                ax.text(j, i, f"{data[i,j]:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if abs(data[i,j]) > .65 else "black")
        labels = [label(f) for f in selected]
        ax.set_xticks(range(10), labels, rotation=90, fontsize=7)
        ax.set_yticks(range(10), labels, fontsize=7)
        ax.set_title(desc)
    fig.colorbar(col, ax=axes, shrink=.7, label="Pearson r")
    fig.suptitle(title(case, beam, "40 GeV correlations"), weight="bold")
    export(fig, folder/"figures/correlations")


def main(root):
    require(load(root/"stepping.json")["status"] == "passed", "Stepping validation failed")
    mapping = load(root/"selection.json")
    illumination(root, mapping)
    records = []
    for case, beam, run, energy, n in samples(root):
        folder = root/case/beam
        with np.load(folder/f"stepping_{energy}.npz") as step, np.load(folder/f"signals_{energy}.npz") as data:
            before, off, legacy = [np.column_stack([step[m+k] for k in "SC"]) for m in ("before", "off", "on")]
            post = np.column_stack([data["fibres"+k] for k in "SC"])
            expected = np.column_stack([data["expected_fibres"+k] for k in "SC"])
        require(np.array_equal(before, legacy) and np.array_equal(off, legacy), "Selected fibres changed")
        for i, stats in enumerate(shifts(legacy, post, 20261214+run)):
            x, y = legacy[:, i], post[:, i]
            records.append(dict(case=case, beam=beam, energy=energy, **mapping["selected"][i],
                                before_on_matches=int((before[:, i] == x).sum()), off_on_matches=int((off[:, i] == x).sum()),
                                before_r=correlation(before[:, i], x), post_r=correlation(x, y),
                                legacy_sd=float(x.std(ddof=1)), post_sd=float(y.std(ddof=1)),
                                legacy_occupancy=float((x>0).mean()), post_occupancy=float((y>0).mean()),
                                expected_mean=float(expected[:, i].mean()), **stats))
        if energy == 40:
            panels(folder, case, beam, mapping["selected"], before, legacy, post)
            np.savez_compressed(folder/"correlations.npz", before=matrix(before), off=matrix(off),
                                legacy=matrix(legacy), post=matrix(post))
    write_csv(root/"fibres.csv", records)
    save(root/"fibres.json", records)


if __name__ == "__main__":
    main(arguments(__doc__))
