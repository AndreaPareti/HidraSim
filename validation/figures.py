"""Plot matched events with common bins and identical scales within each comparison."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

from campaign import BEAMS, CASES, load
from readout import rows

BLUE, ORANGE, BLACK = "#0072B2", "#D55E00", "#202933"
NAMES = {"electron": "Electrons", "pion": "Positive pions"}
plt.rcParams.update({"axes.spines.right": False, "axes.spines.top": False, "font.size": 9,
                     "axes.titleweight": "bold", "axes.labelcolor": BLACK, "text.color": BLACK,
                     "legend.frameon": False, "axes.grid": True, "grid.alpha": .18,
                     "axes.axisbelow": True, "figure.constrained_layout.use": True})


def export(fig, path):
    path.parent.mkdir(exist_ok=True, parents=True)
    for ext in (".pdf", ".png"):
        fig.savefig(path.with_suffix(ext), dpi=150, bbox_inches="tight")
    plt.close(fig)


def title(case, beam, description):
    s, c = CASES[case]
    return f"{NAMES[beam]}   |   {description}   |   S / C attenuation  {s} / {c} mm"


def label(f):
    return f"{f['kind']}   M{f['tower']}   F{f['fibre']}"


def overlay(ax, a, b, before=None):
    if before is None:
        before = a  # Exact equality checked in compare_stepping.
    low, high = min(a.min(), b.min()), max(a.max(), b.max())
    width = max(1, int(np.ceil((high-low+1)/48)))
    edges = np.arange(low-.5, high+width+.5, width)
    ax.hist(before, edges, histtype="step", color=BLACK, lw=1.5, label="Pre-SD")
    ax.hist(b, edges, histtype="step", color=BLUE, lw=1.3, label="Postprocessed SD")
    centres = (edges[:-1]+edges[1:])/2
    ax.plot(centres, np.histogram(a, edges)[0], "x", color=ORANGE, ms=4, label="SteppingAction with SD")
    ax.set_xlabel("Photoelectrons")


def paired(ax, a, b):
    xy, counts = np.unique(np.column_stack((a, b)), axis=0, return_counts=True)
    limit = max(a.max(), b.max(), 1)*1.08
    ax.plot([0, limit], [0, limit], "--", lw=1, color="grey")
    idx = np.argsort(counts)
    dots = ax.scatter(*xy[idx].T, s=12, c=counts[idx], norm=LogNorm(1, len(a)), cmap="viridis")
    ax.set(xlim=(-limit*.04, limit), ylim=(-limit*.04, limit), aspect="equal")
    return dots


def illumination(root, selection):
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 5))
    for k, colour in zip("SC", (BLUE, ORANGE)):
        entries = [f for f in selection["footprint"] if f["kind"] == k]
        left.scatter(*zip(*[(f["dx"], f["dy"]) for f in entries]), s=12, c=colour, label=f"{len(entries)} {k}")
    group = selection["selected"]
    left.scatter(*zip(*[(f["dx"], f["dy"]) for f in group]), s=55, facecolors="none", edgecolors=BLACK)
    left.plot(0, 0, "k+", ms=9)
    left.set(xlim=(-20, 20), ylim=(-20, 20), aspect="equal", xlabel="x from beam axis [mm]",
             ylabel="y from beam axis [mm]", title="Active entrances in the beam footprint")
    left.legend(ncol=2, loc="upper center", bbox_to_anchor=(.5, -.11))
    y = np.arange(10)
    for i, beam in enumerate(BEAMS):
        data = [r for r in rows(root/"illumination.csv") if r["beam"] == beam and
                r["case"] == "nominal" and r["energy"] == "40"]
        right.barh(y+(i-.5)*.37, [float(r["occupancy"])*100 for r in data], height=.36,
                   color=(BLUE, ORANGE)[i], label=NAMES[beam])
    right.set_yticks(y, [label(f) for f in group])
    right.invert_yaxis()
    right.set(xlim=(0, 100), xlabel="Events with at least one PE [%]", title="40 GeV pre-SD occupancy at nominal lengths")
    right.legend(ncol=2, loc="upper center", bbox_to_anchor=(.5, -.11))
    export(fig, root/"figures/illumination")


def plot_totals(root):
    for case in CASES:
        for beam in BEAMS:
            folder = root/case/beam
            with np.load(folder/"signals_40.npz") as data:
                fig, axes = plt.subplots(2, 3, figsize=(12, 6))
                for i, k in enumerate("SC"):
                    for j, scope in enumerate(("SiPM", "PMT", "Total")):
                        ax = axes[i, j]
                        overlay(ax, data["legacy"+k][:, j], data["post"+k][:, j])
                        ax.set(title=f"{k}   {scope}", ylabel="Events")
                axes[0, 2].legend(fontsize=8)
                fig.suptitle(title(case, beam, "40 GeV response"), weight="bold")
                export(fig, folder/"figures/totals")
            channels = rows(folder/"channels_40.csv")
            fig, axes = plt.subplots(2, 2, figsize=(12, 6.6))
            for i, k in enumerate("SC"):
                for j, readout in enumerate(("SiPM", "PMT")):
                    ax = axes[i, j]
                    group = [r for r in channels if r["kind"] == k and bool(r["fibre"]) == (j == 0)]
                    x, y, d = [np.array([float(r[key]) for r in group]) for key in ("x", "y", "difference")]
                    limit = max(np.abs(d).max(), .001)
                    colours = ax.scatter(x, y, c=d, s=5 if not j else 52, marker="s",
                                         cmap="RdBu_r", vmin=-limit, vmax=limit, rasterized=True)
                    ax.set(title=k+"   "+readout, xlabel="Local x [mm]", ylabel="Local y [mm]")
                    fig.colorbar(colours, ax=ax, label="Mean difference [PE]")
            fig.suptitle(title(case, beam, "40 GeV postprocessed minus legacy"), weight="bold")
            export(fig, folder/"figures/spatial")

def summary(root, combined):
    """Compare the two combined-energy estimators with shared axes per particle."""
    fig, grid = plt.subplots(4, 3, figsize=(13, 10.5), sharex=True, sharey="row",
                             gridspec_kw={"height_ratios": [2, 1, 2, 1]})
    for j, (case, lengths) in enumerate(CASES.items()):
        grid[0, j].set_title(f"{case.upper()}     {lengths[0]} / {lengths[1]} mm", pad=10)
        for i, metric in enumerate(("mean", "resolution")):
            ax, diff = grid[2*i:2*i+2, j]
            band = 1 if metric == "mean" else 3
            diff.axhspan(-band, band, color="#009E73", alpha=.13)
            diff.axhline(0, color="grey", lw=.9)
            if i == 0:
                ax.axhline(100, color="grey", ls=":", lw=.9)
            for beam, colour, marker in zip(BEAMS, (BLUE, ORANGE), ("o", "s")):
                group = [r for r in combined if r["beam"] == beam and r["case"] == case]
                energies = np.array([r["energy"] for r in group])
                for method, style, size in (("legacy", "-", 7), ("post", "--", 3.5)):
                    values = np.array([r[method+"_"+metric] for r in group])
                    if metric == "mean":
                        values /= energies
                    ax.plot(energies, values*100, style, marker=marker, markersize=size,
                            color=colour, mfc="white" if method == "legacy" else colour,
                            lw=1.2, label=f"{NAMES[beam]} · {method}")
                xs = energies + (1 if beam == "pion" else -1)*np.ptp(energies)*.005
                for x, r in zip(xs, group):
                    if r[metric+"_low"] is not None:
                        diff.vlines(x, 100*r[metric+"_low"], 100*r[metric+"_high"], color=colour, lw=1.4)
                diff.scatter(xs, [100*r[metric+"_shift"] for r in group],
                             color=colour, marker=marker, s=22, zorder=5)
            if j == 0:
                ax.set_ylabel("Mean / beam energy [%]" if metric == "mean" else "SD / mean [%]")
                diff.set_ylabel("Shift [%]")
            if i == 1:
                diff.set_xlabel("Beam energy [GeV]")
                diff.set_xticks(energies)
    fig.suptitle("TB2026     |     Electron average and pion dual readout     |     Paired 95% intervals",
                 fontsize=15, weight="bold")
    grid[0, 1].legend(ncol=2, loc="lower center", bbox_to_anchor=(.5, 1.16))
    export(fig, root/"figures/energy_summary")
