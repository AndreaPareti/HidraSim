"""Generate the campaign report directly from measurements."""
from collections import Counter

from campaign import BEAMS, CASES, load
from readout import rows


def percent(value):
    return "—" if value is None else f"{100*value:+.3f}%"


def interval(r, key):
    return (f"{percent(r[key+'_shift'])} [{percent(r[key+'_low'])}, {percent(r[key+'_high'])}] "
            + r[key+"_verdict"])


def report(root):
    m = load(root/"manifest.json")
    step = load(root/"stepping.json")
    signals = load(root/"signals.json")
    response = load(root/"response.json")
    fibres = load(root/"fibres.json")
    selection = load(root/"selection.json")
    totals = [r for r in signals if r["readout"] == "Total"]
    combined = [r for r in response if r["observable"] in ("Dual readout", "(S+C)/2")]
    light = [r for r in rows(root/"illumination.csv") if r["energy"] == "40" and r["case"] == "nominal"]
    lines = ["# TB2026 sensitive detector validation", "",
             f"Campaign **{m['profile']}** with {m['threads']} Geant4 workers, FTFP_BERT and ROOT {m['root_version']}.",
             f"Candidate `{m['commit'][:10]}` with [working changes](working.diff). "
             f"Pre-SD reference `{m['baseline'][:10]}` with TB2026, EventID and backscatter from `{m['counter'][:10]}`.",
             "The same transport seeds are reused across readout modes and attenuation lengths. "
             "Repeated measurements of the same showers are correlated.", ""]
    if m["profile"] == "smoke":
        lines += ["**Technical smoke test only.** Eight events per point cannot establish physics agreement.", ""]
    lines += ["## Preservation and illumination", "",
              f"All {len(step['results'])} run comparisons passed. "
              f"Every one of the {sum(r['sipm_entries'] for r in step['results']):,} SiPM and "
              f"{sum(r['pmt_entries'] for r in step['results']):,} PMT values matched across the three modes. "
              f"Compared {len(step['before'])} shared branches against pre-SD and {len(step['off'])} against SD disabled. "
              "Counts include zero signals and repeated attenuation cases. [Exact checks](stepping.csv).", "",
              f"The beam axis is within {selection['offset_mm']:.5f} mm of the front centre using the rounded metadata. "
              f"The 40 × 40 mm² footprint contains {len(selection['footprint'])} SiPM entrances. "
              "The ten nearest entrances, five of each type, were fixed from geometry.", "",
              "| Beam | 40 GeV events | Nonzero events per selected fibre | Exact pairs |",
              "|---|---:|---:|---:|"]
    for b in BEAMS:
        selected = [r for r in light if r["beam"] == b]
        counts = [int(r["nonzero"]) for r in selected]
        lines.append(f"| {b} | {selected[0]['events']} | {min(counts)}–{max(counts)} | {sum(int(r['matches']) for r in selected):,} |")
    lines += ["", "![Footprint and occupancy](figures/illumination.png)", "",
              "## Statistical agreement", "",
              "Shifts are postprocessed / legacy − 1. Intervals are pointwise 95% percentiles of 3,000 paired event "
              "bootstrap replicas. Compatibility means zero lies in the interval. Equivalence requires the entire "
              "interval to lie inside ±1% for the mean or ±3% for relative resolution. An inconclusive interval "
              "overlaps a margin. No multiple-testing correction is applied. Relative shifts with unstable denominators "
              "are left unassessed.", "",
              "| Sample | Metric | Intervals containing zero | Within | Inconclusive | Outside | Unassessed |",
              "|---|---|---:|---:|---:|---:|---:|"]
    for scope, data in [("SiPM S and C", [r for r in signals if r["readout"] == "SiPM"]),
                        ("Total S and C", totals), ("Combined energy", combined), ("Individual fibres", fibres)]:
        for metric in ("mean", "resolution"):
            counts = Counter(r[metric+"_verdict"] for r in data)
            ok = sum(r[metric+"_compatible"] is True for r in data)
            lines.append(f"| {scope} | {metric} | {ok}/{len(data)-counts['unassessed']} | {counts['within']} | "
                         f"{counts['inconclusive']} | {counts['outside']} | {counts['unassessed']} |")
    lines += ["", "## Total signals at 40 GeV", "",
              "| Setting | Beam | Light | Legacy PE | Thinned PE | Expected PE | Mean shift [95%] | Resolution shift [95%] |",
              "|---|---|---|---:|---:|---:|---|---|"]
    for r in totals:
        if r["energy"] == 40:
            lines.append(f"| {r['case']} | {r['beam']} | {r['kind']} | {r['legacy_mean']:.2f} | {r['post_mean']:.2f} | "
                         f"{r['expected_mean']:.2f} | {interval(r, 'mean')} | {interval(r, 'resolution')} |")
    lines += ["", "The expectation uses the stored high-yield PE and the binomial survival probability. "
              "Its width is excluded from the resolution comparison. The largest absolute total residual divided by "
              f"the conditional error is {max(abs(r['conditional_pull']) for r in totals):.2f}. "
              "The 10 mm distance-bin midpoint alone changes expected survival by at most "
              f"{max(r['bin_rounding_fraction'] for r in totals):.3%} inside the nominal bins. "
              "Step midpoint or photon vertex versus pre-step distances are an additional modelling difference.", "",
              "## Energy response", "",
              "![Combined response and resolution](figures/energy_summary.png)", "",
              "Held the [20 GeV legacy electron factors](calibration.json) fixed for both methods. "
              "Response uses mean reconstructed energy / beam energy. Resolution uses sample SD / mean. "
              "Electron energies use (S+C)/2 and pion energies use (S−0.33C)/0.67, calculated per event. "
              "The separate Gaussian-core fits are descriptive and retain fit status and covariance.", "",
              "| Setting | Beam | GeV | Legacy response | Post response | Response shift [95%] | Legacy resolution | Post resolution | Resolution shift [95%] |",
              "|---|---|---:|---:|---:|---|---:|---:|---|"]
    for r in combined:
        lines.append(f"| {r['case']} | {r['beam']} | {r['energy']} | {r['legacy_response']:.4f} | {r['post_response']:.4f} | "
                     f"{interval(r,'mean')} | {r['legacy_resolution']:.3%} | {r['post_resolution']:.3%} | {interval(r,'resolution')} |")
    lines += ["", "## Figures and data", "",
              "Each figure is also available as a PDF. The lower panels on the moment plots show paired intervals "
              "and green equivalence bands. Gaussian panels show fitted values with individual fit uncertainties.", ""]
    for case, (s, c) in CASES.items():
        lines.append(f"### {case} · S {s} mm and C {c} mm")
        lines.append("")
        for b in BEAMS:
            path = f"{case}/{b}/figures"
            names = ["stepping", "thinning", "distributions", "correlations", "totals", "spatial",
                     "mean_moments", "resolution_moments", "mean_Gaussian", "resolution_Gaussian"]
            links = [f"[{name.replace('_',' ')}]({path}/{name}.png)" for name in names if (root/path/(name+'.png')).exists()]
            lines.append(f"- **{b.title()}** · " + " · ".join(links))
        lines.append("")
    lines += ["[Per-fibre statistics](fibres.csv) · [Readout statistics](signals.csv) · [Energy results](response.csv) · "
              "[Gaussian fits](gaussian_fits.json) · [Resolution models](resolution_models.json) · [Manifest](manifest.json)", "",
              "## Geant4 warnings", "",
              "Counts are from each full simulation log. Agreement across builds cannot validate the underlying optical model.", "",
              "| Sample | Pre-SD | SD disabled | SD enabled |", "|---|---|---|---|"]
    for name, warnings in step["warnings"].items():
        lines.append("| "+name+" | "+" | ".join(", ".join(f"{k} × {v}" for k,v in sorted(warnings[key].items())) or "None"
                                               for key in ("before","off","on"))+" |")
    (root/"RESULTS.md").write_text("\n".join(lines)+"\n")
