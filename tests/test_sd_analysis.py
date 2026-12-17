"""Scientific and ROOT I/O checks for charge/PE energy analysis.

Run: python3 -m unittest discover -s tests -p test_sd_analysis.py -v
Requires analysis/requirements-sdana.txt; no ROOT executable or Geant4 needed.
"""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "analysis"))
import HidraSDana as ana
sys.path.pop(0)


def calibration(output):
    return {**ana.DEFAULTS, "output_dir": str(output)}


def fixture(path, counts=None, energy=10.0, pdg=211, ids=None, digi_ids=None,
            leakage=0.2, metadata=True, disabled=False, missing=None, charges=None):
    if counts is None:
        counts = {"sipm_s": [[100, 20], [], [30], [5, 5]],
                  "pmt_s": [[200], [], [10], [30]],
                  "sipm_c": [[10], [], [15], [5]], "pmt_c": [[40], [], [10], [15]]}
    n = len(counts["sipm_s"])
    ids = np.asarray(ids if ids is not None else np.arange(n)[::-1], dtype=np.int32)
    energy = np.broadcast_to(np.asarray(energy, dtype=float), (n,))
    truth = {"EventID": ids, "PrimaryPDGID": np.broadcast_to(np.asarray(pdg, dtype=np.int32), (n,)),
             "PrimaryParticleEnergy": energy * 1000,
             "EscapedEnergyl": energy * 1000 * leakage * 0.75,
             "EscapedEnergyd": energy * 1000 * leakage * 0.25}
    if missing in truth:
        del truth[missing]
    digitized = {branch: ak.Array(counts[key]) for key, branch in
                 ana.signal_branches({"sipm_observable": "nDetectedPE"}).items()}
    for key, kind in (("sipm_s", "ScinSiPM"), ("sipm_c", "CherSiPM")):
        digitized[kind + ".charge"] = ak.Array((charges or counts)[key])
    if missing in digitized:
        del digitized[missing]
    digitized["EventID"] = ids if digi_ids is None else np.asarray(digi_ids, dtype=np.int32)
    with uproot.recreate(path) as root:
        root.mktree("DREMTubesout", {key: value.dtype for key, value in truth.items()}).extend(truth)
        types = {key: ("int32" if key == "EventID" else
                       "var * float64" if key.endswith("charge") else "var * int64")
                 for key in digitized}
        root.mktree("digitized", types).extend(digitized)
        if metadata:
            root["parameters/SimulationMetadata"] = json.dumps({
                "geometry": {"truth_leakage_enabled": not disabled}})
    return path


class ConfigurationTests(unittest.TestCase):
    def test_defaults_and_config_cli_precedence(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            config = base / "settings.json"
            config.write_text(json.dumps({"sipm_s_pe_per_gev": 250, "chi": 0.3,
                                          "output_dir": "results"}))
            args = ana.parser().parse_args(["input.root", "--config", str(config),
                                            "--sipm-s-pe-per-gev", "400"])
            value = ana.settings(args)
            self.assertEqual(value["sipm_s_pe_per_gev"], 400)
            self.assertEqual(value["chi"], 0.3)
            self.assertEqual(value["pmt_c_pe_per_gev"], 29.654)
            self.assertEqual(Path(value["output_dir"]), base / "results")
            args.output_dir = base / "override"
            self.assertEqual(Path(ana.settings(args)["output_dir"]), base / "override")
            defaults = ana.settings(ana.parser().parse_args(["input.root"]))
            self.assertEqual(Path(defaults["output_dir"]), REPO / "analysis/sd-analysis")
            self.assertEqual(defaults["sipm_observable"], "charge")
            config.write_text(json.dumps({"sipm_observable": "nDetectedPE"}))
            self.assertEqual(ana.settings(ana.parser().parse_args(["input.root", "--config", str(config)]))["sipm_observable"], "nDetectedPE")
            self.assertEqual(ana.settings(ana.parser().parse_args(["input.root", "--config", str(config),
                              "--sipm-observable", "charge"]))["sipm_observable"], "charge")

    def test_invalid_settings(self):
        for key, number in (("chi", 1), ("chi", -0.1), ("chi", float("nan")),
                            ("sipm_s_pe_per_gev", 0), ("pmt_s_pe_per_gev", -1),
                            ("pmt_c_pe_per_gev", float("inf"))):
            with self.subTest(key=key, number=number):
                args = ana.parser().parse_args(["input.root"])
                setattr(args, key, number)
                with self.assertRaises(ValueError):
                    ana.settings(args)
        with tempfile.TemporaryDirectory() as temporary:
            config = Path(temporary) / "bad.json"
            for value in ([], {"unknown": 1}, {"chi": True}, {"output_dir": None},
                          {"sipm_observable": "unknown"}, {"sipm_observable": True}):
                config.write_text(json.dumps(value))
                with self.subTest(value=value), self.assertRaises(ValueError):
                    ana.settings(ana.parser().parse_args(["input.root", "--config", str(config)]))

    def test_output_collision_preserves_earlier_results(self):
        with tempfile.TemporaryDirectory() as temporary:
            first = ana.reserve_output(temporary)
            marker = first / "marker.txt"
            marker.write_text("keep")
            second = ana.reserve_output(temporary)
            self.assertNotEqual(first, second)
            self.assertEqual(marker.read_text(), "keep")


class ReconstructionTests(unittest.TestCase):
    def test_charge_default_and_explicit_pe_use_different_signals(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            charges = {"sipm_s": [[60.5, 10.25], [], [-0.25], [2.5]],
                       "sipm_c": [[5.25], [], [7.75], [0.125]]}
            source = fixture(base / "signals.root", charges=charges)
            factors = {**{key: 1.0 for key in ana.DEFAULTS}, "chi": 0.38}
            _, samples = ana.read_input(source, factors)
            sample = samples[0]
            self.assertEqual(sample.mean_signals["sipm_s"], (70.75 - 0.25 + 2.5) / 4)
            self.assertEqual(sample.responses["s"].moments["mean"], (270.75 + 9.75 + 32.5) / 4)
            _, pe = ana.read_input(source, {**factors, "sipm_observable": "nDetectedPE"})
            self.assertEqual(pe[0].mean_signals["sipm_s"], (120 + 30 + 10) / 4)
            self.assertEqual(sample.mean_signals["pmt_s"], pe[0].mean_signals["pmt_s"])
            missing = fixture(base / "missing-charge.root", missing="ScinSiPM.charge")
            with self.assertRaisesRegex(ValueError, "ScinSiPM.charge"):
                ana.read_input(missing, factors)
            ana.read_input(missing, {**factors, "sipm_observable": "nDetectedPE"})
            missing = fixture(base / "missing-pe.root", missing="ScinSiPM.nDetectedPE")
            ana.read_input(missing, factors)
            with self.assertRaisesRegex(ValueError, "ScinSiPM.nDetectedPE"):
                ana.read_input(missing, {**factors, "sipm_observable": "nDetectedPE"})

    def test_continuous_charge_validation(self):
        np.testing.assert_array_equal(ana.sum_charge(ak.Array([[-1.25, 2.0], [], [0.125]]), "charge"), [0.75, 0, 0.125])
        for values in ([[float("nan")]], [[float("inf")]], [[True]], [[[1.0]]], [1.0, 2.0]):
            with self.subTest(values=values), self.assertRaises(ValueError):
                ana.sum_charge(ak.Array(values), "charge")
        with tempfile.TemporaryDirectory() as temporary:
            for index, value in enumerate((float("nan"), float("inf"))):
                charges = {"sipm_s": [[value], [], [1.0], [1.0]],
                           "sipm_c": [[1.0], [], [1.0], [1.0]]}
                source = fixture(Path(temporary) / f"bad-charge-{index}.root", charges=charges)
                with self.assertRaisesRegex(ValueError, "finite real"):
                    ana.read_input(source, ana.DEFAULTS)

    def test_independent_pe_factors_and_empty_events(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            source = fixture(base / "sample.root", ids=[12, 3, 7, 0])
            before = hashlib.sha256(source.read_bytes()).digest()
            factors = dict(sipm_s_pe_per_gev=10.0, pmt_s_pe_per_gev=20.0,
                           sipm_c_pe_per_gev=5.0, pmt_c_pe_per_gev=10.0, chi=0.38)
            record, samples = ana.read_input(source, factors)
            self.assertEqual(record["entries"], 4)
            self.assertEqual(len(samples), 1)
            sample = samples[0]
            s, c = np.array([22, 0, 3.5, 2.5]), np.array([6, 0, 4, 2.5])
            dr = (s - 0.38 * c) / 0.62
            self.assertAlmostEqual(sample.containment["mean"], 0.8)
            self.assertEqual(sample.entries, 4)
            self.assertAlmostEqual(sample.responses["s"].moments["mean"], s.mean())
            self.assertAlmostEqual(sample.responses["c"].moments["mean"], c.mean())
            self.assertAlmostEqual(sample.responses["dr"].moments["mean"], dr.mean())
            self.assertAlmostEqual(sample.responses["dr_corrected"].moments["mean"], dr.mean() / 0.8)
            for response in sample.responses.values():
                self.assertEqual(response.counts.sum(), 4)
            self.assertEqual(before, hashlib.sha256(source.read_bytes()).digest())

    def test_count_validation_and_retention(self):
        np.testing.assert_array_equal(ana.sum_detected_pe(ak.Array([[1, 2], [], [4]]), "test"), [3, 0, 4])
        for values in ([[[-1]]], [[-1]], [[float("nan")]], [[1.5]], [[True]], [1, 2]):
            with self.subTest(values=values), self.assertRaises(ValueError):
                ana.sum_detected_pe(ak.Array(values), "test")
        # Negative DR fluctuations are retained, rather than cut away.
        result = ana.reconstruct({"sipm_s": np.array([0.0, 1.0]), "pmt_s": np.zeros(2),
                                  "sipm_c": np.array([0.0, 10.0]), "pmt_c": np.zeros(2)},
                                 {**{k: 1.0 for k in ana.DEFAULTS}, "chi": 0.38})
        self.assertEqual(result["dr"][0], 0)
        self.assertLess(result["dr"][1], 0)

    def test_multiple_energies_and_particle_species(self):
        with tempfile.TemporaryDirectory() as temporary:
            source = fixture(Path(temporary) / "mixed.root", energy=[5, 10, 5, 10], pdg=[-11, -11, 211, 211])
            _, samples = ana.read_input(source, ana.DEFAULTS)
            self.assertEqual([(s.pdg, s.energy_gev) for s in samples],
                             [(-11, 5.0), (-11, 10.0), (211, 5.0), (211, 10.0)])

    def test_bad_alignment_branches_and_containment(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            cases = [({"digi_ids": [0, 1, 2, 3]}, "EventID alignment"),
                     ({"missing": "CherSiPM.charge"}, "missing branches"),
                     ({"missing": "EscapedEnergyd"}, "missing branches"),
                     ({"disabled": True}, "explicitly disabled"),
                     ({"leakage": 1.1}, "invalid average containment"),
                     ({"leakage": -0.1}, "nonnegative"),
                     ({"energy": 0}, "positive"),
                     ({"energy": float("nan")}, "finite numeric")]
            for index, (kwargs, message) in enumerate(cases):
                with self.subTest(kwargs=kwargs):
                    source = fixture(base / f"bad_{index}.root", **kwargs)
                    with self.assertRaisesRegex(ValueError, message):
                        ana.read_input(source, ana.DEFAULTS)

    def test_entry_count_and_empty_input(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            source = fixture(base / "mismatch.root")
            # Replace only the truth tree with a shorter version.
            with uproot.update(source) as root:
                data = {key: np.zeros(3, dtype=np.int32 if key in ("EventID", "PrimaryPDGID") else float)
                        for key in ana.TRUTH_BRANCHES}
                root.mktree("DREMTubesout", {key: a.dtype for key, a in data.items()}).extend(data)
            with self.assertRaisesRegex(ValueError, "entry counts"):
                ana.read_input(source, ana.DEFAULTS)
            empty = base / "empty.root"
            with uproot.recreate(empty) as root:
                root.mktree("DREMTubesout", {key: "float64" for key in ana.TRUTH_BRANCHES})
                root.mktree("digitized", {"EventID": "int32", **{key: "var * int64" for key in ana.BRANCHES.values()}})
            with self.assertRaisesRegex(ValueError, "empty input"):
                ana.read_input(empty, ana.DEFAULTS)

    def test_missing_metadata_is_disclosed(self):
        with tempfile.TemporaryDirectory() as temporary:
            source = fixture(Path(temporary) / "old.root", metadata=False)
            record, samples = ana.read_input(source, ana.DEFAULTS)
            self.assertIn("could not be verified", record["warnings"][0])
            self.assertFalse(samples[0].containment["truth_recording_verified"])

    def test_duplicates_and_bad_cli_fail_before_creating_outputs(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            first, second = fixture(base / "one.root"), fixture(base / "two.root")
            output = base / "results"
            with self.assertRaisesRegex(ValueError, "duplicate particle/energy point"):
                ana.analyse([first, second], calibration(output))
            with self.assertRaisesRegex(ValueError, "duplicate input file"):
                ana.analyse([first, first], calibration(output))
            self.assertFalse(output.exists())
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr):
                status = ana.main([str(base / "missing.root"), "--output-dir", str(output)])
            self.assertEqual(status, 1)
            self.assertIn("input does not exist", stderr.getvalue())


class ScientificFitTests(unittest.TestCase):
    def test_gaussian_recovery_core_and_exact_containment_scaling(self):
        rng = np.random.default_rng(411)
        core = rng.normal(20, 1.6, 25000)
        values = np.concatenate([core, rng.uniform(3, 9, 1000)])
        raw = ana.fit_response(values)
        fit = raw.fit
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["mean"], 20, delta=0.05)
        self.assertAlmostEqual(fit["sigma"], 1.6, delta=0.07)
        self.assertLess(fit["fit_high"] - fit["fit_low"], values.max() - values.min())
        corrected = ana.scale_response(raw, 1 / 0.8)
        self.assertAlmostEqual(corrected.fit["mean"], fit["mean"] / 0.8)
        self.assertAlmostEqual(corrected.fit["sigma"], fit["sigma"] / 0.8)
        self.assertEqual(corrected.fit["resolution"], fit["resolution"])
        self.assertEqual(corrected.fit["resolution_error"], fit["resolution_error"])
        np.testing.assert_allclose(corrected.edges, raw.edges / 0.8)
        np.testing.assert_array_equal(corrected.counts, raw.counts)
        self.assertAlmostEqual(corrected.fit["covariance"][1][2], fit["covariance"][1][2] / 0.8**2)

    def test_resolution_uncertainty_includes_covariance(self):
        covariance = np.array([[1, 0, 0], [0, 0.04, 0.01], [0, 0.01, 0.09]])
        resolution, error = ana.relative_resolution(10, 2, covariance)
        expected = 0.09 / 100 + 4 * 0.04 / 10000 - 4 * 0.01 / 1000
        self.assertAlmostEqual(resolution, 0.2)
        self.assertAlmostEqual(error**2, expected)

    def test_degenerate_insufficient_and_failed_fits_are_explicit(self):
        self.assertEqual(ana.fit_response(np.arange(10)).fit["status"], "insufficient_entries")
        response = ana.fit_response(np.zeros(50))
        self.assertEqual(response.fit["status"], "degenerate_distribution")
        self.assertIsNone(response.fit["sigma"])
        values = np.random.default_rng(10).normal(10, 1, 1000)
        with patch.object(ana, "curve_fit", side_effect=RuntimeError("optimizer failed")):
            self.assertEqual(ana.fit_response(values).fit["status"], "fit_failed")
        with self.assertRaises(ValueError):
            ana.fit_response([1, np.nan])

    def test_resolution_model_recovery_and_minimum_points(self):
        energy = np.array([5, 10, 20, 40, 80, 120], dtype=float)
        expected = ana.resolution_model(energy, 0.35, 0.025)
        fit = ana.fit_resolution(energy, expected, np.full(len(energy), 0.001))
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["stochastic"], 0.35, places=6)
        self.assertAlmostEqual(fit["constant"], 0.025, places=6)
        self.assertEqual(fit["ndf"], 4)
        self.assertEqual(ana.fit_resolution(energy[:2], expected[:2], [0.01, 0.01])["status"],
                         "insufficient_energy_points")
        self.assertEqual(ana.fit_resolution([5, 5, 5], expected[:3], [0.01] * 3)["status"],
                         "insufficient_energy_points")


class OutputIntegrationTests(unittest.TestCase):
    def test_full_artifacts_and_numerical_roundtrip(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            sources = []
            for energy in (10, 40, 100):
                rng = np.random.default_rng(energy + 130)
                relative_sigma = np.sqrt(0.25**2 / energy + 0.02**2)
                covariance = np.array([[1, 0.7], [0.7, 1]]) * relative_sigma**2
                response = rng.multivariate_normal([1, 1], covariance, 2500)
                s = np.maximum(0, np.rint(response[:, 0] * energy * 0.9 * 100)).astype(np.int64)
                c = np.maximum(0, np.rint(response[:, 1] * energy * 0.6 * 100)).astype(np.int64)
                counts = {"sipm_s": (s // 2).reshape(-1, 1).tolist(), "pmt_s": (s - s // 2).reshape(-1, 1).tolist(),
                          "sipm_c": (c // 2).reshape(-1, 1).tolist(), "pmt_c": (c - c // 2).reshape(-1, 1).tolist()}
                sources.append(fixture(base / f"energy_{energy}.root", counts=counts, energy=energy))
            factors = {**{key: 100.0 for key in ana.DEFAULTS}, "chi": 0.38, "output_dir": str(base / "out")}
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                directory = ana.analyse(sources, factors)
            report = json.loads((directory / "summary.json").read_text())
            self.assertEqual(report["status"], "complete")
            self.assertEqual(report["schema_version"], 2)
            self.assertEqual(report["settings"]["sipm_observable"], "charge")
            self.assertEqual(report["signal_branches"]["sipm_s"], "ScinSiPM.charge")
            self.assertEqual(report["signal_units"]["pmt_s"], "PE")
            self.assertIn("reference-area", report["signal_units"]["sipm_s"])
            self.assertIn("mean_signals", report["samples"][0])
            self.assertNotIn("mean_detected_pe", report["samples"][0])
            self.assertEqual(len(report["samples"]), 3)
            self.assertEqual(report["resolution_fits"]["211"]["s"]["status"], "ok")
            self.assertEqual(report["resolution_fits"]["211"]["dr"],
                             report["resolution_fits"]["211"]["dr_corrected"])
            for filename in report["artifacts"]["plots"]:
                self.assertGreater((directory / filename).stat().st_size, 1000)
            self.assertEqual(len(report["artifacts"]["plots"]), 10)
            self.assertEqual(len((directory / "summary.csv").read_text().splitlines()), 13)
            with uproot.open(directory / "HidraSDana.root", handler=ana.MemmapSource,
                             decompression_executor=ana.TrivialExecutor(),
                             interpretation_executor=ana.TrivialExecutor()) as root:
                self.assertEqual(root["fit_results"].num_entries, 12)
                self.assertEqual(json.loads(str(root["analysis_summary"])), report)
                for sample in report["samples"]:
                    folder = f"pdg_211/energy_{repr(sample['energy_gev'])}_GeV"
                    raw = root[folder + "/dr"]
                    corrected = root[folder + "/dr_corrected"]
                    self.assertEqual(raw.values().sum(), 2500)
                    np.testing.assert_array_equal(raw.values(), corrected.values())
                    np.testing.assert_allclose(corrected.axis().edges(), raw.axis().edges() / 0.8)
                    raw_fit, corrected_fit = (sample["responses"][key]["fit"] for key in ("dr", "dr_corrected"))
                    self.assertEqual(raw_fit["resolution"], corrected_fit["resolution"])


if __name__ == "__main__":
    unittest.main()
