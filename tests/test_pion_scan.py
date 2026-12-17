"""Scientific and read-only ROOT I/O checks for electron-calibrated pions."""
import contextlib
import csv
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("pion_scan", REPO / "analysis/analyze_pion_scan.py")
analysis = importlib.util.module_from_spec(SPEC)
sys.path.insert(0, str(REPO / "analysis"))
SPEC.loader.exec_module(analysis)
sys.path.pop(0)
root_output = sys.modules["pion_root_output"]


def open_root(path):
    return uproot.open(path, handler=analysis.MemmapSource,
                       decompression_executor=analysis.TrivialExecutor(),
                       interpretation_executor=analysis.TrivialExecutor())


def calibration_values():
    return {
        "energy_gev": 20.,
        "scintillation_charge_pe_per_gev": 2.,
        "cherenkov_charge_pe_per_gev": 5.,
        "scintillation_detected_pe_per_gev": 4.,
        "cherenkov_detected_pe_per_gev": 10.,
    }


def write_fixture(path, energy=20., signals=None, digitized_ids=None,
                  missing=None, leakage_enabled=True, pdg=211):
    if signals is None:
        signals = {
            "ScinSiPM.charge": [[8.], [], [-0.25], [0.]],
            "CherSiPM.charge": [[15.], [], [7.5], [0.5]],
            "ScinSiPM.nDetectedPE": [[20], [], [8], [0]],
            "CherSiPM.nDetectedPE": [[40], [], [15], [1]],
            "ScinPMT.nDetectedPE": [[12], [], [4], [0]],
            "CherPMT.nDetectedPE": [[20], [], [5], [0]],
        }
    events = len(signals["ScinSiPM.charge"])
    ids = np.arange(events, dtype=np.int32)[::-1]
    truth = {
        "EventID": ids, "PrimaryPDGID": np.full(events, pdg, dtype=np.int32),
        "PrimaryParticleEnergy": np.full(events, energy * 1000.),
        "EscapedEnergyl": np.full(events, energy * 1000. * 0.06),
        "EscapedEnergyd": np.full(events, energy * 1000. * 0.04),
    }
    digitized = {"EventID": ids if digitized_ids is None else np.asarray(digitized_ids, dtype=np.int32)}
    for name, values in signals.items():
        digitized[name] = ak.Array(values)
    for prefix in ["ScinSiPM", "CherSiPM", "ScinPMT", "CherPMT"]:
        lengths = [len(row) for row in signals[prefix + ".nDetectedPE"]]
        is_sipm = prefix.endswith("SiPM")
        digitized[prefix + ".TowerID"] = ak.Array([[0 if is_sipm else 1] * n for n in lengths])
        digitized[prefix + ".ToA"] = ak.Array([[18. if is_sipm else 20.] * n for n in lengths])
        if is_sipm:
            digitized[prefix + ".FiberID"] = ak.Array([list(range(n)) for n in lengths])
            digitized[prefix + ".x"] = ak.Array([[-1. + i for i in range(n)] for n in lengths])
            digitized[prefix + ".y"] = ak.Array([[2. + i for i in range(n)] for n in lengths])
    if missing in truth:
        del truth[missing]
    if missing in digitized:
        del digitized[missing]
    with uproot.recreate(path) as root:
        root.mktree("DREMTubesout", {key: values.dtype for key, values in truth.items()}).extend(truth)
        types = {}
        for key in digitized:
            if key == "EventID":
                types[key] = "int32"
            elif key.endswith(("charge", ".x", ".y", ".ToA")):
                types[key] = "var * float64"
            else:
                types[key] = "var * int64"
        root.mktree("digitized", types).extend(digitized)
        root["parameters/SimulationMetadata"] = json.dumps({
            "geometry": {
                "truth_leakage_enabled": leakage_enabled,
                "n_modules_x": 2, "n_modules_y": 1, "active_modules": 2,
                "module_map": [0, 1], "sipm_modules": [0],
                "tube_radius_mm": 1., "packing_factor": 1.733,
                "fibers_columns": 4, "fibers_rows": 4, "rotated_modules": False,
            }
        })
    return path


class ReconstructionTests(unittest.TestCase):
    def test_pmts_always_use_pe_factors_in_both_versions(self):
        sample = {
            "scintillation_sipm_charge": np.array([8.]),
            "cherenkov_sipm_charge": np.array([15.]),
            "scintillation_sipm_pe": np.array([20.]),
            "cherenkov_sipm_pe": np.array([40.]),
            "scintillation_pmt_pe": np.array([12.]),
            "cherenkov_pmt_pe": np.array([20.]),
        }
        energies = analysis.reconstruct_event_energies(sample, calibration_values(), 0.33)
        self.assertEqual(energies["scintillation_charge"][0], 7.)
        self.assertEqual(energies["cherenkov_charge"][0], 5.)
        self.assertEqual(energies["scintillation_pe"][0], 8.)
        self.assertEqual(energies["cherenkov_pe"][0], 6.)
        self.assertAlmostEqual(energies["dual_readout_charge"][0], (7.-0.33*5.)/0.67)
        self.assertAlmostEqual(energies["dual_readout_pe"][0], (8.-0.33*6.)/0.67)
        zero_chi = analysis.reconstruct_event_energies(sample, calibration_values(), 0.)
        np.testing.assert_array_equal(zero_chi["dual_readout_charge"], zero_chi["scintillation_charge"])

    def test_event_pairing_preserves_scintillation_cherenkov_correlations(self):
        sample = {
            "scintillation_sipm_charge": np.array([-1., 10., 20.]),
            "cherenkov_sipm_charge": np.array([-1., 10., 20.]),
            "scintillation_sipm_pe": np.array([1., 10., 20.]),
            "cherenkov_sipm_pe": np.array([1., 10., 20.]),
            "scintillation_pmt_pe": np.zeros(3), "cherenkov_pmt_pe": np.zeros(3),
        }
        factors = {name: 1. for name in calibration_values()}
        result = analysis.reconstruct_event_energies(sample, factors, 0.33)
        np.testing.assert_allclose(result["dual_readout_charge"], [-1., 10., 20.])
        np.testing.assert_allclose(result["dual_readout_pe"], [1., 10., 20.])

    def test_options_and_invalid_calibration(self):
        for chi in [-0.1, 1., float("nan"), float("inf")]:
            with self.subTest(chi=chi), self.assertRaises(ValueError):
                analysis.validate_options(chi, 0.5, 1.1)
        with self.assertRaises(ValueError):
            analysis.validate_options(0.33, 1.1, 0.5)
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "calibration.json"
            for value in [0., -1., float("nan"), True]:
                factors = calibration_values()
                factors["scintillation_charge_pe_per_gev"] = value
                path.write_text(json.dumps(factors))
                with self.subTest(value=value), self.assertRaises(ValueError):
                    analysis.load_electron_calibration(path)
            factors = calibration_values()
            del factors["cherenkov_detected_pe_per_gev"]
            path.write_text(json.dumps(factors))
            with self.assertRaisesRegex(ValueError, "Missing"):
                analysis.load_electron_calibration(path)

    def test_linearity_uses_fitted_mean_but_truth_uses_every_event(self):
        sample = {
            "energy_gev": 20., "events": 4,
            "absorbed_energy_gev": np.array([18., 16., 14., 20.]),
            "absorbed_fraction": np.array([0.9, 0.8, 0.7, 1.]),
            "energy_fits": {}, "reconstructed_energies": {},
        }
        for observable in ["charge", "pe"]:
            for signal in ["scintillation", "cherenkov", "dual_readout"]:
                key = signal + "_" + observable
                sample["energy_fits"][key] = {"fit": {"status": "ok", "mean_gev": 16., "mean_error_gev": 0.2}}
                sample["reconstructed_energies"][key] = np.array([10., 12., 16., 18.])
        sample["energy_fits"]["cherenkov_charge"]["fit"]["status"] = "fit_failed"
        charge = analysis.summarize_linearity(sample, "charge")
        pe = analysis.summarize_linearity(sample, "pe")
        self.assertEqual(charge["scintillation_response"], 0.8)
        self.assertEqual(charge["sample_mean_scintillation_response"], 0.7)
        self.assertEqual(charge["scintillation_response_error"], 0.01)
        self.assertIsNone(charge["cherenkov_response"])
        self.assertAlmostEqual(charge["truth_absorbed_fraction"], 0.85)
        self.assertEqual(charge["truth_absorbed_fraction"], pe["truth_absorbed_fraction"])
        self.assertEqual(charge["mean_absorbed_energy_gev"], 17.)


class FitTests(unittest.TestCase):
    def test_gaussian_core_recovery_tail_and_covariance(self):
        rng = np.random.default_rng(42)
        values = np.concatenate([rng.normal(20., 0.8, 20000), np.full(1000, 10.)])
        result = analysis.fit_gaussian_core(values)
        fit = result["fit"]
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["mean_gev"], 20., delta=0.03)
        self.assertAlmostEqual(fit["sigma_gev"], 0.8, delta=0.04)
        self.assertGreater(fit["mean_gev"] - result["sample_mean_gev"], 0.3)
        self.assertEqual(result["histogram_counts"].sum(), len(values))
        covariance = np.array([[1., 0., 0.], [0., .04, .006], [0., .006, .01]])
        resolution, uncertainty = analysis.relative_resolution(20., 2., covariance)
        gradient = np.array([-2./20.**2, 1./20.])
        self.assertAlmostEqual(resolution, 0.1)
        self.assertAlmostEqual(uncertainty**2, gradient @ covariance[1:, 1:] @ gradient)

    def test_failed_fits_have_no_fallback(self):
        result = analysis.fit_gaussian_core(np.ones(100))
        self.assertEqual(result["fit"]["status"], "degenerate_distribution")
        self.assertIsNone(result["fit"]["resolution"])
        self.assertEqual(analysis.response_from_fit(result["fit"], 20.), (None, None))

    def test_resolution_model_recovery(self):
        samples = []
        for energy in [5., 10., 20., 40., 80., 120.]:
            fit = {"status": "ok", "resolution": float(analysis.resolution_model(energy, .38, .03)),
                   "resolution_error": 0.001}
            samples.append({"energy_gev": energy, "energy_fits": {"signal": {"fit": fit}}})
        model = analysis.fit_resolution_trend(samples, "signal")
        self.assertEqual(model["status"], "ok")
        self.assertAlmostEqual(model["stochastic_sqrt_gev"], .38, delta=1e-6)
        self.assertAlmostEqual(model["constant"], .03, delta=1e-6)
        self.assertEqual(analysis.fit_resolution_trend(samples[:2], "signal")["status"], "insufficient_energy_points")


class RootFeatureTests(unittest.TestCase):
    def test_time_window_is_inclusive_and_empty_barycentres_are_nan(self):
        energy = ak.Array([[1., 1., 1., 1., 1.], [0., -1.]])
        time = ak.Array([[16., 24., 15.99, 24.01, float("nan")], [18., 20.]])
        barycentre, weight = root_output.weighted_barycentre(energy, time, time_window=True)
        self.assertEqual(barycentre[0], 20.)
        self.assertEqual(weight[0], 2.)
        self.assertTrue(np.isnan(barycentre[1]))
        self.assertEqual(weight[1], 0.)
        x = ak.Array([[0., 1., 2., 3., 4.], [0., 1.]])
        spatial, spatial_weight = root_output.weighted_barycentre(energy, x)
        self.assertEqual(spatial[0], 2.)
        self.assertEqual(spatial_weight[0], 5.)

    def test_calibrated_root_preserves_original_information_and_event_features(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            path = write_fixture(base / "digi_sample.root")
            with uproot.update(path) as root:
                root["custom_metadata"] = "preserve this object"
                tree = root.mktree("legacy_extra", {
                    "fixed": np.dtype((np.uint16, (3,))), "vector": "var * float64"
                })
                tree.extend({"fixed": np.arange(12, dtype=np.uint16).reshape(4, 3),
                             "vector": ak.Array([[1., 2.], [], [3.], [4., 5.]])})
            digest = hashlib.sha256(path.read_bytes()).digest()
            sample = analysis.read_pion_file(path)
            factors = calibration_values()
            sample["reconstructed_energies"] = analysis.reconstruct_event_energies(sample, factors, .33)
            info, features = root_output.write_calibrated_root_file(
                sample, factors, {"path": "test", "sha256": "test"}, .33, base / "root"
            )
            self.assertAlmostEqual(features["scintillation_barycentre_x_charge_mm"][0], -16./7.)
            self.assertAlmostEqual(features["scintillation_barycentre_y_charge_mm"][0], 8./7.)
            self.assertAlmostEqual(features["scintillation_barycentre_time_charge_ns"][0], 132./7.)
            self.assertAlmostEqual(features["combined_barycentre_x_charge_mm"][0], -27./12.)
            self.assertTrue(np.isnan(features["scintillation_barycentre_x_charge_mm"][1]))
            self.assertFalse(features["scintillation_barycentre_xy_valid_charge"][1])
            self.assertEqual(features["n_scintillation_sipm_above_10mev_charge"][0], 1)
            with open_root(path) as original, open_root(base / info["path"]) as exported:
                original_classes = original.classnames(recursive=True, cycle=False)
                exported_classes = exported.classnames(recursive=True, cycle=False)
                for key, classname in original_classes.items():
                    self.assertEqual(classname, exported_classes[key])
                    if classname == "TTree":
                        self.assertEqual(original[key].typenames(), exported[key].typenames())
                        self.assertTrue(ak.almost_equal(original[key].arrays(library="ak"), exported[key].arrays(library="ak")))
                self.assertEqual(str(exported["custom_metadata"]), "preserve this object")
                tree = exported["calibrated"]
                self.assertEqual(tree.classname, "TTree")
                self.assertEqual(tree.num_entries, 4)
                np.testing.assert_array_equal(tree["EventID"].array(library="np"), sample["event_ids"])
                for observable in ["charge", "pe"]:
                    for signal in ["scintillation", "cherenkov", "dual_readout"]:
                        np.testing.assert_allclose(tree[f"{signal}_energy_{observable}_gev"].array(library="np"),
                                                   sample["reconstructed_energies"][signal + "_" + observable])
                self.assertEqual(tree["ScinPMT.energy_pe_gev"].array().to_list()[0], [3.])
                self.assertEqual(tree["ScinSiPM.energy_charge_gev"].array().to_list()[0], [4.])
                np.testing.assert_array_equal(tree["chi"].array(library="np"), [.33] * 4)
                metadata = json.loads(str(exported["parameters/PionAnalysisMetadata"]))
                self.assertEqual(metadata["time_min_ns"], 16.)
                self.assertEqual(metadata["time_max_ns"], 24.)
            self.assertEqual(hashlib.sha256(path.read_bytes()).digest(), digest)

    def test_strict_ten_mev_counts_have_no_time_selection(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = write_fixture(Path(temporary) / "digi_sample.root", signals={
                "ScinSiPM.charge": [[.009, .010, .011]],
                "CherSiPM.charge": [[.009, .010, .011]],
                "ScinSiPM.nDetectedPE": [[1, 2, 3]],
                "CherSiPM.nDetectedPE": [[1, 2, 3]],
                "ScinPMT.nDetectedPE": [[0]], "CherPMT.nDetectedPE": [[0]],
            })
            sample = analysis.read_pion_file(path)
            factors = {name: 1. for name in calibration_values()}
            factors["scintillation_detected_pe_per_gev"] = 200.
            factors["cherenkov_detected_pe_per_gev"] = 200.
            with open_root(path) as root:
                signals = root["digitized"].arrays(library="ak")
            signals["ScinSiPM.ToA"] = ak.Array([[30., 30., 30.]])
            data = root_output.calibrated_chunk(signals, sample["provenance"]["SimulationMetadata"], factors, .33)
            self.assertEqual(data["n_scintillation_sipm_above_10mev_charge"][0], 1)
            self.assertEqual(data["n_scintillation_sipm_above_10mev_pe"][0], 1)
            self.assertTrue(data["scintillation_barycentre_xy_valid_charge"][0])
            self.assertFalse(data["scintillation_barycentre_time_valid_charge"][0])


class RootInputTests(unittest.TestCase):
    def test_absorbed_energy_empty_events_and_input_preservation(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = write_fixture(Path(temporary) / "digi_sample.root")
            digest = hashlib.sha256(path.read_bytes()).digest()
            sample = analysis.read_pion_file(path)
            self.assertEqual(sample["events"], 4)
            np.testing.assert_array_equal(sample["event_ids"], [3, 2, 1, 0])
            np.testing.assert_array_equal(sample["scintillation_sipm_charge"], [8., 0., -.25, 0.])
            np.testing.assert_array_equal(sample["scintillation_pmt_pe"], [12., 0., 4., 0.])
            np.testing.assert_allclose(sample["absorbed_energy_gev"], [18.] * 4)
            np.testing.assert_allclose(sample["absorbed_fraction"], [.9] * 4)
            self.assertEqual(hashlib.sha256(path.read_bytes()).digest(), digest)

    def test_bad_inputs_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            cases = [
                ({"digitized_ids": [0, 1, 2, 3]}, "EventID alignment"),
                ({"missing": "ScinPMT.nDetectedPE"}, "missing branch"),
                ({"missing": "EscapedEnergyl"}, "missing branch"),
                ({"leakage_enabled": False}, "truth leakage"),
                ({"pdg": -11}, "charged-pion"),
            ]
            for index, (options, message) in enumerate(cases):
                with self.subTest(options=options):
                    path = write_fixture(base / f"bad_{index}.root", **options)
                    with self.assertRaisesRegex(ValueError, message):
                        analysis.read_pion_file(path)

    def test_duplicate_energy_fails_before_output_creation(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            write_fixture(base / "digi_0.root")
            write_fixture(base / "digi_1.root")
            calibration = base / "calibration.json"
            calibration.write_text(json.dumps(calibration_values()))
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, "Duplicate truth energy"):
                    analysis.analyse(base, calibration, base / "results")
            self.assertFalse((base / "results").exists())

    def test_complete_scan_plots_tables_limits_and_input_preservation(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            os.environ.setdefault("MPLCONFIGDIR", str(base / "matplotlib"))
            factors = {
                "energy_gev": 20., "scintillation_charge_pe_per_gev": 224.,
                "cherenkov_charge_pe_per_gev": 54.,
                "scintillation_detected_pe_per_gev": 225.,
                "cherenkov_detected_pe_per_gev": 55.,
            }
            calibration = base / "calibration.json"
            calibration.write_text(json.dumps(factors))
            hashes = {calibration: hashlib.sha256(calibration.read_bytes()).digest()}
            rng = np.random.default_rng(123)
            for index, energy in enumerate([5., 20., 80.]):
                events = 600
                s_width = float(analysis.resolution_model(energy, .35, .04))
                c_width = float(analysis.resolution_model(energy, .40, .03))
                s_total = np.rint(rng.normal(225. * energy * .85, 225. * energy * .85 * s_width, events))
                c_total = np.rint(rng.normal(55. * energy * .7, 55. * energy * .7 * c_width, events))
                s_pmt = np.rint(.2 * s_total)
                c_pmt = np.rint(.2 * c_total)
                signals = {
                    "ScinSiPM.charge": ((s_total-s_pmt)*224./225.).reshape(-1, 1).tolist(),
                    "CherSiPM.charge": ((c_total-c_pmt)*54./55.).reshape(-1, 1).tolist(),
                    "ScinSiPM.nDetectedPE": (s_total-s_pmt).reshape(-1, 1).tolist(),
                    "CherSiPM.nDetectedPE": (c_total-c_pmt).reshape(-1, 1).tolist(),
                    "ScinPMT.nDetectedPE": s_pmt.reshape(-1, 1).tolist(),
                    "CherPMT.nDetectedPE": c_pmt.reshape(-1, 1).tolist(),
                }
                path = write_fixture(base / f"digi_{index}.root", energy=energy, signals=signals)
                hashes[path] = hashlib.sha256(path.read_bytes()).digest()
            captured_linearity = []
            original_save = analysis.save_figure
            def check_and_save(figure, directory, name):
                if name.startswith("linearity_"):
                    axis = figure.axes[0]
                    self.assertEqual(axis.get_ylim(), (0.5, 1.1))
                    references = []
                    for line in axis.lines:
                        y = line.get_ydata()
                        if len(y) == 2 and y[0] == y[1] and line.get_linestyle() == "--":
                            references.append(y[0])
                    self.assertCountEqual(references, [0.99, 1., 1.01])
                    captured_linearity.append(name)
                original_save(figure, directory, name)
            with contextlib.redirect_stdout(io.StringIO()), patch.object(analysis, "save_figure", side_effect=check_and_save):
                output, summary = analysis.analyse(base, calibration, base / "results")
            self.assertEqual(summary["settings"]["chi"], 0.33)
            self.assertEqual(len(summary["samples"]), 3)
            self.assertEqual(len(summary["linearity"]), 6)
            self.assertEqual(len(captured_linearity), 2)
            self.assertEqual(len(list(output.glob("*.png"))), 4)
            self.assertEqual(len(list((output / "distributions").glob("*.png"))), 6)
            self.assertEqual(len(list(output.rglob("*.pdf"))), 10)
            for sample in summary["samples"]:
                for result in sample["energy_distributions"].values():
                    self.assertEqual(result["fit"]["status"], "ok")
            self.assertEqual(json.loads((output / "electron_calibration.json").read_text()), factors)
            with (output / "event_energies.csv").open() as stream:
                self.assertEqual(len(list(csv.DictReader(stream))), 1800)
            self.assertTrue((output / "index.html").is_file())
            self.assertEqual(len(list((output / "root").glob("*.root"))), 3)
            self.assertEqual(len(summary["root_outputs"]), 3)
            self.assertNotEqual(analysis.reserve_output_directory(base / "results"), output)
            for path, digest in hashes.items():
                self.assertEqual(hashlib.sha256(path.read_bytes()).digest(), digest)


if __name__ == "__main__":
    unittest.main()
