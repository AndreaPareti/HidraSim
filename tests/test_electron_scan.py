"""Scientific and read-only ROOT I/O checks for the explicit electron analysis."""
import contextlib
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest

import awkward as ak
import numpy as np
import uproot

REPO = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "electron_scan", REPO / "analysis/analyze_electron_scan.py"
)
analysis = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(analysis)


def write_fixture(path, energy=20.0, scintillation_pe=None, cherenkov_pe=None,
                  scintillation_charge=None, cherenkov_charge=None,
                  scintillation_toa=None, cherenkov_toa=None,
                  digitized_ids=None, missing=None, pdg=-11):
    if scintillation_pe is None:
        scintillation_pe = [[100, 20], [], [30], [5, 5]]
    if cherenkov_pe is None:
        cherenkov_pe = [[10], [], [15], [5]]
    if scintillation_charge is None:
        scintillation_charge = [[60.5, 10.25], [], [-0.25], [2.5, 0.0]]
    if cherenkov_charge is None:
        cherenkov_charge = [[5.25], [], [7.75], [0.125]]
    if scintillation_toa is None:
        scintillation_toa = [[10.0, 20.0], [], [30.0], [float("nan"), 25.0]]
    if cherenkov_toa is None:
        cherenkov_toa = [[19.5], [], [float("nan")], [22.0]]

    events = len(scintillation_pe)
    event_ids = np.arange(events, dtype=np.int32)[::-1]
    truth = {
        "EventID": event_ids,
        "PrimaryPDGID": np.full(events, pdg, dtype=np.int32),
        "PrimaryParticleEnergy": np.full(events, energy * 1000.0),
    }
    digitized = {
        "EventID": event_ids if digitized_ids is None else np.asarray(digitized_ids, dtype=np.int32),
        "ScinSiPM.charge": ak.Array(scintillation_charge),
        "CherSiPM.charge": ak.Array(cherenkov_charge),
        "ScinSiPM.nDetectedPE": ak.Array(scintillation_pe),
        "CherSiPM.nDetectedPE": ak.Array(cherenkov_pe),
        "ScinSiPM.ToA": ak.Array(scintillation_toa),
        "CherSiPM.ToA": ak.Array(cherenkov_toa),
    }
    if missing in digitized:
        del digitized[missing]
    with uproot.recreate(path) as root:
        root.mktree("DREMTubesout", {key: value.dtype for key, value in truth.items()}).extend(truth)
        types = {}
        for key in digitized:
            if key == "EventID":
                types[key] = "int32"
            elif key.endswith("nDetectedPE"):
                types[key] = "var * int64"
            else:
                types[key] = "var * float64"
        root.mktree("digitized", types).extend(digitized)
        root["parameters/SimulationMetadata"] = json.dumps({"test_fixture": True})
    return path


class CalculationTests(unittest.TestCase):
    def test_energy_weighted_mean_peak_window_and_calibration(self):
        times = ak.Array([[20.01, 20.02, 24.01, 10., 30., float("nan"), 25., 26.]])
        charges = ak.Array([[1., 1., 18., 10., 10., 10., 0., -1.]])
        timing = analysis.new_energy_weighted_timing_accumulator()
        analysis.accumulate_energy_weighted_timing(timing, times, charges)
        result = analysis.finish_energy_weighted_timing(timing, 2.)
        self.assertAlmostEqual(result["mean_ns"], (20.01 + 20.02 + 18. * 24.01) / 20.)
        self.assertAlmostEqual(result["mpv_ns"], 24.05)
        self.assertAlmostEqual(result["total_selected_energy_gev"], 10.)
        self.assertAlmostEqual(result["histogram_energy_gev"].sum(), 10.)
        self.assertEqual(result["selected_channels"], 3)
        self.assertEqual(result["nonpositive_charge_channels"], 2)
        self.assertEqual(result["outside_window_channels"], 2)
        self.assertEqual(result["nonfinite_channels"], 1)
        mean = result["mean_ns"]
        peak = result["mpv_ns"]
        result = analysis.finish_energy_weighted_timing(timing, 4.)
        self.assertAlmostEqual(result["total_selected_energy_gev"], 5.)
        self.assertAlmostEqual(result["mean_ns"], mean)
        self.assertAlmostEqual(result["mpv_ns"], peak)

    def test_energy_weighted_timing_empty_tie_and_invalid_input(self):
        timing = analysis.new_energy_weighted_timing_accumulator()
        analysis.accumulate_energy_weighted_timing(timing, ak.Array([[20., 21.]]), ak.Array([[0., -1.]]))
        result = analysis.finish_energy_weighted_timing(timing, 2.)
        self.assertIsNone(result["mean_ns"])
        self.assertIsNone(result["mpv_ns"])
        timing = analysis.new_energy_weighted_timing_accumulator()
        analysis.accumulate_energy_weighted_timing(timing, ak.Array([[20.01, 20.11]]), ak.Array([[2., 2.]]))
        result = analysis.finish_energy_weighted_timing(timing, 2.)
        self.assertAlmostEqual(result["mpv_ns"], 20.05)
        self.assertEqual(len(result["tied_peak_centres_ns"]), 2)
        with self.assertRaises(ValueError):
            analysis.finish_energy_weighted_timing(timing, 0.)
        with self.assertRaises(ValueError):
            analysis.accumulate_energy_weighted_timing(timing, ak.Array([[20.]]), ak.Array([[float("nan")]]))
        with self.assertRaises(ValueError):
            analysis.accumulate_energy_weighted_timing(timing, ak.Array([[20.]]), ak.Array([[1., 2.]]))

    def test_sums_keep_empty_events_and_negative_charge(self):
        values = ak.Array([[1.25, 2.5], [], [-0.25]])
        np.testing.assert_array_equal(analysis.sum_fibre_values(values, "charge"), [3.75, 0, -0.25])
        counts = ak.Array([[1, 2], [], [4]])
        np.testing.assert_array_equal(analysis.sum_fibre_values(counts, "PE", True), [3, 0, 4])
        for bad in [[[float("nan")]], [[float("inf")]], [1.0, 2.0]]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                analysis.sum_fibre_values(ak.Array(bad), "charge")
        for bad in [[[-1]], [[1.5]]]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                analysis.sum_fibre_values(ak.Array(bad), "PE", True)

    def test_strict_window_pooled_mean_histogram_peak_and_tie(self):
        timing = analysis.new_timing_accumulator()
        analysis.accumulate_timing(timing, ak.Array([[10.0, 30.0, float("nan"), float("inf")], []]))
        analysis.accumulate_timing(timing, ak.Array([[20.01, 20.02, 20.11]]))
        timing = analysis.finish_timing_statistics(timing)
        self.assertEqual(timing["selected_channels"], 3)
        self.assertEqual(timing["outside_window_channels"], 2)
        self.assertEqual(timing["nonfinite_channels"], 2)
        self.assertAlmostEqual(timing["mean_ns"], (20.01 + 20.02 + 20.11) / 3)
        self.assertAlmostEqual(timing["mpv_ns"], 20.05)
        self.assertEqual(int(timing["histogram_counts"].sum()), 3)

        tie = analysis.new_timing_accumulator()
        analysis.accumulate_timing(tie, ak.Array([[20.01], [20.11]]))
        tie = analysis.finish_timing_statistics(tie)
        self.assertAlmostEqual(tie["mpv_ns"], 20.05)
        np.testing.assert_allclose(tie["tied_peak_centres_ns"], [20.05, 20.15])

        empty = analysis.finish_timing_statistics(analysis.new_timing_accumulator())
        self.assertIsNone(empty["mean_ns"])
        self.assertIsNone(empty["mpv_ns"])

    def test_calibration_and_event_average_preserve_correlations(self):
        sample = {
            "input_file": "calibration.root", "events": 3, "energy_gev": 20.0,
            "scintillation_charge": np.array([80., 100., 120.]),
            "cherenkov_charge": np.array([120., 100., 80.]),
            "scintillation_detected_pe": np.array([160., 200., 240.]),
            "cherenkov_detected_pe": np.array([360., 300., 240.]),
        }
        calibration = analysis.derive_calibration([sample])
        self.assertEqual(calibration["scintillation_charge_pe_per_gev"], 5.)
        self.assertEqual(calibration["cherenkov_charge_pe_per_gev"], 5.)
        self.assertEqual(calibration["scintillation_detected_pe_per_gev"], 10.)
        self.assertEqual(calibration["cherenkov_detected_pe_per_gev"], 15.)
        energies = analysis.reconstruct_event_energies(sample, calibration)
        for values in energies.values():
            self.assertAlmostEqual(values.mean(), 20.)
        np.testing.assert_array_equal(energies["average_charge"], [20., 20., 20.])
        self.assertGreater(np.std(energies["scintillation_charge"]), 0)
        sample["reconstructed_energies"] = energies
        response = analysis.summarize_response(sample)
        self.assertAlmostEqual(response["scintillation_calibrated_charge_over_pe"], 1.)
        self.assertAlmostEqual(response["cherenkov_calibrated_charge_over_pe"], 1.)
        with self.assertRaisesRegex(ValueError, "Missing"):
            analysis.derive_calibration([])

    def test_ratio_is_ratio_of_totals_not_mean_of_event_ratios(self):
        sample = {
            "events": 2, "energy_gev": 20.,
            "scintillation_charge": np.array([2., 18.]),
            "cherenkov_charge": np.array([2., 18.]),
            "scintillation_detected_pe": np.array([1., 3.]),
            "cherenkov_detected_pe": np.array([1., 3.]),
        }
        factors = {
            "scintillation_charge_pe_per_gev": 1., "cherenkov_charge_pe_per_gev": 1.,
            "scintillation_detected_pe_per_gev": 1., "cherenkov_detected_pe_per_gev": 1.,
        }
        sample["reconstructed_energies"] = analysis.reconstruct_event_energies(sample, factors)
        result = analysis.summarize_response(sample)
        self.assertEqual(result["scintillation_raw_charge_over_pe"], 5.)
        self.assertNotEqual(result["scintillation_raw_charge_over_pe"], 4.)
        self.assertIsNone(analysis.ratio_or_none(1., 0.))


class FitTests(unittest.TestCase):
    def test_gaussian_recovery_and_scale_invariant_resolution(self):
        rng = np.random.default_rng(42)
        values = rng.normal(20., 0.6, 30000)
        result = analysis.fit_gaussian_core(values)
        fit = result["fit"]
        self.assertEqual(fit["status"], "ok")
        self.assertAlmostEqual(fit["mean_gev"], 20., delta=0.02)
        self.assertAlmostEqual(fit["sigma_gev"], 0.6, delta=0.025)
        self.assertGreater(fit["resolution_error"], 0)
        self.assertEqual(int(result["histogram_counts"].sum()), len(values))
        scaled = analysis.fit_gaussian_core(values * 7.)["fit"]
        self.assertEqual(scaled["status"], "ok")
        self.assertAlmostEqual(fit["resolution"], scaled["resolution"], delta=1e-7)

    def test_mean_sigma_covariance_is_used(self):
        covariance = np.array([[1., 0., 0.], [0., 0.04, 0.006], [0., 0.006, 0.01]])
        resolution, uncertainty = analysis.relative_resolution(20., 2., covariance)
        expected_variance = (-2. / 20.**2)**2 * 0.04 + (1. / 20.)**2 * 0.01
        expected_variance += 2. * (-2. / 20.**2) * (1. / 20.) * 0.006
        self.assertAlmostEqual(resolution, 0.1)
        self.assertAlmostEqual(uncertainty, np.sqrt(expected_variance))

    def test_failed_gaussian_keeps_histogram_without_moment_fallback(self):
        few = analysis.fit_gaussian_core(np.arange(5.) + 1.)
        self.assertEqual(few["fit"]["status"], "insufficient_events")
        self.assertIsNone(few["fit"]["resolution"])
        self.assertEqual(int(few["histogram_counts"].sum()), 5)
        degenerate = analysis.fit_gaussian_core(np.ones(100))
        self.assertEqual(degenerate["fit"]["status"], "degenerate_distribution")
        with self.assertRaises(ValueError):
            analysis.fit_gaussian_core([float("nan")])

    def test_resolution_model_recovers_stochastic_and_constant_terms(self):
        samples = []
        for energy in [5., 10., 20., 40., 80., 120.]:
            resolution = float(analysis.resolution_model(energy, 0.22, 0.008))
            fit = {"status": "ok", "resolution": resolution, "resolution_error": 0.0003}
            samples.append({"energy_gev": energy, "energy_fits": {"signal": {"fit": fit}}})
        result = analysis.fit_resolution_trend(samples, "signal")
        self.assertEqual(result["status"], "ok")
        self.assertAlmostEqual(result["stochastic_sqrt_gev"], 0.22, delta=1e-6)
        self.assertAlmostEqual(result["constant"], 0.008, delta=1e-6)
        self.assertEqual(result["degrees_of_freedom"], 4)
        self.assertEqual(analysis.fit_resolution_trend(samples[:2], "signal")["status"], "insufficient_energy_points")


class RootInputTests(unittest.TestCase):
    def test_final_file_only_reading_keeps_events_and_source(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = write_fixture(Path(temporary) / "digi_sample.root")
            before = hashlib.sha256(path.read_bytes()).digest()
            sample = analysis.read_electron_file(path)
            self.assertEqual(sample["energy_gev"], 20.)
            self.assertEqual(sample["pdg_id"], -11)
            np.testing.assert_array_equal(sample["event_ids"], [3, 2, 1, 0])
            np.testing.assert_array_equal(sample["scintillation_charge"], [70.75, 0., -0.25, 2.5])
            np.testing.assert_array_equal(sample["scintillation_detected_pe"], [120, 0, 30, 10])
            self.assertEqual(sample["scintillation_timing"]["selected_channels"], 2)
            self.assertAlmostEqual(sample["scintillation_timing"]["mean_ns"], 22.5)
            self.assertEqual(hashlib.sha256(path.read_bytes()).digest(), before)

    def test_bad_alignment_branches_lengths_and_particle_are_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            cases = [
                ({"digitized_ids": [0, 1, 2, 3]}, "EventID alignment"),
                ({"missing": "CherSiPM.charge"}, "missing branch"),
                ({"scintillation_toa": [[20.], [], [20.], [20., 20.]]}, "fibre lengths"),
                ({"pdg": 211}, "electron/positron"),
            ]
            for index, (options, message) in enumerate(cases):
                with self.subTest(options=options):
                    path = write_fixture(base / f"bad_{index}.root", **options)
                    with self.assertRaisesRegex(ValueError, message):
                        analysis.read_electron_file(path)

    def test_missing_calibration_does_not_create_results(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            write_fixture(base / "digi_sample.root", energy=10.)
            with contextlib.redirect_stdout(io.StringIO()):
                with self.assertRaisesRegex(ValueError, "Missing 20"):
                    analysis.analyse(base, base / "results")
            self.assertFalse((base / "results").exists())

    def test_complete_scan_writes_plots_tables_and_preserves_input(self):
        with tempfile.TemporaryDirectory() as temporary:
            base = Path(temporary)
            os.environ.setdefault("MPLCONFIGDIR", str(base / "matplotlib"))
            rng = np.random.default_rng(123)
            input_hashes = {}
            for index, energy in enumerate([5., 20., 80.]):
                events = 600
                scintillation_width = float(analysis.resolution_model(energy, 0.20, 0.008))
                cherenkov_width = float(analysis.resolution_model(energy, 0.22, 0.008))
                scintillation_pe = np.rint(rng.normal(225. * energy, 225. * energy * scintillation_width, events))
                cherenkov_pe = np.rint(rng.normal(54. * energy, 54. * energy * cherenkov_width, events))
                scintillation_charge = scintillation_pe * (0.998 - 0.0001 * energy)
                cherenkov_charge = cherenkov_pe * (0.999 - 0.00005 * energy)
                times = np.resize([10., 30., float("nan"), 20.35], events).reshape(-1, 1).tolist()
                path = write_fixture(
                    base / f"digi_{index}.root", energy=energy,
                    scintillation_pe=scintillation_pe.reshape(-1, 1).tolist(),
                    cherenkov_pe=cherenkov_pe.reshape(-1, 1).tolist(),
                    scintillation_charge=scintillation_charge.reshape(-1, 1).tolist(),
                    cherenkov_charge=cherenkov_charge.reshape(-1, 1).tolist(),
                    scintillation_toa=times, cherenkov_toa=times,
                )
                input_hashes[path] = hashlib.sha256(path.read_bytes()).digest()
            with contextlib.redirect_stdout(io.StringIO()):
                output, summary = analysis.analyse(base, base / "results")
            self.assertEqual(len(summary["samples"]), 3)
            anchor = summary["response"][1]
            self.assertEqual(anchor["energy_gev"], 20.)
            self.assertAlmostEqual(anchor["scintillation_calibrated_charge_over_pe"], 1.)
            self.assertEqual(len(list(output.glob("*.png"))), 7)
            self.assertEqual(len(list((output / "distributions").glob("*.png"))), 12)
            self.assertEqual(len(list(output.rglob("*.pdf"))), 19)
            self.assertTrue((output / "timing_energy_weighted.csv").is_file())
            self.assertTrue((output / "index.html").is_file())
            loaded = json.loads((output / "summary.json").read_text())
            self.assertEqual(len(loaded["resolution_models"]), 6)
            for sample in loaded["samples"]:
                self.assertEqual(sample["scintillation_timing"]["selected_channels"], 150)
                weighted = sample["scintillation_energy_weighted_timing"]
                self.assertAlmostEqual(weighted["mean_ns"], 20.35)
                self.assertAlmostEqual(weighted["mpv_ns"], 20.35)
                self.assertGreater(weighted["total_selected_energy_gev"], 0.)
                for result in sample["energy_distributions"].values():
                    self.assertEqual(result["fit"]["status"], "ok")
            with (output / "event_totals.csv").open() as stream:
                self.assertEqual(sum(1 for line in stream), 1801)
            for path, digest in input_hashes.items():
                self.assertEqual(hashlib.sha256(path.read_bytes()).digest(), digest)
            next_directory = analysis.reserve_output_directory(base / "results")
            self.assertNotEqual(next_directory, output)
            self.assertTrue((output / "index.html").is_file())


if __name__ == "__main__":
    unittest.main()
