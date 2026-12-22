"""Run with python3 validation/test_validation.py from the thinning repository."""
import tempfile
import unittest
from pathlib import Path

import awkward as ak
import numpy as np

from campaign import BEAMS, CASES, card, digest, points, save, verify
from compare_signals import reconstruct, survival
from compare_stepping import exact
from readout import entrance, order
from run_validation import config
from analyze_response import calibration, reconstruct as energy
from statistics_pe import shifts, verdict


class TestValidation(unittest.TestCase):
    def test_alignment(self):
        for beam in BEAMS:
            lines = card("pilot", beam).splitlines()
            def value(key):
                return float(next(r for r in lines if r.startswith("/tbgeo/"+key+" ")).split()[1])
            g = dict(module_length_mm=2500, x_shift_mm=value("xshift"), y_shift_mm=value("yshift"),
                     horizontal_rotation_deg=value("horizrot"), vertical_rotation_deg=value("vertrot"))
            self.assertLess(entrance(g), 1e-8)
            with self.assertRaises(ValueError):
                entrance(dict(g, y_shift_mm=38.30))
            self.assertIn("/hits/inactivate /DREMTubes/CalorimeterSD", card("pilot", beam, True))
            self.assertEqual(list(points("pilot", beam))[2], (2, 40, 1000))

    def test_mapping_and_counts(self):
        slots = np.full(80, -1, dtype=int)
        slots[[42, 37]] = [0, 1]
        ids = np.flatnonzero(slots < 0)
        tree = {"ScinSiPM.TowerID": ak.Array([[37, 42], []]), "ScinSiPM.FiberID": ak.Array([[1, 0], []]),
                "ScinSiPM.nDetectedPE": ak.Array([[[2., 3.], [1.]], []]),
                "ScinSiPM.ToA": ak.Array([[[3., 4.], [4.]], []]), "ScinPMT.TowerID": ak.Array([ids, ids]),
                "ScinPMT.nDetectedPE": ak.Array(np.zeros((2, len(ids)))),
                "SiPMScin": [6, 0], "PMTScin": [0, 0], "TotalScin": [6, 0]}
        a = reconstruct(tree, "Scin", slots)
        self.assertEqual((a[0, 513], a[0, 0], a[1].sum()), (5, 1, 0))
        for key, wrong in (("ScinSiPM.TowerID", ak.Array([[36, 42], []])),
                           ("ScinSiPM.FiberID", ak.Array([[512, 0], []])),
                           ("TotalScin", [7, 0]), ("ScinSiPM.ToA", ak.Array([[[4.], [4.]], []]))):
            with self.assertRaises(ValueError):
                reconstruct({**tree, key: wrong}, "Scin", slots)

    def test_exact(self):
        ref = np.array([[0., 0.], [3., 2.], [4., 1.]])
        ids = np.array([2, 0, 1])
        exact(ref, ref[ids][order(ids, 3)], "SiPM")
        other = ref.copy()
        other[2, 1] += 1
        with self.assertRaisesRegex(ValueError, "EventID 2, channel 1"):
            exact(ref, other, "SiPM")
        for bad in ([2, 1], [1, 1, 2], [0, 1, 4]):
            with self.assertRaises(ValueError):
                order(np.array(bad), 3)

    def test_binning(self):
        bins = dict(distance_bins=250, distance_start_mm=0, distance_bin_width_mm=10)
        values = np.array([0, 1, 250, 251])
        for case, pair in CASES.items():
            settings = config(case, "electron", 0)["postprocess"]
            self.assertEqual(settings["pmt"], settings["sipm"])
            for name, length in zip(("scintillation", "cherenkov"), pair):
                self.assertTrue(settings["pmt"][name]["attenuation_enabled"])
                self.assertEqual(settings["pmt"][name]["attenuation_length_mm"], length)
            mu, var = survival(200, values, bins, 9.5, 20, pair[0])
            p = 9.5/20*np.exp(-np.array([0., 5., 2495., 2500.])/pair[0])
            np.testing.assert_allclose(mu, 200*p)
            np.testing.assert_allclose(var, 200*p*(1-p))
            self.assertLess(mu[-1], 95)
        for value in (np.array([-1]), np.array([252])):
            with self.assertRaises(ValueError):
                survival(10, value, bins, 9.5, 20, 3670)

    def test_shared_calibration(self):
        a = np.array([[100, 50, 150], [200, 150, 350]])
        data = {"legacyS": a, "legacyC": a*2, "postS": a*1.1, "postC": a*2}
        f = calibration(data)
        np.testing.assert_allclose(energy(data, "legacy", "electron", f).mean(0), 20)
        np.testing.assert_allclose(energy(data, "post", "electron", f).mean(0), [22, 20, 22, 20, 21])
        self.assertAlmostEqual(energy(data, "post", "pion", f)[:, 4].mean(), (22-.33*20)/.67)

    def test_bootstrap(self):
        x = np.arange(1., 121).reshape(-1, 1)
        result = shifts(x, x, 12)[0]
        self.assertTrue(result["resolution_compatible"])
        self.assertEqual(result["resolution_verdict"], "within")
        self.assertEqual(shifts(x, 2*x, 12)[0]["mean_verdict"], "outside")
        self.assertEqual(shifts(x[:8], x[:8], 12)[0]["mean_verdict"], "unassessed")
        self.assertEqual(verdict(-.01, .008, .01), "inconclusive")
        self.assertEqual(verdict(.001, .009, .01), "within")

    def test_resume(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp)
            (p/"sample").write_text("original")
            save(p/"complete.json", dict(spec={"run": 1}, hashes={"sample": digest(p/"sample")}))
            verify(p, {"run": 1})
            with self.assertRaises(ValueError):
                verify(p, {"run": 2})
            (p/"sample").write_text("edited")
            with self.assertRaises(ValueError):
                verify(p, {"run": 1})


if __name__ == "__main__":
    unittest.main()
