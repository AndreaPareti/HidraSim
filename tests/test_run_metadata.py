"""Integration checks for a multithreaded build with the default geometry.

Run HIDRA_SIMULATION=build/DREMTubes python3 tests/test_run_metadata.py
in a configured Geant4 environment. Set HIDRA_TEST_HP=1 to also test G4NDL.
"""
import json
import os
from pathlib import Path
import subprocess
import tempfile
import unittest


BEAM = """/gps/particle mu-
/gps/energy 1 GeV
/gps/direction 0 0 1
/gps/position 0 0 -350 cm
"""
CARD = """/run/initialize
/control/execute beam.mac
/run/beamOn 2
/gps/energy 100 MeV
/run/beamOn 1
"""
DIRECTION = "/hidra/output/savePrimaryDirection true\n"


class RunMetadata(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.directory = Path(tmp.name)
        (self.directory / "beam.mac").write_text(BEAM)
        self.binary = str(Path(os.environ.get("HIDRA_SIMULATION", "build/DREMTubes")).resolve())

    def simulate(self, card, workers=2, physics="FTFP_BERT", fail=None, **env):
        (self.directory / "run.mac").write_text(card)
        args = [self.binary, "-t", str(workers), "-m", "run.mac", "-pl", physics, "-opt", "false"]
        result = subprocess.run(args, cwd=self.directory, env={**os.environ, **env},
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, timeout=180)
        paths = sorted(self.directory.glob("*.metadata.json"))
        if fail:
            self.assertNotEqual(result.returncode, 0)
            self.assertIn(fail, result.stdout)
            self.assertFalse(any(p.is_file() for p in paths))
            return
        self.assertEqual(result.returncode, 0, result.stdout[-2000:])
        self.assertEqual(len(paths), 2)
        self.assertFalse(list(self.directory.glob("*.metadata.json.tmp")))
        runs = [json.loads(p.read_text()) for p in paths]
        for i, data in enumerate(runs):
            self.assertGreater((self.directory / f"DREMTubesout_Run{i}.root").stat().st_size, 0)
            self.assertEqual(data["schema_version"], 1)
            self.assertEqual(data["run_id"], i)
            self.assertEqual(data["threads"], workers)
            self.assertEqual(data["requested_events"], 2 - i)
            self.assertEqual(data["command_line"], args)
            self.assertEqual(data["macro_path"], "run.mac")
            self.assertIn("geant4", data["geant4_version"].lower())
            self.assertEqual(set(data["physics"]), {"reference_list", "datasets", "production_cuts_mm"})
            self.assertEqual(data["physics"]["reference_list"], physics)
            cuts = data["physics"]["production_cuts_mm"]
            self.assertEqual(set(cuts), {"gamma", "electron", "positron", "proton"})
            self.assertTrue(all(cut > 0 for cut in cuts.values()))
            self.assertTrue(data["random"]["engine"])
            datasets = data["physics"]["datasets"]
            for version in datasets.values():
                self.assertRegex(version, r"^[0-9]+(?:[.][0-9]+)*$")
            self.assertEqual(datasets, runs[0]["physics"]["datasets"])
            self.assertEqual(data["output"]["save_primary_direction"], card.startswith(DIRECTION))
            history = data["commands_through_run_start"]
            self.assertIn("/control/execute beam.mac", history)
            self.assertIn("/gps/particle mu-", history)
            self.assertEqual(history[-1], f"/run/beamOn {2-i}")
            self.assertEqual("/gps/energy 100 MeV" in history, i == 1)
        return runs

    def test_default_counters_and_datasets(self):
        data, second = self.simulate(CARD, workers=1)
        geometry = data["geometry"]
        materials = geometry["materials"]
        self.assertEqual(materials["absorber"], "Steel304")
        self.assertEqual(materials["scintillating_fiber_core"], "Polystyrene")
        self.assertEqual(materials["scintillating_fiber_cladding"], "PMMA")
        self.assertEqual(materials["cherenkov_fiber_core"], "PMMA")
        self.assertEqual(materials["cherenkov_fiber_cladding"], "Fluorinated_Polymer")
        self.assertNotIn("sipm_sensor", materials)
        self.assertNotIn("sipm_window", materials)
        self.assertTrue(geometry["sipm_modules"])
        self.assertIn("leakage_scintillator", materials)
        self.assertNotIn("preshower_absorber", materials)
        self.assertEqual(data["random"]["seed_source"], "engine")
        self.assertIsInstance(data["random"]["initial_seeds"][0], int)
        self.assertEqual(data["random"], second["random"])
        for run, energy in ((data, 1.0), (second, 0.1)):
            source, = run["beam"]["sources"]
            self.assertEqual(source["particle"], "mu-")
            self.assertEqual(source["pdg_id"], 13)
            self.assertEqual(source["energy_distribution"], "Mono")
            self.assertEqual(source["energy_GeV"], energy)
            self.assertEqual(source["direction"], [0, 0, 1])
            self.assertEqual(source["position_distribution"], "Point")
            self.assertEqual(source["centre_mm"], [0, 0, -3500])
            self.assertNotIn("shape", source)
        counters = geometry["counters"]
        self.assertEqual(counters["excluded"], ["preshower"])
        self.assertCountEqual(counters["included"], [
            "backscatter", "lateral_leakage", "tail_catcher",
            "lateral_truth_leakage", "downstream_truth_leakage",
        ])
        self.assertTrue(geometry["backscatter_enabled"])
        self.assertEqual(counters["backscatter"]["output_variable"], "BackscatterEnergy")
        count = 4 * geometry["leakage_counter_layers"]
        self.assertEqual(counters["lateral_leakage"]["total_counters"], count)
        self.assertEqual(counters["tail_catcher"]["vector_index"], count)

        datasets = data["physics"]["datasets"]
        self.assertIn("G4PARTICLEXS", datasets)
        self.assertIn("G4EMLOW", datasets)

    def test_direction_and_dataset_override(self):
        # Exercise runtime overrides independently of the installed versions.
        versioned = self.directory / "G4PII1.2.3"
        versioned.mkdir()
        data, _ = self.simulate(DIRECTION + CARD, G4PIIDATA=str(versioned) + "/",
                                G4SAIDXSDATA=str(self.directory))
        datasets = data["physics"]["datasets"]
        self.assertEqual(datasets["G4PII"], "1.2.3")
        self.assertNotIn("G4SAIDDATA", datasets)

    def test_scan_seeds_beam_and_cuts(self):
        setup = """/run/setCutForAGivenParticle gamma 0.025 cm
/run/setCutForAGivenParticle e- 0.5 mm
/run/setCutForAGivenParticle e+ 0.75 mm
/run/setCutForAGivenParticle proton 1.25 mm
/gps/pos/type Plane
/gps/pos/shape Rectangle
/gps/pos/centre 7.5 -7.5 -3500 mm
/gps/pos/halfx 1.75 cm
/gps/pos/halfy 2 cm
/gps/ene/type Gauss
/gps/ene/mono 1 GeV
/gps/ene/sigma 20 MeV
"""
        card = "/random/setSeeds 0 1\n" + CARD.replace("/run/beamOn 2", setup + "/run/beamOn 2")
        first, second = self.simulate(card)
        for run in (first, second):
            self.assertEqual(run["random"]["initial_seeds"], [0, 1])
            self.assertEqual(run["random"]["seed_source"], "/random/setSeeds")
            self.assertEqual(run["physics"]["production_cuts_mm"], {
                "gamma": 0.25, "electron": 0.5, "positron": 0.75, "proton": 1.25,
            })
            source, = run["beam"]["sources"]
            self.assertEqual(source["shape"], "Rectangle")
            self.assertEqual(source["half_width_mm"], [17.5, 20])
            self.assertEqual(source["centre_mm"], [7.5, -7.5, -3500])
        first_source = first["beam"]["sources"][0]
        self.assertEqual(first_source["energy_distribution"], "Gauss")
        self.assertEqual(first_source["energy_GeV"], 1)
        self.assertEqual(first_source["sigma_GeV"], 0.02)
        self.assertNotIn("sigma_GeV", second["beam"]["sources"][0])

    def test_multiple_sources_and_reseeding(self):
        setup = """/random/setSeeds 1.2 2.5
/gps/source/add 2
/gps/particle e+
/gps/energy 25 MeV
/gps/position 0 0 -350 cm
/gps/direction 0 0 1
/gps/source/set 0
"""
        card = CARD.replace("/run/beamOn 2", setup + "/run/beamOn 2")
        card = card.replace("/gps/energy 100", "/random/setSeeds 1234 5678\n/gps/energy 100")
        first, second = self.simulate(card)
        self.assertEqual(first["random"]["initial_seeds"], [1, 2])
        self.assertEqual(second["random"]["initial_seeds"], [1234, 5678])
        for run, energy in ((first, 1.0), (second, 0.1)):
            primary, other = run["beam"]["sources"]
            self.assertEqual(primary["energy_GeV"], energy)
            self.assertEqual(other["particle"], "e+")
            self.assertEqual(other["intensity"], 2)
            self.assertEqual(other["energy_GeV"], 0.025)

    def test_late_command(self):
        self.simulate("/run/initialize\n" + DIRECTION + "/run/beamOn 1\n",
                      fail="Illegal application state")

    def test_blocked_metadata_write(self):
        (self.directory / "DREMTubesout_Run0.metadata.json.tmp").mkdir()
        self.simulate(CARD, fail="RunMetadataWrite")

    @unittest.skipUnless(os.environ.get("HIDRA_TEST_HP") == "1", "requires neutron HP data")
    def test_neutron_hp(self):
        physics = self.simulate(CARD, physics="FTFP_BERT_HP")[0]["physics"]
        self.assertIn("G4NDL", physics["datasets"])


if __name__ == "__main__":
    unittest.main()
