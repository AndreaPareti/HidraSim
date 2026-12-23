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
            self.assertEqual(data["physics"]["reference_list"], physics)
            self.assertEqual(data["output"]["save_primary_direction"], card.startswith(DIRECTION))
            history = data["commands_through_run_start"]
            self.assertIn("/control/execute beam.mac", history)
            self.assertIn("/gps/particle mu-", history)
            self.assertEqual(history[-1], f"/run/beamOn {2-i}")
            self.assertEqual("/gps/energy 100 MeV" in history, i == 1)
        return runs[0]

    def test_default_counters_and_providers(self):
        data = self.simulate(CARD, workers=1)
        geometry = data["geometry"]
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

        physics = data["physics"]
        particles = physics["cross_sections"]
        self.assertEqual(particles["neutron"]["pdg_id"], 2112)
        self.assertTrue(any(p.get("models") for p in particles["e-"]["processes"]))
        self.assertTrue(any(provider["dataset"] == "G4PARTICLEXS"
                            for p in particles["neutron"]["processes"]
                            for provider in p.get("providers", [])))
        self.assertTrue(physics["datasets"]["G4EMLOW"]["available"])

    def test_direction_and_dataset_override(self):
        # An unversioned directory must not inherit the build's expected version.
        data = self.simulate(DIRECTION + CARD, G4PIIDATA=str(self.directory))
        dataset = data["physics"]["datasets"]["G4PII"]
        self.assertTrue(dataset["available"])
        self.assertIsNone(dataset["version"])

    def test_late_command(self):
        self.simulate("/run/initialize\n" + DIRECTION + "/run/beamOn 1\n",
                      fail="Illegal application state")

    def test_blocked_metadata_write(self):
        (self.directory / "DREMTubesout_Run0.metadata.json.tmp").mkdir()
        self.simulate(CARD, fail="RunMetadataWrite")

    @unittest.skipUnless(os.environ.get("HIDRA_TEST_HP") == "1", "requires neutron HP data")
    def test_neutron_hp(self):
        physics = self.simulate(CARD, physics="FTFP_BERT_HP")["physics"]
        self.assertTrue(physics["datasets"]["G4NDL"]["available"])
        self.assertTrue(any(provider["dataset"] == "G4NDL"
                            for p in physics["cross_sections"]["neutron"]["processes"]
                            for provider in p.get("providers", [])))


if __name__ == "__main__":
    unittest.main()
