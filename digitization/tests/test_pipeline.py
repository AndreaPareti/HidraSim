"""Run the Python launcher and compiled stages on small ROOT fixtures.
Check saved PE, replay, configuration errors and protection of existing outputs.
"""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(HERE))
import run_pipeline as pipeline


class PipelineTests(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory(prefix="hidra pipeline ")
        self.addCleanup(directory.cleanup)
        self.base = Path(directory.name)
        self.raw = self.base / "raw Run0.root"
        self.metadata = self.raw.with_suffix(".metadata.json")
        self.config = json.loads((HERE / "config.json").read_text())
        self.check("fixture", self.raw)
        self.metadata.write_text(json.dumps({
            "run_id": 0,
            "readout": {"step_seed": 12345, "scin_pe_per_MeV": 20., "cher_pe_per_photon": .50},
            "geometry": dict(n_modules_x=2, n_modules_y=1, active_modules=2,
                             fibers_columns=2, fibers_rows=4, tube_radius_mm=1,
                             packing_factor=1.733, module_length_mm=2500,
                             rotated_modules=False, module_map=[0, 1], sipm_modules=[0]),
            "signal_helper_defaults": {"scin_attenuation_length_mm": 123.0}
        }))

    def check(self, *args):
        binary = pipeline.find_executable()
        command = [binary.with_name("pipeline_checks"), *map(str, args)]
        result = subprocess.run(command, env=pipeline.runtime_environment(binary),
                                capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def call(self, mode, directory, source=None, extra=(), success=True):
        config = self.base / "study.json"
        config.write_text(json.dumps(self.config))
        command = [sys.executable, HERE / "run_pipeline.py", mode, source or self.raw,
                   "--config", config, "--output-dir", self.base / directory, *extra]
        result = subprocess.run(command, text=True, capture_output=True, cwd=self.base)
        self.assertEqual(result.returncode == 0, success, result.stdout + result.stderr)
        return result.stdout + result.stderr

    def test_modes(self):
        self.config["output"]["keep_processed"] = True
        original = self.raw.read_bytes()
        self.call("run", "direct")
        reference = self.base / "direct/digi_raw Run0.root"
        self.assertFalse(list(reference.parent.glob("processed*.root")))
        self.check("inspect", reference, 0, 3, self.metadata, 1)
        self.call("run", "split", extra=["--keep-intermediate"])
        self.check("compare", reference, self.base / "split/digi_raw Run0.root")
        self.call("postprocess", "pe")
        pe = self.base / "pe/processed_Run0.root"
        self.check("inspect", pe, 0, 3, self.metadata, 0)
        self.call("validate", "unused", pe)
        self.config["postprocess"]["sipm"]["scintillation"]["pe_per_MeV"] = 0
        self.call("digitize", "sensors", pe)
        self.check("compare", reference, self.base / "sensors/digi_processed_Run0.root")
        self.call("digitize", "compact", reference)
        self.check("compare", reference, self.base / "compact/digi_digi_raw Run0.root")
        self.call("validate", "unused", reference)
        self.assertEqual(original, self.raw.read_bytes())

    def test_generation_yields(self):
        metadata = json.loads(self.metadata.read_text())
        for readout in ({}, {"scin_pe_per_MeV": 20., "cher_pe_per_photon": 0.}):
            self.metadata.write_text(json.dumps(dict(metadata, readout=readout)))
            self.assertIn("readout.", self.call("run", "wrong-metadata", success=False))
        self.metadata.write_text(json.dumps(metadata))
        for detector in ("sipm", "pmt"):
            target = self.config["postprocess"][detector]
            target["scintillation"]["pe_per_MeV"] = 20.
            target["cherenkov"]["pe_per_photon"] = .50
        self.call("run", "step")
        final = self.base / "step/digi_raw Run0.root"
        self.check("step", final)
        self.call("validate", "unused", final)
        self.call("digitize", "missing", final, success=False)
        self.call("run", "split", extra=["--keep-intermediate"])
        self.check("step", self.base / "split/digi_raw Run0.root")
        self.config["output"]["keep_processed"] = True
        self.call("run", "replay")
        replay = self.base / "replay/digi_raw Run0.root"
        self.call("digitize", "repeat", replay)
        self.check("compare", replay, self.base / "repeat/digi_digi_raw Run0.root")
        self.config["postprocess"]["sipm"]["cherenkov"]["pe_per_photon"] = 0.51
        self.assertIn("exceeds generated yield", self.call("run", "wrong-yield", success=False))

    def test_effects_and_provenance(self):
        self.call("postprocess", "pe")
        pe = self.base / "pe/processed_Run0.root"
        inherited = self.config.pop("postprocess")
        for name in ("scintillation", "cherenkov"):
            sensor = self.config["sipm_simulation"][name]
            for effect in ("dark_counts", "cross_talk", "delayed_cross_talk", "after_pulsing"):
                sensor[effect]["enabled"] = True
        self.config["output"].update(keep_processed=False, debug=True, waveforms_per_type=1)
        self.call("digitize", "noise", pe)
        record = json.loads((self.base / "noise/processing/Run0/processing.json").read_text())
        self.assertEqual(record["configuration"], dict(self.config, postprocess=inherited))
        self.assertEqual(record["entries"], 3)
        self.call("validate", "unused", self.base / "noise/digi_processed_Run0.root")

    def test_retention_and_limits(self):
        self.config["output"].update(keep_processed=True, keep_sd_info=True)
        for n in (0, 2):
            self.call("run", str(n), extra=["--events", str(n)])
            self.check("inspect", self.base / str(n) / "digi_raw Run0.root", 1, n, self.metadata, 1)

    def test_batch_and_protection(self):
        second = self.base / "other.root"
        second.write_bytes(self.raw.read_bytes())
        second.with_suffix(".metadata.json").write_bytes(self.metadata.read_bytes())
        self.call("run", "batch", extra=[second])
        self.assertEqual(len(list((self.base / "batch").glob("*.root"))), 2)
        self.call("run", "batch", second, ["--overwrite"], False)
        self.call("run", "batch", extra=["--overwrite"])
        self.call("run", "batch")
        self.assertEqual(len(list((self.base / "batch").glob("*.root"))), 3)

    def test_invalid_inputs(self):
        for failure in ("channel", "mismatch", "negative", "ambiguous", "raw-energy"):
            self.check("fixture", self.raw, failure)
            self.call("run", failure, success=False)
            self.assertFalse(list((self.base / failure).glob("*.root")))
        self.check("fixture", self.raw, "unit-suffixed")
        self.call("run", "old")
        self.metadata.unlink()
        self.call("run", "missing", success=False)

    def test_response_limits(self):
        target = self.config["postprocess"]["pmt"]["scintillation"]
        for value in (-1., 20.1):
            target["pe_per_MeV"] = value
            self.call("postprocess", "bad-yield", success=False)
        target["pe_per_MeV"] = 6.
        target["attenuation_length_mm"] = 0.
        self.call("postprocess", "bad-length", success=False)

    def test_invalid_settings(self):
        sensor = self.config["sipm_simulation"]["scintillation"]
        sensor["delayed_cross_talk"]["enabled"] = True
        self.assertIn("requires cross-talk", self.call("run", "bad", success=False))
        sensor["delayed_cross_talk"]["enabled"] = False
        sensor["pitch_um"] = -1
        self.assertIn("positive", self.call("run", "bad", success=False))
        sensor["pitch_um"] = 10
        sensor["typo"] = True
        self.assertIn("typo", self.call("run", "bad", success=False))
        del sensor["typo"]
        del self.config["postprocess"]["sipm"]["cherenkov"]["pe_per_photon"]
        self.assertIn("pe_per_photon", self.call("run", "bad", success=False))


if __name__ == "__main__":
    unittest.main()
