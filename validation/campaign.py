"""Configuration, run cards and reproducible execution of a TB2026 scan."""
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
sys.path.insert(0, str(REPO / "scripts"))
from module_shifts import project

CASES = {"nominal": [3670, 3809], "tb26": [6500, 9000], "long": [100000, 100000]}
BEAMS = {"electron": ("e-", 11, "436173 490494"), "pion": ("pi+", 211, "824537 878858")}
MODES = ("on", "off", "before")
NATIVE = REPO / "build/validation/native"


def points(profile, beam):
    energies = {"smoke": [10, 20, 40], "pilot": [10, 20, 40, 80],
                "full": [5, 10, 20, 30, 40, 60, 80, 100, 120]}[profile]
    for i, energy in enumerate(energies):
        n = {"smoke": 8, "pilot": 1000 if energy == 40 else 320,
             "full": 2000 if beam == "electron" else 10000}[profile]
        yield i, energy, n


def card(profile, beam, disabled=False):
    x, y = project(0, 0, 2500, 0, -2.5, 2.5)
    particle, _, seeds = BEAMS[beam]
    lines = ["/control/verbose 0", "/run/verbose 0", "/event/verbose 0", "/tracking/verbose 0",
             f"/random/setSeeds {seeds}", f"/tbgeo/xshift {7.5-x:.12f} mm",
             f"/tbgeo/yshift {-7.5-y:.12f} mm", "/tbgeo/horizrot -2.5 deg", "/tbgeo/vertrot 2.5 deg",
             "/tbgeo/fibermap fibers.csv", "/tbgeo/towermap towers.csv", "/run/initialize"]
    if disabled:
        lines.append("/hits/inactivate /DREMTubes/CalorimeterSD")
    lines += ["/run/printProgress 50", f"/gps/particle {particle}", "/gps/direction 0 0 1",
              "/gps/pos/type Plane", "/gps/pos/shape Rectangle", "/gps/pos/centre 7.5 -7.5 -3500 mm",
              "/gps/pos/halfx 20 mm", "/gps/pos/halfy 20 mm", "/gps/ene/type Mono"]
    for _, energy, n in points(profile, beam):
        lines += [f"/gps/energy {energy} GeV", f"/run/beamOn {n}"]
    return "\n".join(lines) + "\n"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def save(path, data):
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def load(path):
    return json.loads(path.read_text())


def require(test, message):
    if not test:
        raise ValueError(str(message))


def execute(command, cwd, log):
    print(time.strftime("%H:%M:%S"), cwd, *command, flush=True)
    with (cwd / log).open("w") as stream:
        status = subprocess.run(command, cwd=cwd, stdout=stream, stderr=subprocess.STDOUT)
    if status.returncode:
        raise RuntimeError(f"Exit {status.returncode}, see {cwd/log}")


def simulate(root, profile, threads, case, mode, beam, binary):
    folder = root / case / beam / mode
    folder.mkdir(parents=True, exist_ok=True)
    macro = card(profile, beam, mode == "off")
    command = [str(binary), "-m", "run.mac", "-t", str(threads), "-pl", "FTFP_BERT"]
    spec = dict(command=command, binary_sha256=digest(binary), macro=macro)
    done = folder / "complete.json"
    if done.exists():
        verify(folder, spec)
        return
    # Stage in a clean directory. A failed rerun cannot accidentally publish old ROOT files.
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        stage = Path(temp)
        (stage/"run.mac").write_text(macro)
        try:
            execute(command, stage, "run.log")
            files = ["run.mac", "run.log", "towers.csv", "fibers.csv"]
            for i, _, n in points(profile, beam):
                stem = f"DREMTubesout_Run{i}"
                files.extend([stem + ".root", stem + ".metadata.json"])
                md = load(stage / files[-1])
                require((md["requested_events"], md["run_id"], md["threads"]) == (n, i, threads), folder)
                helper = md["signal_helper_defaults"]
                require([helper[k + "_attenuation_length_mm"] for k in ("scin", "cher")] == CASES[case], folder)
            for name in files:
                require((stage/name).stat().st_size > 0, f"Empty simulation file {name}")
        except Exception as error:
            if (stage/"run.log").exists():
                (stage/"run.log").replace(folder/"failed.log")
            raise RuntimeError(f"Simulation failed in {folder}, see failed.log") from error
        for name in files:
            (stage/name).replace(folder/name)
    save(done, dict(spec=spec, hashes={name: digest(folder/name) for name in files}))


def verify(folder, spec=None):
    entry = load(folder / "complete.json")
    if spec is not None:
        require(entry["spec"] == spec, f"Run settings changed. Use a fresh campaign: {folder}")
    for name, value in entry["hashes"].items():
        require(digest(folder/name) == value, f"Modified artifact: {folder/name}")
