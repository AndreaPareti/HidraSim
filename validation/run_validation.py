#!/usr/bin/env python3
"""Build references, generate matched showers, then compare pre-digitization PE."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

from campaign import (BEAMS, CASES, MODES, HERE, REPO, NATIVE, digest, execute, load,
                      points, require, save, simulate, verify)
from build_references import BASE, COUNTER, git, native, variant


def config(case, beam, run):
    cfg = load(REPO/"digitization/config.json")
    post = cfg["postprocess"]
    post["seed"] = 392117 + 1000 * list(CASES).index(case) + 100 * list(BEAMS).index(beam) + run
    for group in ("pmt", "sipm"):
        for signal, length in zip(("scintillation", "cherenkov"), CASES[case]):
            post[group][signal].update(attenuation_enabled=True, attenuation_length_mm=length)
        post[group]["scintillation"]["pe_per_MeV"] = 9.5
        post[group]["cherenkov"]["pe_per_photon"] = 0.153
    return cfg


def process(folder, case, beam, run):
    source = folder/"on"/f"DREMTubesout_Run{run}.root"
    metadata = source.with_suffix(".metadata.json")
    binary = NATIVE/"digitization/hidra_digitize"
    out = folder/"post"/str(run)
    out.mkdir(parents=True, exist_ok=True)
    spec = dict(config=config(case, beam, run), source=digest(source),
                metadata=digest(metadata), binary_sha256=digest(binary))
    if (out/"complete.json").exists():
        verify(out, spec)
        return
    save(out/"config.json", spec["config"])
    with tempfile.TemporaryDirectory(dir=out) as stage:
        result = Path(stage)/"processed.root"
        execute([str(binary), "postprocess", str(source), "--metadata", str(metadata),
                 "--config", str(out/"config.json"), "--output", str(result)], out, "post.log")
        result.replace(out/"processed.root")
    save(out/"complete.json", dict(spec=spec, hashes={f: digest(out/f) for f in
                                                    ("processed.root", "post.log", "config.json")}))


def manifest(root, profile, threads):
    data = dict(profile=profile, threads=threads, attenuation_mm=CASES,
                runs={b: list(map(list, points(profile, b))) for b in BEAMS},
                commit=git("rev-parse", "HEAD").decode().strip(), baseline=BASE, counter=COUNTER,
                native_sha256=digest(NATIVE/"DREMTubes"),
                digitizer_sha256=digest(NATIVE/"digitization/hidra_digitize"),
                root_version=subprocess.check_output(["root-config", "--version"], text=True).strip())
    diff = git("diff", "HEAD", "--", "src", "include", "DREMTubes.cc", "digitization", "CMakeLists.txt")
    path = root/"manifest.json"
    if path.exists():
        require(load(path) == data and (root/"working.diff").read_bytes() == diff,
                "Build or campaign changed. Use a new --campaign directory.")
    else:
        (root/"working.diff").write_bytes(diff)
        save(path, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", choices=["smoke", "pilot", "full"], default="pilot")
    parser.add_argument("--threads", type=int, default=max(1, min(22, (os.cpu_count() or 2)-2)))
    parser.add_argument("--campaign", type=Path)
    parser.add_argument("--simulate-only", action="store_true")
    args = parser.parse_args()
    require(args.threads > 0, "Positive --threads required")
    root = (args.campaign or NATIVE.parent/args.profile).resolve()
    root.mkdir(exist_ok=True, parents=True)
    native(args.threads)
    manifest(root, args.profile, args.threads)
    for case in CASES:
        for mode in MODES:
            binary = variant(case, mode == "before", args.threads)
            for beam in BEAMS:
                simulate(root, args.profile, args.threads, case, mode, beam, binary)
        if not args.simulate_only:
            for beam in BEAMS:
                for run, _, _ in points(args.profile, beam):
                    process(root/case/beam, case, beam, run)
    if not args.simulate_only:
        for script in ("compare_stepping", "compare_signals", "compare_fibres", "analyze_response"):
            subprocess.run([sys.executable, HERE/(script+".py"), "--campaign", root], check=True)


if __name__ == "__main__":
    main()
