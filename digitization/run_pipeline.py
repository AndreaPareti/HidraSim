#!/usr/bin/env python3
"""Run the HiDRa detector response on one or more ROOT files.

Pass each input file and its JSON settings to the compiled digitizer.
Publish validated ROOT outputs and record each job in processing.json.

run          unattenuated SD PE -> thinning and attenuation -> sensor response
postprocess  unattenuated SD PE -> saved surviving photoelectrons
digitize     saved photoelectrons -> sensor response
validate     check an existing processed or digitized file
"""
import argparse
from contextlib import contextmanager
from datetime import datetime
import fcntl
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parent


def parse_arguments(argv):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("command", choices=["run", "postprocess", "digitize", "validate"])
    parser.add_argument("inputs", nargs="+", type=Path)
    parser.add_argument("--config", type=Path, default=HERE / "config.json")
    parser.add_argument("--output-dir", type=Path, default=REPO / "analysis")
    parser.add_argument("--events", type=int, default=-1, help="first N entries of each input (-1 for all)")
    parser.add_argument("--metadata", type=Path, help="explicit simulation metadata for one raw input")
    parser.add_argument("--keep-intermediate", action="store_true", help="run both stages and keep the PE file")
    parser.add_argument("--overwrite", action="store_true", help="replace only outputs belonging to this input")
    args = parser.parse_intermixed_args(argv)
    if args.keep_intermediate and args.command != "run":
        parser.error("--keep-intermediate is only valid for run")
    if args.events < -1:
        parser.error("--events must be -1 or nonnegative")
    if args.metadata and (len(args.inputs) != 1 or args.command not in ("run", "postprocess")):
        parser.error("--metadata requires one raw simulation input")
    args.inputs = [path.expanduser().resolve(strict=True) for path in args.inputs]
    if len(set(args.inputs)) != len(args.inputs):
        parser.error("duplicate input file")
    args.output_dir = args.output_dir.expanduser().resolve()
    if args.command != "validate":
        args.config = args.config.expanduser().resolve(strict=True)
    return args


def find_executable():
    override = os.environ.get("HIDRA_DIGITIZE")
    if override:
        return Path(executable(override))
    binary = REPO / "build/digitization/hidra_digitize"
    if binary.is_file():
        return binary
    return Path(executable("hidra_digitize"))


def runtime_environment(binary):
    # ROOT loads libraries dynamically. Use the same installation used by CMake.
    environment = os.environ.copy()
    runtime = binary.parent / "root-runtime.json"
    if runtime.is_file():
        root = read_json(runtime)
        environment["ROOTSYS"] = root["prefix"]
        view = Path(root["root"]).parent.parent
        environment["PATH"] = str(view / "bin") + os.pathsep + environment["PATH"]
        environment["ROOT_INCLUDE_PATH"] = str(view / "include")
        libraries = [root["library_dir"], str(Path(root["library_dir"]).parent / "lib64"), environment.get("LD_LIBRARY_PATH")]
        environment["LD_LIBRARY_PATH"] = os.pathsep.join(filter(None, libraries))
    return environment


def find_simulation_metadata(source, args):
    if args.command == "digitize":
        return None  # Geometry and PE settings come from the input ROOT file.
    if args.metadata:
        return args.metadata.expanduser().resolve(strict=True)
    sidecar = source.with_suffix(".metadata.json")
    return sidecar if sidecar.is_file() else None  # Otherwise try embedded metadata.


def read_json(path):
    with Path(path).open() as stream:
        return json.load(stream)


def write_json(path, value):
    """Replace a small status/config file atomically, including on failure."""
    path = Path(path)
    temp = path.with_name(path.name + '.tmp')
    temp.write_text(json.dumps(value, indent=2, allow_nan=False) + '\n')
    temp.replace(path)


def executable(path):
    candidate = shutil.which(str(path))
    if not candidate:
        raise ValueError(f'executable not found: {path}')
    return str(Path(candidate).resolve())


def processing_timestamp():
    return datetime.now().astimezone().strftime('%Y-%m-%d_%H-%M-%S')


def local_time():
    return datetime.now().astimezone().isoformat(timespec='seconds')


def output_label(source, metadata=None, command='run'):
    run = (metadata or {}).get('run_id')
    if run is not None:
        if type(run) is not int or run < 0:
            raise ValueError('simulation run_id must be a nonnegative integer')
        return f'Run{run}'
    match = re.search(r'(?:^|_)Run(\d+)(?:_|$)', source.stem)
    if match:
        return f'Run{int(match.group(1))}'
    stem = source.stem
    prefixes = ('processed_',) if command == 'digitize' else ('digi_', 'processed_') if command == 'validate' else ()
    for prefix in prefixes:
        if stem.startswith(prefix):
            stem = stem[len(prefix):]
            stem = re.sub(r'_\d{4}-\d{2}-\d{2}_\d{2}-\d{2}-\d{2}(?:_\d+)?$', '', stem)
            break
    return re.sub(r'[^\w.-]+', '_', stem).strip('._') or 'input'



@contextmanager
def output_paths(source, args, metadata):
    """Reserve matching file and record names for this input, including in batch jobs."""
    root = args.output_dir
    records = root / "processing"
    records.mkdir(parents=True, exist_ok=True)
    base = output_label(source, metadata, args.command)
    stamp = processing_timestamp()
    attempt = 0
    while True:
        suffix = "" if not attempt else "_" + stamp
        if attempt > 1:
            suffix += "_" + str(attempt)
        directory = records / (base + suffix)
        record = directory / "processing.json"
        files = {}
        if args.command == "postprocess" or args.keep_intermediate:
            files["postprocess"] = root / f"processed_{base}{suffix}.root"
        if args.command != "postprocess":
            files["digitize"] = root / f"digi_{source.stem}{suffix}.root"
        occupied = directory.exists() or any(file.exists() for file in files.values())
        if not args.overwrite and occupied:
            attempt += 1
            continue
        try:
            directory.mkdir(exist_ok=args.overwrite)
        except FileExistsError:
            attempt += 1
            continue
        break

    # Hold the lock until this job has written its outputs and processing record.
    descriptor = os.open(directory, os.O_RDONLY)
    try:
        fcntl.flock(descriptor, fcntl.LOCK_EX | fcntl.LOCK_NB)
        if args.overwrite and occupied:
            if not record.is_file():
                raise ValueError(f"cannot overwrite without ownership record {record}")
            previous = read_json(record)["execution"]
            if previous["source"] != str(source):
                raise ValueError(f"{directory} belongs to a different input")
            for path in files.values():
                if path.exists() and str(path) not in previous["outputs"]:
                    raise ValueError(f"unrelated output already exists: {path}")
        for path in files.values():
            if path in args.inputs or (path.exists() and any(path.samefile(p) for p in args.inputs)):
                raise ValueError(f"output would replace an input: {path}")
        yield files, record
    finally:
        os.close(descriptor)


def run_stage(mode, source, destination, metadata, args, log):
    """The executable verifies every tree before publication."""
    binary = find_executable()
    with tempfile.TemporaryDirectory(prefix=".stage-", dir=args.output_dir) as temporary:
        staged = Path(temporary) / "output.root"
        command = [binary, mode, source, "--config", args.config,
                   "--events", str(args.events), "--output", staged]
        if metadata:
            command.extend(["--metadata", metadata])
        print(f"{mode}: {source} -> {destination}", flush=True)
        snapshot = None
        with log.open("w") as stream, subprocess.Popen(
            command, env=runtime_environment(binary), stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, text=True
        ) as process:
            for line in process.stdout:
                # The C++ stage reports its effective settings separately from the progress log.
                if line.startswith("HIDRA_RECORD "):
                    snapshot = json.loads(line.split(" ", 1)[1])
                else:
                    stream.write(line)
                    print(line, end="", flush=True)
        if process.returncode or not snapshot:
            raise RuntimeError(f"{mode} failed, see {log}")
        if args.overwrite:
            staged.replace(destination)
        else:
            os.link(staged, destination)  # Atomic, fails if another job published this name.
        return snapshot


def process_input(source, args):
    metadata = find_simulation_metadata(source, args)
    simulation = read_json(metadata) if metadata else {}
    with output_paths(source, args, simulation) as (files, record):
        execution = dict(source=str(source), command=args.command, started=local_time(),
                         outputs=[], status="running")
        snapshot = {}
        try:
            # A separate PE file lets later sensor runs reuse the same random draws.
            if "postprocess" in files:
                snapshot = run_stage("postprocess", source, files["postprocess"], metadata,
                                     args, record.parent / "postprocess.log")
                execution["outputs"].append(str(files["postprocess"]))
                source = files["postprocess"]
                metadata = None
            if "digitize" in files:
                # By default, run both stages in one event loop to avoid an intermediate ROOT file.
                mode = "digitize" if args.command == "digitize" or args.keep_intermediate else "run"
                snapshot = run_stage(mode, source, files["digitize"], metadata, args,
                                     record.parent / f"{mode}.log")
                execution["outputs"].append(str(files["digitize"]))
            execution["status"] = "complete"
        except Exception as error:
            execution.update(status="failed", error=str(error))
            if args.overwrite and record.exists():
                record = record.with_name("failed-processing.json")
            raise
        finally:
            execution["finished"] = local_time()
            write_json(record, dict(snapshot, execution=execution))


def main(argv=None):
    try:
        args = parse_arguments(argv)
        binary = find_executable()
        for source in args.inputs:
            if args.command == "validate":
                subprocess.run([binary, "validate", source], check=True, env=runtime_environment(binary))
            else:
                process_input(source, args)
        return 0
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, subprocess.CalledProcessError) as error:
        print(f"run_pipeline: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
