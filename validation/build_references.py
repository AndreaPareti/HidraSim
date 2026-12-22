"""Build the unmodified candidate plus validation-only Geant4 variants."""
import difflib
from pathlib import Path
import shutil
import subprocess
import tempfile

from campaign import CASES, REPO, NATIVE, digest, execute, load, require, save

BASE = "b97037f0a1b9a1db2e4cc8af5831ae2b2a3e29cd"
COUNTER = "860872f5214a5d91aaa3bcbbfc8e25a5cbb41b1b"
INPUTS = ["CMakeLists.txt", "DREMTubes.cc", "include", "src", "cmake",
          "DREMTubes_gui.mac", "DREMTubes_init_vis.mac", "DREMTubes_run.mac"]


def git(*args):
    return subprocess.check_output(["git", *args], cwd=REPO)


def edit(path, old, new):
    contents = path.read_text()
    require(contents.count(old) == 1, f"Unexpected source in {path}: {old}")
    path.write_text(contents.replace(old, new))


def prepare(src, before, case):
    if before:
        archive = git("archive", BASE, *INPUTS)
        subprocess.run(["tar", "-xf", "-"], cwd=src, input=archive, check=True)
    else:
        for name in INPUTS:
            source = REPO / name
            if source.is_dir():
                shutil.copytree(source, src/name)
            else:
                shutil.copyfile(source, src/name)
    original = {p: p.read_text() for sub in ("include", "src") for p in (src/sub).iterdir()
                if p.suffix in {".hh", ".cc"}}
    if before:
        # Reproduce only the backscatter changes from PR #25, before adding EventID.
        diff = git("diff", "-U1", COUNTER + "^", COUNTER, "--", "include", "src")
        subprocess.run(["patch", "--no-backup-if-mismatch", "--fuzz=0", "-p1"],
                       input=diff, cwd=src, check=True)
        geo = src/"include/DREMTubesGeoPar.hh"
        edit(geo, "// 70 modules -> TB25", "/*\n// 70 modules -> TB25")
        edit(geo, "/*\n// 80 modules -> TB26", "*/\n// 80 modules -> TB26")
        edit(geo, "NofFibersrow/2;*/", "NofFibersrow/2;")
        edit(src/"src/DREMTubesRunAction.cc", 'addI("PrimaryPDGID");',
             'addI("PrimaryPDGID");\n    addI("EventID");')
        event = src/"src/DREMTubesEventAction.cc"
        edit(event, "EndOfEventAction(const G4Event* )", "EndOfEventAction(const G4Event* event)")
        edit(event, "analysisManager->AddNtupleRow();",
             'analysisManager->FillNtupleIColumn(ColumnId("EventID"), event->GetEventID());\n'
             '    analysisManager->AddNtupleRow();')
    if case != "nominal":
        for tag, old, value in zip("SC", ("367.0", "380.9"), CASES[case]):
            edit(src/"include/DREMTubesSignalHelper.hh", f"f{tag}AttenuationLength = {old}*CLHEP::cm;",
                 f"f{tag}AttenuationLength = {value}.0*CLHEP::mm;")
    patch = []
    for path in sorted(original):
        name = str(path.relative_to(src))
        patch.extend(difflib.unified_diff(original[path].splitlines(True), path.read_text().splitlines(True),
                                          "a/" + name, "b/" + name))
    return "".join(patch)


def variant(case, before, jobs):
    if not before and case == "nominal":
        return NATIVE/"DREMTubes"
    folder = NATIVE.parent / ("before" if before else "candidate") / case
    folder.mkdir(exist_ok=True, parents=True)
    binary = folder/"build/DREMTubes"
    with tempfile.TemporaryDirectory(dir=folder) as temp:
        tmp = Path(temp)
        patch = prepare(tmp, before, case)
        hashes = {str(f.relative_to(tmp)): digest(f) for f in tmp.rglob("*") if f.is_file()}
        if (folder/"build.json").exists():
            stored = load(folder/"build.json")
            if stored["sources"] == hashes and binary.exists() and digest(binary) == stored["binary_sha256"]:
                return binary
        src = folder/"source"
        # Current inputs only. Never copy a .git directory from the parent worktree.
        shutil.copytree(tmp, src, dirs_exist_ok=True)
    (folder/"changes.patch").write_text(patch)
    command = ["cmake", "-S", "source", "-B", "build", "-DCMAKE_BUILD_TYPE=Release",
               "-DBUILD_TESTING=OFF", "-DCMAKE_DISABLE_FIND_PACKAGE_Git=ON"]
    execute(command, folder, "configure.log")
    execute(["cmake", "--build", "build", "--target", "DREMTubes", "-j", str(jobs)], folder, "build.log")
    save(folder/"build.json", dict(sources=hashes, binary_sha256=digest(binary),
                                   reference=BASE if before else git("rev-parse","HEAD").decode().strip(),
                                   backscatter=COUNTER, configure=command))
    return binary


def native(jobs):
    NATIVE.mkdir(exist_ok=True, parents=True)
    execute(["cmake", "-S", str(REPO), "-B", ".", "-DCMAKE_BUILD_TYPE=Release",
             "-DWITH_SIPM_DIGITIZER=ON"], NATIVE, "configure.log")
    execute(["cmake", "--build", ".", "-j", str(jobs)], NATIVE, "build.log")
