#!/usr/bin/env python3
"""T5/T6 settings check on Kaggle (6 Dec 2026).

Re-runs gene search and classification of the 30 Oct 2026 phase-2 baseline on three
existing assemblies from the phase-2 assembler comparison, with the exact phase-2 code
(project_bundle), the frozen reference snapshot and the phase-2 seeded database.
Nothing is assembled here and no historical result is overwritten.
"""
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tarfile
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

INPUT = Path("/kaggle/input")
WORK = Path("/kaggle/working")
OUT = WORK / "out"
PROJECT = WORK / "project"
ENV = WORK / "toolenv"
VFDB_RUNTIME_SHA = "76688fa71e6519c0390bc9f7dfe17245fbf54cd14795a9a20a801d62ea81a060"


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def one(pattern):
    found = list(INPUT.rglob(pattern))
    if len(found) != 1:
        raise RuntimeError(f"Expected exactly one {pattern}, found {found}")
    return found[0]


def safe_extract(archive, target):
    target = Path(target).resolve()
    with tarfile.open(archive) as tar:
        for m in tar.getmembers():
            if not (target / m.name).resolve().is_relative_to(target) or m.issym() or m.islnk():
                raise RuntimeError(f"Unsafe archive member: {m.name}")
        tar.extractall(target, filter="data")


def run(cmd, log, **kw):
    with open(OUT / log, "w") as f:
        proc = subprocess.run(list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT, **kw)
    if proc.returncode:
        raise RuntimeError(f"{cmd[0]} failed with {proc.returncode}; see {log}")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    journal = {"started_at": utc(), "host": platform.platform(), "checks": {}}
    try:
        # 1. Frozen phase-2 inputs, verified against the frozen input manifest.
        bundle, manifest_path = one("project_bundle.tar.gz.bin"), one("input_manifest.json")
        manifest = json.loads(manifest_path.read_text())
        if digest(bundle) != manifest["archive"]["sha256"]:
            raise RuntimeError("Project bundle checksum mismatch")
        safe_extract(bundle, PROJECT)
        for row in manifest["files"]:
            if digest(PROJECT / row["path"]) != row["sha256"]:
                raise RuntimeError(f"Project file checksum mismatch: {row['path']}")
        snapshot = WORK / "snapshot"
        safe_extract(one("reference_snapshot.tar.gz.bin"), snapshot)
        snap_manifest = next(snapshot.rglob("manifest.json"))
        if digest(snap_manifest) != manifest["reference_manifest_sha256"]:
            raise RuntimeError("Reference manifest checksum mismatch")
        snap = snap_manifest.parent
        for row in json.loads(snap_manifest.read_text())["files"]:
            if digest(snap / row["path"]) != row["sha256"]:
                raise RuntimeError(f"Reference checksum mismatch: {row['path']}")
        journal["checks"]["phase2_inputs"] = "project bundle, all project files and reference snapshot match"

        # 2. New inputs of this check, verified against their checksum list.
        sums = one("SHA256SUMS")
        check_dir = sums.parent
        for line in sums.read_text().splitlines():
            sha, name = line.split()
            if digest(check_dir / name) != sha:
                raise RuntimeError(f"Check input checksum mismatch: {name}")
        journal["checks"]["check_inputs"] = "all files in SHA256SUMS match"

        # 3. References exactly as the phase-2 baseline used them.
        for rel in ("data/vfdb", "data/card", "data/results"):
            shutil.rmtree(PROJECT / rel, ignore_errors=True)
        for p in PROJECT.joinpath("data").glob("*.db*"):
            p.unlink()
        shutil.copytree(snap / "vfdb", PROJECT / "data/vfdb")
        shutil.copytree(snap / "card", PROJECT / "data/card")
        (PROJECT / "data/results").mkdir()
        nt = PROJECT / "data/vfdb/VFDB_setA_nt.fas"
        lines = []
        for line in nt.read_bytes().splitlines(keepends=True):
            if line.startswith(b">"):
                try:
                    line.decode("utf-8")
                except UnicodeDecodeError:
                    line = line.decode("latin-1").encode("utf-8")
            lines.append(line)
        nt.write_bytes(b"".join(lines))
        if digest(nt) != VFDB_RUNTIME_SHA:
            raise RuntimeError("VFDB runtime file differs from the phase-2 runtime file")
        journal["checks"]["vfdb_runtime_sha256"] = VFDB_RUNTIME_SHA
        with (PROJECT / "config/settings.py").open("a") as f:
            f.write("\n# Same runtime override as the phase-2 baseline.\nBLAST_NUM_THREADS = 4\n")
        db = WORK / "check.db"
        shutil.copyfile(check_dir / "seeded_reference.db", db)

        # 4. Tools: same BLAST+ version as phase 2 (2.16.0), Python 3.11.
        mm = WORK / "micromamba"
        archive = WORK / "micromamba.tar.bz2"
        urllib.request.urlretrieve("https://micro.mamba.pm/api/micromamba/linux-64/latest", archive)
        with tarfile.open(archive) as tar:
            mm.write_bytes(tar.extractfile("bin/micromamba").read())
        mm.chmod(0o755)
        run([mm, "create", "-y", "-p", ENV, "--override-channels", "--strict-channel-priority",
             "-c", "conda-forge", "-c", "bioconda", "python=3.11", "pip", "blast=2.16.0"], "install_tools.log")
        envcmd = [mm, "run", "-p", ENV]
        run(envcmd + [ENV / "bin/python", "-m", "pip", "install", "-r", PROJECT / "requirements.txt"], "install_python.log")
        run(envcmd + ["blastn", "-version"], "tool_versions.log")

        # 5. The check itself.
        env = dict(os.environ, NANOPORE_DB_URL=f"sqlite:///{db}", PYTHONPATH=str(PROJECT))
        run(envcmd + [ENV / "bin/python", check_dir / "run_check.py", check_dir, OUT], "check.log",
            cwd=PROJECT, env=env)

        # 6. Validation: the Unicycler T6 assembly must reproduce the baseline T6 result.
        skip = {"phase", "label", "contigs"}
        base = json.loads((check_dir / "baseline_test6_metagenomic_classification.json").read_text())
        mine = json.loads((OUT / "validate_t6_unicycler_classification.json").read_text())
        diff = sorted(k for k in (set(base) | set(mine)) - skip if base.get(k) != mine.get(k))
        journal["checks"]["validation_t6_unicycler_matches_baseline"] = not diff
        journal["checks"]["validation_differences"] = diff
        journal["status"] = "completed" if not diff else "completed_validation_mismatch"
    except Exception as exc:  # recorded, then re-raised so the run shows as failed
        journal["status"] = "failed"
        journal["error"] = repr(exc)
        raise
    finally:
        journal["finished_at"] = utc()
        (OUT / "journal.json").write_text(json.dumps(journal, indent=1))
        shutil.rmtree(PROJECT, ignore_errors=True)  # keep the output small: results only
        shutil.rmtree(WORK / "snapshot", ignore_errors=True)
        shutil.rmtree(ENV, ignore_errors=True)
        for p in (WORK / "micromamba", WORK / "micromamba.tar.bz2"):
            p.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
