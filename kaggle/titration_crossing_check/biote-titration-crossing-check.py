#!/usr/bin/env python3
"""Reads-vs-Flye crossing check on real E. coli O157:H7 Sakai reads (7 Dec 2026).

Runs the phase-2 titration logic (30 Oct 2026, word size 11) on NEW subsets of the real
MinION run DRR198813: seed 1 at 6x and 7x (new) and at 8x (validation re-run), and seeds
2 and 3 at 5x, 6x, 7x and 8x. Arms per cell: raw reads, Unicycler (normal), Flye (isolate).

Same code (frozen project bundle), same reference snapshot, same seeded reference tables,
same tool builds as phase 2 (explicit conda spec of the phase-2 environment). Raw reads are
downloaded from ENA inside this kernel and verified by MD5. Nothing historical is overwritten.
"""
import argparse
import hashlib
import json
import os
import platform
import shutil
import signal
import sqlite3
import subprocess
import sys
import tarfile
import threading
import time
import traceback
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

INPUT = Path("/kaggle/input")
WORK = Path("/kaggle/working")
OUT = WORK / "out"

ENA_URL = "https://ftp.sra.ebi.ac.uk/vol1/fastq/DRR198/DRR198813/DRR198813_1.fastq.gz"
ENA_BYTES = 8087181406
ENA_MD5 = "43317b9cbb87bdc836b6e10120ab88ae"
VFDB_RUNTIME_SHA = "76688fa71e6519c0390bc9f7dfe17245fbf54cd14795a9a20a801d62ea81a060"
SEEDED_DB_SHA = "d0c2dfd2a87f8dff141466ec6d39d4c9fbee3a727be8372089e9d8c4add3cd50"
FROZEN_SEED1_SHA = {
    5.0: "35867743f9cb5b181db1ee7b5e4f1df8f902b6f1a6caf59bfd71ecb403139995",
    8.0: "b8cfb6c182fc58c74efd3f78615a34f095bbafcf5eb584440e5a490a9d34f970",
}
COVERAGES = [5.0, 6.0, 7.0, 8.0]
SEEDS = [1, 2, 3]
WORD_SIZE = 11
THREADS = 4
# (seed, coverage): validation first, then new seed-1 levels, then seeds 2 and 3.
CELLS = [(1, 8.0), (1, 6.0), (1, 7.0)] + [(s, c) for s in (2, 3) for c in COVERAGES]
FALLBACK_SPECS = ["python=3.11.9", "pip", "blast=2.16.0", "flye=2.9.5", "unicycler=0.5.1",
                  "quast=5.3.0", "spades=4.0.0", "racon=1.5.0", "minimap2=2.28"]


def utc():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def log(*a):
    print(f"[{utc()}]", *a, flush=True)


def digest(path, algo="sha256"):
    h = hashlib.new(algo)
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(json.dumps(value, indent=1, default=str) + "\n")
    tmp.replace(path)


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


def run(cmd, logname, **kw):
    """Run a command, log to OUT/logname, raise on failure."""
    log("RUN", json.dumps(list(map(str, cmd))))
    with open(OUT / logname, "w") as f:
        proc = subprocess.run(list(map(str, cmd)), stdout=f, stderr=subprocess.STDOUT, **kw)
    if proc.returncode:
        raise RuntimeError(f"{cmd[0]} failed with {proc.returncode}; see {logname}")


def download(url, dest, expected_bytes, tries=15):
    """Resumable HTTPS download; raises unless the final size equals expected_bytes."""
    dest = Path(dest)
    for attempt in range(tries):
        have = dest.stat().st_size if dest.exists() else 0
        if have == expected_bytes:
            return
        if have > expected_bytes:
            dest.unlink()
            have = 0
        req = urllib.request.Request(url, headers={"Range": f"bytes={have}-"} if have else {})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                if have and r.status != 206:
                    log("server ignored Range; restarting download")
                    dest.unlink()
                    continue
                with dest.open("ab" if have else "wb") as f:
                    while True:
                        chunk = r.read(8 << 20)
                        if not chunk:
                            break
                        f.write(chunk)
        except Exception as exc:
            log(f"download attempt {attempt + 1} failed after {dest.stat().st_size if dest.exists() else 0} bytes: {exc!r}")
            time.sleep(min(60, 5 * 2 ** attempt))
    size = dest.stat().st_size if dest.exists() else 0
    if size != expected_bytes:
        raise RuntimeError(f"Download incomplete: {size} of {expected_bytes} bytes")


def pick_tmp():
    for cand in (Path("/tmp/biote_crossing"), Path("/kaggle/temp"), WORK / "scratch"):
        try:
            cand.mkdir(parents=True, exist_ok=True)
            probe = cand / ".probe"
            probe.write_text("x")
            probe.unlink()
            free = shutil.disk_usage(cand).free
            log(f"scratch candidate {cand}: {free / 1e9:.1f} GB free")
            if free > 30e9 or cand.parent == WORK:
                return cand
        except OSError as exc:
            log(f"scratch candidate {cand} unusable: {exc!r}")
    return WORK / "scratch"


def table_hash(db, table):
    h = hashlib.sha256()
    con = sqlite3.connect(db)
    for row in con.execute(f"select * from {table} order by id"):
        h.update(repr(row).encode() + b"\n")
    con.close()
    return h.hexdigest()


GENE_KEYS = ("truth", "found", "true_pos", "recall", "precision", "missed", "extra")


def same_scores(mine, expected):
    return all(mine.get(k) == expected.get(k) for k in GENE_KEYS)


# ───────────────────────────── workers (run inside the tool environment) ─────────────────────────────

def worker_setup(project):
    os.chdir(project)
    sys.path.insert(0, str(project))
    from config import settings
    settings.BLAST_NUM_THREADS = THREADS   # same runtime override as the phase-2 worker
    return settings


def worker_subsample(project, tmp, out, seed):
    settings = worker_setup(project)
    from nanopore_pipeline.utils.sequence_io import parse_sequences, subsample_to_coverages
    ref = settings.SAMPLES_DIR / "ecoli_O157H7_reference.fasta"
    genome_size = sum(r.length for r in parse_sequences(ref))
    reads = tmp / "reads" / "DRR198813_1.fastq.gz"
    t0 = time.monotonic()
    res = subsample_to_coverages(reads, genome_size, COVERAGES, tmp / "subsets" / f"seed{seed}",
                                 min_length=settings.ASSEMBLY_MIN_READ_LENGTH, seed=seed)
    info = {"seed": seed, "genome_size": genome_size, "min_length": settings.ASSEMBLY_MIN_READ_LENGTH,
            "seconds": round(time.monotonic() - t0, 1), "subsets": {}}
    for c, v in res.items():
        info["subsets"][f"{c:g}"] = None if v is None else {**v, "sha256": digest(v["path"]), "path": Path(v["path"]).name}
    write_json(out / f"subsets_seed{seed}.json", info)
    log(f"subsample seed {seed} done: {json.dumps(info)}")


def worker_cells(project, tmp, out, expected_path, ref_hash_path):
    settings = worker_setup(project)
    from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
    from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
    from nanopore_pipeline.pipeline_runner import PipelineRunner
    from nanopore_pipeline.utils.sequence_io import compute_stats, parse_sequences
    from run_assembler_comparison import run_quast
    from run_gene_recovery import detected_genes, score

    gates = {}

    def save_gates():
        write_json(out / "worker_gates.json", gates)

    expected = json.loads(Path(expected_path).read_text())["cells"]
    ref_hashes = json.loads(Path(ref_hash_path).read_text())

    # Work DB = phase-2 seeded DB with the sample/hit/result rows of the phase-2 gene-recovery run
    # removed, i.e. reference tables only (what phase-2 reference_only.db contained).
    work_db = tmp / "titration_ws11.db"
    con = sqlite3.connect(work_db)
    before = {t: con.execute(f"select count(*) from {t}").fetchone()[0]
              for t in ("samples", "alignment_hits", "classification_results", "evaluation_results")}
    for t in ("evaluation_results", "classification_results", "alignment_hits", "samples"):
        con.execute(f"delete from {t}")
    con.commit()
    con.execute("VACUUM")
    con.close()
    mine = {t: table_hash(work_db, t) for t in ref_hashes}
    gates["reference_tables_equal_phase2"] = {"pass": mine == ref_hashes, "rows_removed": before,
                                              "mine": mine, "phase2_titration_db": ref_hashes}
    save_gates()
    log("work DB prepared", json.dumps(gates["reference_tables_equal_phase2"]))

    runner = PipelineRunner(db=f"sqlite:///{work_db}")
    ref = settings.SAMPLES_DIR / "ecoli_O157H7_reference.fasta"
    genome_size = sum(r.length for r in parse_sequences(ref))
    truth = detected_genes(runner, "truth", ref, WORD_SIZE)
    gates["truth_gene_count_297"] = {"pass": len(truth["genes"]) == 297, "genes": len(truth["genes"]),
                                     "categories": len(truth["categories"])}
    save_gates()
    log("truth", json.dumps(gates["truth_gene_count_297"]))

    assemblers = {"unicycler": UnicyclerAssembler(mode="normal", threads=THREADS),
                  "flye": FlyeAssembler(threads=THREADS, meta_mode=False, genome_size=f"{genome_size / 1e6:.1f}m")}
    quast_bin = shutil.which("quast.py") or shutil.which("quast")
    rows = []
    cell_rows = {}
    for seed, cov in CELLS:
        cell = f"s{seed}_cov{cov:g}x"
        reads = tmp / "subsets" / f"seed{seed}" / f"cov{cov:g}x.fasta"
        log(f"=== cell {cell} ===")
        stats = compute_stats(reads) if reads.exists() else None
        for arm in ("reads", "unicycler", "flye"):
            row = {"dataset": "sakai_real", "coverage": cov, "seed": seed, "arm": arm, "word_size": WORD_SIZE,
                   "input_sha256": digest(reads) if reads.exists() else None,
                   "actual_coverage": stats.total_bases / genome_size if stats else None,
                   "reads": stats.total_reads if stats else None, "success": False, "started_at": utc()}
            asm_dir = tmp / "asm" / cell / arm
            try:
                if not reads.exists():
                    raise FileNotFoundError(f"subset missing: {reads}")
                fasta = reads
                if arm != "reads":
                    start = time.monotonic()
                    assembled = assemblers[arm].assemble(reads, asm_dir, f"sakai_{cell}_{arm}")
                    row.update(assembly_seconds=round(time.monotonic() - start, 2), contigs=assembled.contigs,
                               n50=assembled.n50, error=assembled.error_message)
                    if not assembled.success or not assembled.contig_path:
                        row["outcome"] = "observed_assembly_failure"
                        raise RuntimeError(assembled.error_message or "Assembly failed")
                    fasta = Path(assembled.contig_path)
                    qdir = tmp / "asm" / cell / f"{arm}_quast"
                    row["quast"] = run_quast(quast_bin, str(fasta), ref, qdir, THREADS)
                    if not row["quast"]:
                        raise RuntimeError("QUAST did not produce report.tsv")
                    keep = out / "cells" / cell / arm
                    keep.mkdir(parents=True, exist_ok=True)
                    for name in ("report.tsv", "report.txt"):
                        if (qdir / name).exists():
                            shutil.copyfile(qdir / name, keep / f"quast_{name}")
                found = detected_genes(runner, f"ti_{cell}_{arm}", fasta, WORD_SIZE)
                row.update(success=True, outcome="scored", **score(found, truth), detection_seconds=found["seconds"])
            except Exception:
                row.update(error=traceback.format_exc())
                row.setdefault("outcome", "execution_or_scoring_error")
                traceback.print_exc()
            # Small assembler logs only; contigs and intermediate files are deleted.
            if asm_dir.exists():
                keep = out / "cells" / cell / arm
                keep.mkdir(parents=True, exist_ok=True)
                for p in list(asm_dir.glob("*.log")) + [asm_dir / "assembly_info.txt"]:
                    if p.is_file() and p.stat().st_size < 3_000_000:
                        shutil.copyfile(p, keep / p.name)
                shutil.rmtree(asm_dir, ignore_errors=True)
            shutil.rmtree(tmp / "asm" / cell / f"{arm}_quast", ignore_errors=True)
            row["finished_at"] = utc()
            rows.append(row)
            cell_rows[(seed, cov, arm)] = row
            write_json(out / "results.json", rows)
            g = row.get("gene", {})
            log(f"{cell} {arm}: outcome={row['outcome'] if 'outcome' in row else '?'} recall={g.get('recall')} "
                f"precision={g.get('precision')} found={g.get('found')} contigs={row.get('contigs')} "
                f"asm_s={row.get('assembly_seconds')} det_s={row.get('detection_seconds')}")
        if (seed, cov) == (1, 8.0):
            val = {}
            for arm in ("reads", "unicycler", "flye"):
                r, e = cell_rows[(1, 8.0, arm)], expected[arm]
                ok = bool(r.get("success"))
                val[arm] = {
                    "gene_identical": ok and same_scores(r["gene"], e["gene"]),
                    "category_identical": ok and same_scores(r["category"], e["category"]),
                    "input_sha256_identical": r.get("input_sha256") == e["input_sha256"],
                    "contigs_identical": r.get("contigs") == e.get("contigs"),
                    "n50_identical": r.get("n50") == e.get("n50"),
                    "found_mine_vs_phase2": [r.get("gene", {}).get("found"), e["gene"]["found"]],
                    "recall_mine_vs_phase2": [r.get("gene", {}).get("recall"), e["gene"]["recall"]],
                    "precision_mine_vs_phase2": [r.get("gene", {}).get("precision"), e["gene"]["precision"]],
                }
            gates["seed1_8x_equals_phase2"] = {"pass": all(v["gene_identical"] and v["category_identical"] for v in val.values()),
                                               "per_arm": val}
            save_gates()
            log("gate seed1_8x_equals_phase2", json.dumps(gates["seed1_8x_equals_phase2"]))
    write_json(out / "results.json", rows)
    failed = [r for r in rows if not r["success"]]
    log(f"cells done: {len(rows)} rows, {len(failed)} not successful")


# ───────────────────────────── orchestrator ─────────────────────────────

def stream(cmd, logfile, env, cwd, timeout):
    """Run a command, tee its output to the kernel log and a file."""
    log("STREAM", json.dumps(list(map(str, cmd))))
    t0 = time.monotonic()
    with open(logfile, "w") as f:
        proc = subprocess.Popen(list(map(str, cmd)), cwd=cwd, env=env, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True, bufsize=1, start_new_session=True)

        def kill_group():
            log("TIMEOUT: killing the worker process group")
            try:
                os.killpg(proc.pid, signal.SIGKILL)
            except ProcessLookupError:
                pass

        timer = threading.Timer(max(60, timeout), kill_group)
        timer.start()
        try:
            for line in proc.stdout:
                f.write(line)
                f.flush()
                print(line, end="", flush=True)
        finally:
            timer.cancel()
        proc.wait()
    log(f"STREAM finished rc={proc.returncode} after {time.monotonic() - t0:.0f}s")
    return proc.returncode


def main():
    t_start = time.monotonic()
    OUT.mkdir(parents=True, exist_ok=True)
    tmp = pick_tmp()
    project, envp = tmp / "project", tmp / "toolenv"
    journal = {"started_at": utc(), "host": platform.platform(), "kernel_script": "biote-titration-crossing-check.py",
               "scratch": str(tmp), "cpu_count": os.cpu_count(), "gates": {}, "stages": {}, "status": "running"}
    try:
        journal["disk_free_gb"] = {str(p): round(shutil.disk_usage(p).free / 1e9, 1) for p in (WORK, tmp)}
        try:
            journal["meminfo"] = Path("/proc/meminfo").read_text().splitlines()[:2]
            journal["cpu_model"] = next(l for l in Path("/proc/cpuinfo").read_text().splitlines() if l.startswith("model name"))
        except Exception:
            pass
        write_json(OUT / "journal.json", journal)

        # 0. Start the 8 GB read download in the background (verified by size and MD5 below).
        reads_dir = tmp / "reads"
        reads_dir.mkdir(parents=True, exist_ok=True)
        reads = reads_dir / "DRR198813_1.fastq.gz"
        dl = {"error": None}

        def do_download():
            try:
                t0 = time.monotonic()
                download(ENA_URL, reads, ENA_BYTES)
                dl["seconds"] = round(time.monotonic() - t0, 1)
                log(f"download complete in {dl['seconds']} s")
            except Exception as exc:
                dl["error"] = repr(exc)
                log(f"DOWNLOAD FAILED {exc!r}")

        dl_thread = threading.Thread(target=do_download, daemon=True)
        dl_thread.start()

        # 1. Frozen phase-2 inputs, verified against the frozen input manifest.
        bundle, manifest_path = one("project_bundle.tar.gz.bin"), one("input_manifest.json")
        manifest = json.loads(manifest_path.read_text())
        if digest(bundle) != manifest["archive"]["sha256"]:
            raise RuntimeError("Project bundle checksum mismatch")
        safe_extract(bundle, project)
        for row in manifest["files"]:
            if digest(project / row["path"]) != row["sha256"]:
                raise RuntimeError(f"Project file checksum mismatch: {row['path']}")
        snapshot = tmp / "snapshot"
        safe_extract(one("reference_snapshot.tar.gz.bin"), snapshot)
        snap_manifest = next(snapshot.rglob("manifest.json"))
        if digest(snap_manifest) != manifest["reference_manifest_sha256"]:
            raise RuntimeError("Reference manifest checksum mismatch")
        snap = snap_manifest.parent
        for row in json.loads(snap_manifest.read_text())["files"]:
            if digest(snap / row["path"]) != row["sha256"]:
                raise RuntimeError(f"Reference checksum mismatch: {row['path']}")
        journal["checks"] = {"phase2_inputs": "project bundle, all project files and reference snapshot match the frozen manifests"}

        # 2. New inputs of this check, verified against their checksum lists.
        seeded = one("seeded_reference.db")
        crossing_dir = one("phase2_conda_explicit.txt").parent
        for d in (seeded.parent, crossing_dir):
            for line in (d / "SHA256SUMS").read_text().splitlines():
                sha, name = line.split()
                if digest(d / name) != sha:
                    raise RuntimeError(f"Input checksum mismatch: {d / name}")
        if digest(seeded) != SEEDED_DB_SHA:
            raise RuntimeError("seeded_reference.db is not the phase-2 seeded database")
        journal["checks"]["check_inputs"] = "all files in both SHA256SUMS lists match; seeded_reference.db = phase-2 seeded DB"

        # 3. References exactly as the phase-2 titration used them (see t5/t6 check, 6 Dec 2026).
        for rel in ("data/vfdb", "data/card", "data/results"):
            shutil.rmtree(project / rel, ignore_errors=True)
        for p in project.joinpath("data").glob("*.db*"):
            p.unlink()
        shutil.copytree(snap / "vfdb", project / "data/vfdb")
        shutil.copytree(snap / "card", project / "data/card")
        (project / "data/results").mkdir()
        nt = project / "data/vfdb/VFDB_setA_nt.fas"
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
        with (project / "config/settings.py").open("a") as f:
            f.write("\n# Same runtime override as the phase-2 titration worker.\nBLAST_NUM_THREADS = 4\nDIAMOND_NUM_THREADS = 4\n")
        shutil.copyfile(seeded, tmp / "titration_ws11.db")

        # 4. Tools: exact phase-2 conda builds (explicit spec); fallback = pinned versions of the five key packages.
        mm = tmp / "micromamba"
        archive = tmp / "micromamba.tar.bz2"
        urllib.request.urlretrieve("https://micro.mamba.pm/api/micromamba/linux-64/latest", archive)
        with tarfile.open(archive) as tar:
            mm.write_bytes(tar.extractfile("bin/micromamba").read())
        mm.chmod(0o755)
        journal["micromamba_sha256"] = digest(mm)
        os.environ["MAMBA_ROOT_PREFIX"] = str(tmp / "mamba")
        try:
            run([mm, "create", "-y", "-p", envp, "-f", crossing_dir / "phase2_conda_explicit.txt"], "install_tools.log")
            journal["tool_install"] = "explicit phase-2 spec (355 packages, identical builds)"
        except Exception as exc:
            log(f"EXPLICIT INSTALL FAILED ({exc!r}); falling back to pinned versions")
            shutil.rmtree(envp, ignore_errors=True)
            shutil.copyfile(OUT / "install_tools.log", OUT / "install_tools_explicit_FAILED.log")
            run([mm, "create", "-y", "-p", envp, "--override-channels", "--strict-channel-priority",
                 "-c", "conda-forge", "-c", "bioconda"] + FALLBACK_SPECS, "install_tools.log")
            journal["tool_install"] = "FALLBACK pinned versions: " + " ".join(FALLBACK_SPECS)
        envcmd = [mm, "run", "-p", envp]
        run(envcmd + [envp / "bin/python", "-m", "pip", "install", "-c", crossing_dir / "phase2_pip_constraints.txt",
                      "-r", project / "requirements.txt"], "install_python.log")
        run([mm, "list", "-p", envp, "--explicit"], "environment_explicit.log")
        run(envcmd + [envp / "bin/python", "-m", "pip", "freeze"], "pip_freeze.log")
        run(envcmd + [envp / "bin/python", "-c",
                      "import subprocess,sys; print(sys.version); cmds=[['blastn','-version'],['flye','--version'],['unicycler','--version'],['quast.py','--version']]; [(print(c,flush=True),subprocess.run(c,check=True)) for c in cmds]"],
            "tool_versions.log")
        journal["stages"]["tools_ready_at"] = utc()
        write_json(OUT / "journal.json", journal)

        # 5. Reads: wait for the download, verify size and MD5 (gate 1).
        dl_thread.join()
        if dl["error"]:
            raise RuntimeError(f"Read download failed: {dl['error']}")
        size, md5 = reads.stat().st_size, digest(reads, "md5")
        journal["gates"]["download_md5"] = {"pass": size == ENA_BYTES and md5 == ENA_MD5, "bytes": size, "md5": md5,
                                            "expected_bytes": ENA_BYTES, "expected_md5": ENA_MD5, "url": ENA_URL,
                                            "download_seconds": dl.get("seconds")}
        write_json(OUT / "journal.json", journal)
        if not journal["gates"]["download_md5"]["pass"]:
            raise RuntimeError(f"Read file MD5/size mismatch: {size} {md5}")

        # 6. Subsample seeds 1-3 in parallel (one draw per read, so seed-1 subsets equal the frozen ones).
        script_copy = tmp / "worker.py"
        shutil.copyfile(__file__, script_copy)
        wenv = {**os.environ, "PYTHONPATH": str(project), "PYTHONUNBUFFERED": "1", "OMP_NUM_THREADS": str(THREADS),
                "OPENBLAS_NUM_THREADS": str(THREADS), "MKL_NUM_THREADS": str(THREADS), "PHASE2_THREADS": str(THREADS),
                "NANOPORE_DB_URL": f"sqlite:///{tmp / 'titration_ws11.db'}"}
        base = envcmd + [envp / "bin/python", script_copy]
        t0 = time.monotonic()
        procs = []
        for seed in SEEDS:
            lf = open(OUT / f"subsample_seed{seed}.log", "w")
            procs.append((seed, lf, subprocess.Popen([str(x) for x in base + ["--worker", "subsample", "--seed", seed,
                          "--project", project, "--tmp", tmp, "--out", OUT]], cwd=project, env=wenv, stdout=lf,
                          stderr=subprocess.STDOUT)))
        for seed, lf, p in procs:
            rc = p.wait()
            lf.close()
            if rc:
                raise RuntimeError(f"subsample seed {seed} failed rc={rc}; see subsample_seed{seed}.log")
        journal["stages"]["subsample_seconds"] = round(time.monotonic() - t0, 1)
        subsets = {s: json.loads((OUT / f"subsets_seed{s}.json").read_text()) for s in SEEDS}
        write_json(OUT / "subset_sha256.json", {str(s): {c: (v and {k: v[k] for k in ("reads", "bases", "actual_coverage", "sha256")})
                                                     for c, v in subsets[s]["subsets"].items()} for s in SEEDS})
        gate2 = {}
        for c, frozen in FROZEN_SEED1_SHA.items():
            mine = (subsets[1]["subsets"].get(f"{c:g}") or {}).get("sha256")
            bundle_file = project / "data/titration/sakai_real/reads" / f"cov{c:g}x.fasta"
            gate2[f"cov{c:g}x"] = {"pass": mine == frozen, "regenerated": mine, "phase2_frozen": frozen,
                                   "bundle_file_sha256": digest(bundle_file) if bundle_file.exists() else None}
        journal["gates"]["seed1_subsets_equal_frozen"] = {"pass": all(v["pass"] for v in gate2.values()), "cells": gate2}
        journal["gates"]["subset_unreachable"] = [f"seed{s} cov{c}" for s in SEEDS for c, v in subsets[s]["subsets"].items() if v is None]
        write_json(OUT / "journal.json", journal)
        reads.unlink(missing_ok=True)  # 8 GB no longer needed; keeps the saved output small even if the session dies
        log("gate seed1_subsets_equal_frozen", json.dumps(journal["gates"]["seed1_subsets_equal_frozen"]))

        # 7. The cells.
        rc = stream(base + ["--worker", "cells", "--project", project, "--tmp", tmp, "--out", OUT,
                            "--expected", crossing_dir / "phase2_seed1_8x_expected.json",
                            "--ref-hashes", crossing_dir / "phase2_reference_table_hashes.json"],
                    OUT / "cells.log", wenv, project, 11.4 * 3600 - (time.monotonic() - t_start))
        wg = OUT / "worker_gates.json"
        if wg.exists():
            journal["gates"].update(json.loads(wg.read_text()))
        results = json.loads((OUT / "results.json").read_text()) if (OUT / "results.json").exists() else []
        journal["cells"] = {"rows": len(results), "expected_rows": len(CELLS) * 3,
                            "not_successful": [{"seed": r["seed"], "coverage": r["coverage"], "arm": r["arm"],
                                                "outcome": r.get("outcome")} for r in results if not r["success"]]}
        gate_fail = [k for k, v in journal["gates"].items() if isinstance(v, dict) and v.get("pass") is False]
        if rc or len(results) != len(CELLS) * 3:
            journal["status"] = "failed_worker"
        elif gate_fail:
            journal["status"] = "completed_gate_failure:" + ",".join(gate_fail)
        elif journal["cells"]["not_successful"]:
            journal["status"] = "completed_with_unsuccessful_cells"
        else:
            journal["status"] = "completed"
    except Exception as exc:
        journal["status"] = "failed"
        journal["error"] = repr(exc)
        journal["traceback"] = traceback.format_exc()
        traceback.print_exc()
    finally:
        journal["finished_at"] = utc()
        wg = OUT / "worker_gates.json"
        if wg.exists():
            journal["gates"].update(json.loads(wg.read_text()))
        write_json(OUT / "journal.json", journal)
        # Keep the output small: results, logs, QUAST reports, checksums only.
        shutil.rmtree(tmp, ignore_errors=True)
        shutil.rmtree(WORK / "scratch", ignore_errors=True)
        log("FINAL", json.dumps({"status": journal["status"], "gates": {k: (v.get("pass") if isinstance(v, dict) else v) for k, v in journal["gates"].items()}}))
    if journal["status"].startswith("failed"):
        raise SystemExit(1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--worker")
    ap.add_argument("--seed", type=int)
    ap.add_argument("--project", type=Path)
    ap.add_argument("--tmp", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--expected", type=Path)
    ap.add_argument("--ref-hashes", type=Path)
    args = ap.parse_args()
    if args.worker == "subsample":
        worker_subsample(args.project, args.tmp, args.out, args.seed)
    elif args.worker == "cells":
        worker_cells(args.project, args.tmp, args.out, args.expected, args.ref_hashes)
    elif args.worker:
        raise SystemExit(f"unknown worker {args.worker}")
    else:
        main()
