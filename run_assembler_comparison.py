#!/usr/bin/env python
"""Unicycler vs Flye on identical reads (to justify the assembler choice in the thesis).

Every tool gets the same filtered reads (>= ASSEMBLY_MIN_READ_LENGTH, via the shared
sequence_io filter) and the same thread count. Output goes to data/assemblies_compare/,
separate from data/assemblies, and a summary.json is rewritten after every run so a
crash or sleep loses nothing already finished.

Phase 1: assemble + time.  Phase 2 (when --quast is given): score each assembly
against its reference with QUAST.

Usage:
    python run_assembler_comparison.py --threads 8
    python run_assembler_comparison.py --only test5_mrsa_real_sra
    python run_assembler_comparison.py --score-only --quast /path/to/quast
"""

from __future__ import annotations

import argparse
import json
import subprocess
import time
from pathlib import Path

from config import settings
from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler

SAMPLES_DIR = settings.DATA_DIR / "samples"
OUT_DIR = settings.DATA_DIR / "assemblies_compare"
SUMMARY = OUT_DIR / "summary.json"

# Smallest first so failures show up early. genome_size is the real genome size of the
# organism (E. coli O157:H7 ~5.5 Mb, MRSA ~2.9 Mb); meta only for the mixed sample.
# Note: test3's file is Badread-simulated (not real SRA), test5/test6 are real SRA
# subsamples of only 5,000 reads each.
SAMPLES = {
    "test5_mrsa_real_sra": dict(reads="mrsa_nanopore_sra.fasta",
                                ref="mrsa_reference.fasta", genome_size="2.9m", meta=False),
    "test6_metagenomic_real_sra": dict(reads="metagenomic_nanopore_sra.fasta",
                                       ref=None, genome_size="5m", meta=True),
    "test2_simulated_ecoli": dict(reads="ecoli_O157H7_simulated.fasta",
                                  ref="ecoli_O157H7_reference.fasta", genome_size="5.5m", meta=False),
    "test3_badread_ecoli": dict(reads="ecoli_O157H7_real_sra.fasta",
                                ref="ecoli_O157H7_reference.fasta", genome_size="5.5m", meta=False),
}


def _save(results: list[dict]) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    SUMMARY.write_text(json.dumps(results, indent=2), encoding="utf-8")


def assemble_all(only: list[str] | None, threads: int) -> list[dict]:
    results: list[dict] = []
    for name, cfg in SAMPLES.items():
        if only and name not in only:
            continue
        reads = SAMPLES_DIR / cfg["reads"]
        tools = {
            "unicycler": UnicyclerAssembler(mode="normal", threads=threads),
            "flye": FlyeAssembler(threads=threads, meta_mode=cfg["meta"],
                                  genome_size=cfg["genome_size"]),
        }
        for tool, assembler in tools.items():
            out = OUT_DIR / name / tool
            print(f"[{time.strftime('%H:%M:%S')}] {name} / {tool} ...", flush=True)
            start = time.monotonic()
            r = assembler.assemble(input_fasta=reads, output_dir=out, sample_name=name)
            seconds = round(time.monotonic() - start, 1)
            results.append({
                "sample": name, "tool": tool, "success": r.success, "seconds": seconds,
                "contigs": r.contigs, "n50": r.n50, "total_bases": r.total_bases,
                "contig_lengths": list(r.contig_lengths or []),
                "contig_path": str(r.contig_path) if r.contig_path else None,
                "error": r.error_message,
                "params": {"threads": threads,
                           "min_read_length": settings.ASSEMBLY_MIN_READ_LENGTH,
                           "meta": cfg["meta"] if tool == "flye" else None,
                           "genome_size": cfg["genome_size"] if tool == "flye" else None,
                           "mode": "normal" if tool == "unicycler" else None},
            })
            print(f"    success={r.success} contigs={r.contigs} n50={r.n50} time={seconds}s "
                  f"{r.error_message}", flush=True)
            _save(results)
    return results


def run_quast(quast: str, contigs: str, ref: Path | None, out: Path, threads: int) -> dict:
    cmd = [quast, "-o", str(out), "-t", str(threads), "--min-contig", "500", "--silent"]
    if ref:
        cmd += ["-r", str(ref)]
    subprocess.run(cmd + [contigs], check=False, capture_output=True, text=True)
    report = out / "report.tsv"
    if not report.exists():
        return {}
    rows = [line.split("\t") for line in report.read_text(encoding="utf-8").splitlines()]
    return {r[0]: r[1] for r in rows if len(r) > 1}


def score_all(results: list[dict], quast: str, threads: int) -> None:
    for r in results:
        if not r["success"] or not r["contig_path"]:
            continue
        ref_name = SAMPLES[r["sample"]]["ref"]
        ref = SAMPLES_DIR / ref_name if ref_name else None
        out = OUT_DIR / r["sample"] / r["tool"] / "quast"
        print(f"QUAST {r['sample']} / {r['tool']}", flush=True)
        r["quast"] = run_quast(quast, r["contig_path"], ref, out, threads)
        _save(results)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--only", nargs="*", help="sample keys to run (default: all)")
    ap.add_argument("--quast", help="path to the quast executable; enables scoring")
    ap.add_argument("--score-only", action="store_true",
                    help="skip assembly, score the existing summary.json")
    args = ap.parse_args()

    if args.score_only:
        results = json.loads(SUMMARY.read_text(encoding="utf-8"))
    else:
        results = assemble_all(args.only, args.threads)
    if args.quast:
        score_all(results, args.quast, args.threads)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
