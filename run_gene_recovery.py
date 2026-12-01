#!/usr/bin/env python
"""Gene recovery: does assembling the reads change which VFDB/CARD genes are found?

For each sample the SAME pipeline settings are applied to four inputs:
  truth      the reference genome (what a perfect assembly would yield)
  reads      the raw reads, no assembly
  unicycler  the Unicycler contigs from run_assembler_comparison.py
  flye       the Flye contigs from run_assembler_comparison.py
and each arm's detected genes are compared with the truth set. Presence only (gene id),
not abundance: abundance is not comparable between reads and contigs (see input_kind).

Runs on a fresh COPY of the project database, so the real DB is never modified and
reruns never duplicate hits. Stops after classification, so no report files are written.

Usage:  python run_gene_recovery.py [--only test5_mrsa_real_sra ...]
"""

from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

from config import settings
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
from nanopore_pipeline.pipeline_runner import PipelineRunner

ASSEMBLY_SUMMARY = settings.DATA_DIR / "assemblies_compare" / "summary.json"
OUT_DIR = settings.DATA_DIR / "gene_recovery"
SOURCE_DB = settings.DATA_DIR / "nanopore_pipeline.db"
SAMPLES = settings.DATA_DIR / "samples"

# sample key (same as run_assembler_comparison.py) -> reads file, truth reference
CASES = {
    "test5_mrsa_real_sra": ("mrsa_nanopore_sra.fasta", "mrsa_reference.fasta"),
    "test2_simulated_ecoli": ("ecoli_O157H7_simulated.fasta", "ecoli_O157H7_reference.fasta"),
    "test3_badread_ecoli": ("ecoli_O157H7_real_sra.fasta", "ecoli_O157H7_reference.fasta"),
}


def detected_genes(runner: PipelineRunner, name: str, fasta: Path, word_size: int) -> dict:
    """Run the pipeline (no assembly, no report) and return the genes it detected."""
    cfg = PipelineConfig(sample_name=name, fasta_path=fasta, assembler="none",
                         stop_after=Stage.CLASSIFY, word_size=word_size)
    start = time.monotonic()
    result = runner.run(cfg)
    genes = runner.classifier.classify_sample(result.sample_id).genes
    return {
        "genes": sorted({(g.source, g.gene_id) for g in genes}),
        "categories": sorted({(g.source, g.category) for g in genes}),
        "gene_names": {f"{g.source}|{g.gene_id}": g.gene_name for g in genes},
        "seconds": round(time.monotonic() - start, 1),
    }


def score(arm: dict, truth: dict) -> dict:
    """Recall/precision of an arm's gene and category sets against the truth."""
    out = {}
    for label, key in (("gene", "genes"), ("category", "categories")):
        t, a = {tuple(x) for x in truth[key]}, {tuple(x) for x in arm[key]}
        hit = t & a
        out[label] = {
            "truth": len(t), "found": len(a), "true_pos": len(hit),
            "recall": round(len(hit) / len(t), 4) if t else None,
            "precision": round(len(hit) / len(a), 4) if a else None,
            "missed": sorted(map(list, t - a)), "extra": sorted(map(list, a - t)),
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", nargs="*", help="sample keys to run (default: all)")
    ap.add_argument("--word-size", type=int, default=settings.BLAST_WORD_SIZE,
                    help="BLAST word_size, identical for every arm (7 is slow, 11 is ~100x faster)")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    work_db = OUT_DIR / f"gene_recovery_ws{args.word_size}.db"
    shutil.copyfile(SOURCE_DB, work_db)          # fresh copy every run
    results_file = OUT_DIR / f"results_ws{args.word_size}.json"
    runner = PipelineRunner(db=f"sqlite:///{work_db}")

    assemblies = {(r["sample"], r["tool"]): r["contig_path"]
                  for r in json.loads(ASSEMBLY_SUMMARY.read_text(encoding="utf-8"))
                  if r["success"] and r["contig_path"]}

    truth_cache: dict[str, dict] = {}
    results = []
    for key, (reads_file, ref_file) in CASES.items():
        if args.only and key not in args.only:
            continue
        if ref_file not in truth_cache:
            print(f"[{time.strftime('%H:%M:%S')}] truth: {ref_file}", flush=True)
            truth_cache[ref_file] = detected_genes(runner, f"gr_truth_{Path(ref_file).stem}",
                                                   SAMPLES / ref_file, args.word_size)
            t = truth_cache[ref_file]
            print(f"    truth genes={len(t['genes'])} categories={len(t['categories'])}",
                  flush=True)
        truth = truth_cache[ref_file]

        arms = {"reads": SAMPLES / reads_file}
        for tool in ("unicycler", "flye"):
            if (key, tool) in assemblies:
                arms[tool] = Path(assemblies[(key, tool)])
        for arm, fasta in arms.items():
            print(f"[{time.strftime('%H:%M:%S')}] {key} / {arm}", flush=True)
            found = detected_genes(runner, f"gr_{key}_{arm}", fasta, args.word_size)
            s = score(found, truth)
            results.append({"sample": key, "arm": arm, "input": str(fasta), "word_size": args.word_size,
                            "seconds": found["seconds"], **s})
            g = s["gene"]
            print(f"    genes found={g['found']} recall={g['recall']} "
                  f"precision={g['precision']} extra={len(g['extra'])}", flush=True)
            results_file.write_text(json.dumps(results, indent=2),
                                                  encoding="utf-8")
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
