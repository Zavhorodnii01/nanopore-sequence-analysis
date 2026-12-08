#!/usr/bin/env python
"""Coverage titration: where does assembly start (or stop) helping gene detection?

One read set is subsampled to several coverages (nested, seeded, reads >= ASSEMBLY_MIN_READ_LENGTH).
At every coverage three arms are run on the SAME reads and scored against the truth:
  reads      raw reads straight into the pipeline (no assembly)
  unicycler  Unicycler contigs (long-read mode)
  flye       Flye contigs (isolate mode, no --meta)
Assemblies are scored with QUAST against the reference; every arm's detected VFDB/CARD genes
are scored against the genes the pipeline finds on the reference genome (presence, not abundance).

Resumable: finished cells are kept in results.json and skipped on rerun. Only one process may
write results.json at a time.

Usage:
    python run_titration.py --dataset sakai_real --quast /path/to/quast.py
    python run_titration.py --dataset ecoli_sim30x --coverages 3 5 8 12 20 --quast ...
"""

from __future__ import annotations

import argparse
import json
import shutil
import time
from pathlib import Path

from config import settings
from nanopore_pipeline.assembly.flye_wrapper import FlyeAssembler
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler
from nanopore_pipeline.pipeline_runner import PipelineRunner
from nanopore_pipeline.utils.sequence_io import parse_sequences, subsample_to_coverages
from run_assembler_comparison import run_quast
from run_gene_recovery import SOURCE_DB, detected_genes, score

SAMPLES = settings.DATA_DIR / "samples"
OUT_ROOT = settings.DATA_DIR / "titration"
REFERENCE = SAMPLES / "ecoli_O157H7_reference.fasta"

DATASETS = {
    # Real MinION reads of the reference strain itself (ENA DRR198813, PRJDB9013).
    "sakai_real": settings.DATA_DIR / "downloads" / "DRR198813" / "DRR198813_1.fastq.gz",
    # Badread-simulated reads (mislabelled "real SRA" in the project); 30x only.
    "ecoli_sim30x": SAMPLES / "ecoli_O157H7_real_sra.fasta",
}
QUAST_KEYS = ["# contigs", "Largest contig", "N50", "NGA50", "Genome fraction (%)",
              "# misassemblies", "# mismatches per 100 kbp", "# indels per 100 kbp"]


def _cell(done: list[dict], cov: float, arm: str, seed: int) -> dict | None:
    return next((r for r in done if r["coverage"] == cov and r["arm"] == arm
                 and r["seed"] == seed), None)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--dataset", required=True, choices=DATASETS)
    ap.add_argument("--coverages", type=float, nargs="*", default=[3, 5, 8, 12, 20, 30])
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--word-size", type=int, default=11)
    ap.add_argument("--quast", required=True, help="path to the quast executable")
    args = ap.parse_args()

    out = OUT_ROOT / args.dataset
    out.mkdir(parents=True, exist_ok=True)
    results_file = out / "results.json"
    done = json.loads(results_file.read_text()) if results_file.exists() else []

    genome_size = sum(r.length for r in parse_sequences(REFERENCE))
    print(f"[{time.strftime('%H:%M:%S')}] subsampling {DATASETS[args.dataset].name} "
          f"(genome {genome_size/1e6:.2f} Mb)", flush=True)
    subsets = subsample_to_coverages(
        DATASETS[args.dataset], genome_size, args.coverages, out / "reads",
        min_length=settings.ASSEMBLY_MIN_READ_LENGTH, seed=args.seed)

    work_db = out / f"titration_ws{args.word_size}.db"
    shutil.copyfile(SOURCE_DB, work_db)                 # fresh copy, real DB untouched
    runner = PipelineRunner(db=f"sqlite:///{work_db}")
    truth = detected_genes(runner, f"ti_{args.dataset}_truth", REFERENCE, args.word_size)
    print(f"    truth genes={len(truth['genes'])}", flush=True)

    assemblers = {
        "unicycler": UnicyclerAssembler(mode="normal", threads=args.threads),
        "flye": FlyeAssembler(threads=args.threads, meta_mode=False,
                              genome_size=f"{genome_size / 1e6:.1f}m"),
    }

    for cov in sorted(args.coverages):
        subset = subsets.get(cov)
        if subset is None:
            continue
        reads = Path(subset["path"])
        for arm in ("reads", "unicycler", "flye"):
            if _cell(done, cov, arm, args.seed):
                continue
            tag = f"ti_{args.dataset}_{cov:g}x_s{args.seed}_{arm}"
            print(f"[{time.strftime('%H:%M:%S')}] {cov:g}x / {arm}", flush=True)
            row = {"dataset": args.dataset, "coverage": cov, "seed": args.seed, "arm": arm,
                   "actual_coverage": subset["actual_coverage"], "reads": subset["reads"],
                   "word_size": args.word_size, "success": False, "error": ""}
            try:
                fasta = reads
                if arm != "reads":
                    start = time.monotonic()
                    r = assemblers[arm].assemble(reads, out / f"cov{cov:g}x" / arm, tag)
                    row.update(assembly_seconds=round(time.monotonic() - start, 1),
                               success=r.success, contigs=r.contigs, n50=r.n50,
                               error=r.error_message)
                    if not r.success or not r.contig_path:
                        done.append(row)
                        results_file.write_text(json.dumps(done, indent=2))
                        print(f"    assembly failed: {r.error_message}", flush=True)
                        continue
                    fasta = Path(r.contig_path)
                    q = run_quast(args.quast, str(fasta), REFERENCE,
                                  out / f"cov{cov:g}x" / arm / "quast", args.threads)
                    row["quast"] = {k: q.get(k) for k in QUAST_KEYS}
                else:
                    row["success"] = True
                found = detected_genes(runner, tag, fasta, args.word_size)
                row.update(gene=score(found, truth)["gene"],
                           category=score(found, truth)["category"])
                g = row["gene"]
                print(f"    recall={g['recall']} precision={g['precision']} "
                      f"found={g['found']} quast={row.get('quast', {}).get('Genome fraction (%)')}",
                      flush=True)
            except Exception as exc:                       # keep going, record the failure
                row.update(success=False, error=f"{type(exc).__name__}: {exc}")
                print(f"    ERROR {row['error']}", flush=True)
            done.append(row)
            results_file.write_text(json.dumps(done, indent=2))
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
