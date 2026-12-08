"""T5/T6 settings check with the exact phase-2 code and frozen references.

The pipeline runs exactly as in the 30 Oct 2026 baseline (word size 7, stop after
classify), except that the assembly step returns an existing assembly from the
phase-2 assembler comparison instead of assembling:
  - validate_t6_unicycler: Unicycler T6 assembly, identical to the baseline one; must
    reproduce the baseline T6 classification (proves the harness).
  - t5_flye_isolate: Flye isolate mode, 2.9 Mb, 1,000 bp read filter.
  - t6_flye_meta:    Flye --meta, 5 Mb, 1,000 bp read filter.
Usage: python run_check.py <dir with the three assemblies> <out dir> [case ...]
Run from the project root with NANOPORE_DB_URL pointing at a copy of the seeded DB.
"""
import json
import sys
import time
from pathlib import Path

from config import settings
from nanopore_pipeline.assembly.flye_wrapper import AssemblyResult, FlyeAssembler
from nanopore_pipeline.assembly.unicycler_wrapper import UnicyclerAssembler, UnicyclerResult
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
from nanopore_pipeline.pipeline_runner import PipelineRunner
from nanopore_pipeline.utils.sequence_io import compute_stats

ASM = Path(sys.argv[1])
OUT = Path(sys.argv[2])
S = settings.SAMPLES_DIR
CASES = {
    "validate_t6_unicycler": (S / "metagenomic_nanopore_sra.fasta", "unicycler", ASM / "t6_unicycler.fasta"),
    "t5_flye_isolate": (S / "mrsa_nanopore_sra.fasta", "flye", ASM / "t5_flye_isolate.fasta"),
    "t6_flye_meta": (S / "metagenomic_nanopore_sra.fasta", "flye", ASM / "t6_flye_meta.fasta"),
}


def existing(contigs: Path, cls):
    stats = compute_stats(contigs)
    return lambda self, input_fasta, output_dir, sample_name: cls(
        success=True, contig_path=contigs, contigs=stats.total_reads, n50=stats.n50,
        total_bases=stats.total_bases, mean_contig_length=stats.mean_read_length,
        contig_lengths=list(stats.read_lengths))


runner = PipelineRunner()
summary = {}
for name in sys.argv[3:] or CASES:
    reads, assembler, contigs = CASES[name]
    UnicyclerAssembler.assemble = existing(contigs, UnicyclerResult)
    FlyeAssembler.assemble = existing(contigs, AssemblyResult)
    t0 = time.monotonic()
    result = runner.run(PipelineConfig(sample_name=name, fasta_path=reads, description=name,
                                       assembler=assembler, word_size=7, stop_after=Stage.CLASSIFY))
    c = runner.classifier.classify_sample(result.sample_id)
    record = {"label": name, "contigs": str(contigs), **c.as_dict()}
    (OUT / f"{name}_classification.json").write_text(json.dumps(record, indent=1, default=str))
    summary[name] = {"seconds": round(time.monotonic() - t0), "vf_hits": result.vf_hits,
                     "amr_hits": result.amr_hits, "unique_genes": result.total_unique_genes}
    print(name, summary[name], flush=True)
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
