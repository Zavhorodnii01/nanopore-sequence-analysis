"""Run the gene search (no assembly) on one FASTA and store it as a sample.

Used to create ``data/thesis_runs/background_genomes_ws11.db``: the Kaggle run
kept only summaries for the four non-pathogenic genomes of the thesis, so their
gene matches were produced again with the same references and settings.

The search uses whatever references ``config/settings.py`` points to, so run it
from a copy of the project whose ``data/vfdb`` and ``data/card`` hold the
30 October 2026 snapshot (``biote/data/phase2/2026-10-30/reference_snapshot``),
with a database seeded from them::

    NANOPORE_DB_URL=sqlite:////abs/path/db.sqlite \\
        python scripts/search_genomes.py NAME /path/genome.fasta 11 "label"

Prints one JSON line with hit counts, distinct genes, categories, classes and
the composite score, for comparison with the thesis table.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from config import settings  # noqa: E402
from nanopore_pipeline.alignment.wrapper import AlignmentWrapper  # noqa: E402
from nanopore_pipeline.db.session import Database  # noqa: E402
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage  # noqa: E402
from nanopore_pipeline.pipeline_runner import PipelineRunner  # noqa: E402


def main() -> int:
    if len(sys.argv) != 5:
        print(__doc__)
        return 2
    name, fasta, word, label = sys.argv[1], Path(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    aligner = AlignmentWrapper(Database(settings.DATABASE_URL))
    aligner.ensure_blast_db(Path(str(settings.VFDB_FASTA) + ".blastdb"))
    aligner.ensure_blast_db(Path(str(settings.CARD_FASTA) + ".blastdb"))
    runner = PipelineRunner()
    result = runner.run(PipelineConfig(sample_name=name, fasta_path=fasta, description=label,
                                       assembler="none", word_size=word,
                                       stop_after=Stage.CLASSIFY))
    profile = runner.classifier.classify_sample(result.sample_id, persist=False).as_dict()
    print(json.dumps({
        "sample": name, "vf_hits": result.vf_hits, "amr_hits": result.amr_hits,
        "distinct_genes": result.total_unique_genes,
        "vf_categories": len(profile.get("virulence_categories", [])),
        "drug_classes": len(profile.get("drug_classes", {})),
        "score": profile["risk_score"], "level": profile["risk_level"]}))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
