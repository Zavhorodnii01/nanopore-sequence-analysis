"""
Import already-computed pipeline results from archived run databases.

The evaluation runs for the thesis were executed months ago and their outputs
live in SQLite databases written by this same pipeline (identical schema). This
script copies samples, alignment hits, classification results and ground-truth
evaluation rows out of those archives and into the application database, so the
web application can display results without re-running BLAST.

Why copy the databases rather than the ``*_classification.json`` reports:
``GET /api/samples/{id}/classification`` recomputes the category profile and the
composite score from ``alignment_hits`` plus the sample's read statistics on
every request (see ``nanopore_pipeline/api/routes.py``). The JSON reports carry
neither the hits nor the read statistics, so a sample imported from JSON alone
would list in the sidebar but render an empty profile. The archived databases
carry the retained hits, which is what the application actually reads.

No value is invented. Every column is copied from the source row; where a
source value is absent it stays NULL. The only fields this script writes itself
are ``Sample.description`` (a human-readable provenance line) and the
``archive_import`` key added to ``Sample.provenance``.

Reference foreign keys are **not** copied. ``alignment_hits.reference_id`` and
``amr_reference_id`` are row ids of the source database's reference tables and
are meaningless in another database. Each hit is re-resolved against the
freshly seeded reference tables through the BLAST subject id, falling back to
the stable accession. Unresolved hits are counted and reported.

Usage
-----
Seed the reference tables first, then import the thesis datasets (``--all`` adds every experiment run)::

    python -m nanopore_pipeline.db.seed_references --reset
    python scripts/import_archive_results.py --thesis

Preview without writing::

    python scripts/import_archive_results.py --thesis --dry-run

Import a single archive database by hand::

    python scripts/import_archive_results.py \\
        --source /path/to/run.db --run-label "my run" --run-date 2026-10-30 \\
        --prefix "myrun_" --exclude test1_perfect_reference

Re-running is safe: a sample whose name is already present is skipped unless
``--replace`` is given, which deletes that sample's rows first.

Source databases are opened read-only (SQLite ``mode=ro``); nothing is ever
written back to the archive.
"""

from __future__ import annotations

import argparse
import json
import sqlite3
import sys
from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from config import settings  # noqa: E402
from nanopore_pipeline.db.session import Database  # noqa: E402
from nanopore_pipeline.models.database import (  # noqa: E402
    AlignmentHit, AMREntry, ClassificationResult, EvaluationResult, Sample,
    VirulenceFactorEntry,
)

# The retired project folder holding the archived runs. Read-only.
ARCHIVE_ROOT = Path.home() / "PycharmProjects" / "biote"

SAMPLE_COLUMNS = [
    "sample_name", "description", "file_path", "total_reads", "total_bases",
    "mean_read_length", "n50", "mean_gc_content", "source_format",
    "mean_quality", "provenance", "created_at", "assembly_performed",
    "assembly_path", "assembly_contigs", "assembly_n50",
    "assembly_total_bases", "assembly_mean_contig_length", "assembly_status",
]

HIT_COLUMNS = [
    "query_id", "hit_type", "subject_id", "subject_accession",
    "percent_identity", "alignment_length", "mismatches", "gap_opens",
    "query_start", "query_end", "subject_start", "subject_end", "evalue",
    "bitscore", "query_length", "subject_length", "query_coverage",
    "subject_coverage",
]

CLASSIFICATION_COLUMNS = [
    "category", "gene_count", "total_hits", "mean_identity",
    "mean_gene_coverage", "read_count", "rpk", "rpkm", "reads_per_kb_per_gb",
    "risk_level", "created_at",
]

EVALUATION_COLUMNS = [
    "category", "expected_count", "found_count", "recall", "missed_genes",
    "found_genes", "failure_reason", "created_at",
]


@dataclass
class ArchiveRun:
    """One archived run database and how its samples should be imported."""

    key: str
    db: Path                      # relative to ARCHIVE_ROOT
    run_label: str                # human-readable run identity
    run_date: str                 # ISO date of the run
    prefix: str = ""              # prepended to every imported sample name
    include: list[str] = field(default_factory=list)   # empty -> all
    exclude: list[str] = field(default_factory=list)
    note: str = ""
    rename: dict[str, str] = field(default_factory=dict)  # source -> app name
    thresholds: dict | None = None   # filters the stored hits passed, if known


# The archived runs worth loading, in the order they are imported.
#
# Provenance notes:
#  * The baseline T1-T6 come from the pipeline database of the 6 December 2026
#    local re-run. Its classification rows are dated 2026-12-06 and match the
#    `*_classification.json` files in data/results/ of the archive row for row.
#    This is NOT the 30 October 2026 Kaggle run the thesis tables cite; the two
#    differ slightly (for example the Kaggle T1 report lists 297 genes against
#    289 here). The Kaggle baseline samples cannot be loaded at all, because the
#    Kaggle outputs for them survive only as classification JSON, which carries
#    no alignment hits.
#  * The Kaggle titration, gene-recovery and abricate-check databases DO carry
#    hits and are the 30-31 October 2026 four-core run that the thesis cites.
ARCHIVE_RUNS: list[ArchiveRun] = [
    ArchiveRun(
        key="baseline",
        db=Path("data/nanopore_pipeline.db"),
        run_label="local baseline re-run (8 threads), NOT the thesis run",
        run_date="2026-12-06",
        include=[
            "test1_perfect_reference", "test2_simulated_nanopore",
            "test3_real_sra", "test4_mrsa_reference", "test5_mrsa_nanopore",
            "test6_metagenomic",
        ],
        note=("Baseline datasets T1-T6. Names are kept unprefixed so the saved "
              "HTML reports and assembly-decision files in data/results/ "
              "resolve. Numbers are the 6 Dec 2026 local re-run, not the "
              "30 Oct 2026 Kaggle run cited by the thesis tables."),
    ),
    ArchiveRun(
        key="titr-kaggle-sakai",
        db=Path("data/phase2/2026-10-30/remote/results/data/titration_phase2/"
                "sakai_real/titration_ws11.db"),
        run_label="Kaggle phase-2 coverage titration, sakai_real (4 cores)",
        run_date="2026-10-31",
        prefix="k-titr-sakai_",
        note="Coverage titration on real E. coli Sakai reads, word size 11.",
    ),
    ArchiveRun(
        key="titr-kaggle-ecoli",
        db=Path("data/phase2/2026-10-30/remote/results/data/titration_phase2/"
                "ecoli_sim30x/titration_ws11.db"),
        run_label="Kaggle phase-2 coverage titration, ecoli_sim30x (4 cores)",
        run_date="2026-10-31",
        prefix="k-titr-ecolisim_",
        note=("Coverage titration on simulated 30x E. coli reads, word size 11. "
              "This arm is incomplete in the archive: it stops at 5x."),
    ),
    ArchiveRun(
        key="recov-kaggle",
        db=Path("data/phase2/2026-10-30/remote/results/data/gene_recovery/"
                "gene_recovery_ws11.db"),
        run_label="Kaggle phase-2 gene recovery (4 cores)",
        run_date="2026-10-31",
        prefix="k-recov_",
        note="Gene-recovery benchmark: truth references against reads and assemblies.",
    ),
    ArchiveRun(
        key="abr-kaggle",
        db=Path("data/phase2/2026-10-30/remote/results/data/"
                "abricate_check_phase2/abricate_check.db"),
        run_label="Kaggle phase-2 ABRicate agreement check (4 cores)",
        run_date="2026-10-31",
        prefix="k-abr_",
        note="Inputs of the ABRicate cross-tool agreement comparison.",
    ),
    ArchiveRun(
        key="titr-local-sakai",
        db=Path("data/titration/sakai_real/titration_ws11.db"),
        run_label="local coverage titration, sakai_real",
        run_date="2026-10-16",
        prefix="l-titr-sakai_",
        # ids 1-8 of this database are copies of the baseline samples.
        exclude=[
            "mrsa_f18_fixed", "f1_check", "test1_perfect_reference",
            "test2_simulated_nanopore", "test3_real_sra",
            "test4_mrsa_reference", "test5_mrsa_nanopore", "test6_metagenomic",
        ],
        note=("Local re-run of the coverage titration (word size 11). The "
              "baseline samples carried in the same database are excluded as "
              "duplicates of the T1-T6 rows."),
    ),
    ArchiveRun(
        key="titr-local-ecoli",
        db=Path("data/titration/ecoli_sim30x/titration_ws11.db"),
        run_label="local coverage titration, ecoli_sim30x",
        run_date="2026-10-16",
        prefix="l-titr-ecolisim_",
        exclude=[
            "mrsa_f18_fixed", "f1_check", "test1_perfect_reference",
            "test2_simulated_nanopore", "test3_real_sra",
            "test4_mrsa_reference", "test5_mrsa_nanopore", "test6_metagenomic",
        ],
        note=("Local re-run of the simulated-reads titration (word size 11). "
              "Incomplete in the archive: it stops at 5x."),
    ),
]


def as_datetime(value):
    """Convert a raw sqlite3 timestamp string into a datetime.

    The archives are read through the plain ``sqlite3`` driver, which returns
    ``created_at`` as text, while SQLAlchemy's DateTime column requires a
    ``datetime``. An unparseable or absent value becomes NULL rather than a
    guessed timestamp.
    """
    if value is None or isinstance(value, datetime):
        return value
    if isinstance(value, str):
        try:
            return datetime.fromisoformat(value)
        except ValueError:
            for fmt in ("%Y-%m-%d %H:%M:%S.%f", "%Y-%m-%d %H:%M:%S"):
                try:
                    return datetime.strptime(value, fmt)
                except ValueError:
                    continue
    return None


def open_readonly(path: Path) -> sqlite3.Connection:
    """Open an archive database read-only so the archive is never modified."""
    if not path.exists():
        raise FileNotFoundError(path)
    conn = sqlite3.connect(f"file:{path}?mode=ro", uri=True)
    conn.row_factory = sqlite3.Row
    return conn


def build_reference_index(session) -> dict[str, dict[str, int]]:
    """Map reference identifiers to the target database's row ids.

    Hits are re-resolved through these rather than through the archive's own
    foreign keys, which belong to a different database.
    """
    vf_by_seq: dict[str, int] = {}
    vf_by_acc: dict[str, int] = {}
    for row_id, seq_id, vfdb_id in session.query(
            VirulenceFactorEntry.id, VirulenceFactorEntry.sequence_id,
            VirulenceFactorEntry.vfdb_id).all():
        if seq_id:
            vf_by_seq.setdefault(seq_id, row_id)
        if vfdb_id:
            vf_by_acc.setdefault(vfdb_id, row_id)

    amr_by_seq: dict[str, int] = {}
    amr_by_acc: dict[str, int] = {}
    for row_id, seq_id, aro in session.query(
            AMREntry.id, AMREntry.sequence_id, AMREntry.aro_accession).all():
        if seq_id:
            amr_by_seq.setdefault(seq_id, row_id)
        if aro:
            amr_by_acc.setdefault(aro, row_id)

    return {"vf_seq": vf_by_seq, "vf_acc": vf_by_acc,
            "amr_seq": amr_by_seq, "amr_acc": amr_by_acc}


def resolve_reference(hit: sqlite3.Row, index: dict) -> tuple[int | None, int | None]:
    """Return (reference_id, amr_reference_id) in the target database."""
    subject_id = hit["subject_id"]
    accession = hit["subject_accession"]
    if hit["hit_type"] == "VF":
        found = index["vf_seq"].get(subject_id)
        if found is None and accession:
            found = index["vf_acc"].get(accession)
        return found, None
    found = index["amr_seq"].get(subject_id)
    if found is None and accession:
        found = index["amr_acc"].get(accession)
    return None, found


# The runs whose numbers the thesis reports, one app entry per input type,
# named by what was searched (complete genome, raw reads, Unicycler or Flye).
# Each entry reproduces its thesis table row exactly; see scripts/README.md.
REPO_DATA = Path(__file__).resolve().parent.parent / "data"
THESIS_MANIFEST: list[ArchiveRun] = [
    ArchiveRun(
        key="thesis-kaggle-main",
        db=Path("data/phase2/2026-10-30/remote/results/data/gene_recovery/"
                "gene_recovery_ws11.db"),
        run_label="Kaggle main evaluation (VFDB 4,891 / CARD 6,059, word size 11)",
        run_date="2026-10-31",
        include=["gr_truth_ecoli_O157H7_reference", "gr_truth_mrsa_reference",
                 "gr_test2_simulated_ecoli_unicycler", "gr_test2_simulated_ecoli_flye",
                 "gr_test3_badread_ecoli_unicycler", "gr_test3_badread_ecoli_flye",
                 "gr_test5_mrsa_real_sra_reads"],
        rename={"gr_truth_ecoli_O157H7_reference": "T1_Ecoli_Sakai_complete_genome",
                "gr_truth_mrsa_reference": "T4_MRSA252_complete_genome",
                "gr_test2_simulated_ecoli_unicycler": "T2_simulated_Ecoli_Unicycler",
                "gr_test2_simulated_ecoli_flye": "T2_simulated_Ecoli_Flye",
                "gr_test3_badread_ecoli_unicycler": "T3_simulated_Ecoli_Unicycler",
                "gr_test3_badread_ecoli_flye": "T3_simulated_Ecoli_Flye",
                "gr_test5_mrsa_real_sra_reads": "T5_real_MRSA_raw_reads"},
        note="Rows of tab:annotation and tab:gene_recovery.",
    ),
    ArchiveRun(
        key="thesis-kaggle-check",
        db=Path("data/t5t6-settings-check-2026-12-06/check.db"),
        run_label="Kaggle supplementary check of the T5/T6 assemblies",
        run_date="2026-12-06",
        include=["t5_flye_isolate", "t6_flye_meta", "validate_t6_unicycler"],
        rename={"t5_flye_isolate": "T5_real_MRSA_Flye",
                "t6_flye_meta": "T6_mixture_Flye",
                "validate_t6_unicycler": "T6_mixture_Unicycler"},
        note="Rows T5, T6 Unicycler and T6 Flye of tab:annotation (sec:suppl_check).",
    ),
    ArchiveRun(
        key="thesis-reads-fasta",
        db=Path("output/audit-2026-12-08/checks/c1-fastq-as-blast-query/project/"
                "data/nanopore_pipeline.db"),
        run_label="Raw-read search with the reads converted to FASTA (Mac)",
        run_date="2026-12-08",
        include=["audit_t2_as_fasta", "audit_t3_as_fasta"],
        rename={"audit_t2_as_fasta": "T2_simulated_Ecoli_raw_reads",
                "audit_t3_as_fasta": "T3_simulated_Ecoli_raw_reads"},
        note=("Reads rows of tab:gene_recovery. The Kaggle run passed these FASTQ "
              "files to BLAST unconverted (137 and 301 detections); this corrected "
              "search gives the 309 and 318 the thesis reports."),
    ),
    ArchiveRun(
        key="thesis-background",
        db=REPO_DATA / "thesis_runs" / "background_genomes_ws11.db",
        run_label="Gene search on four non-pathogenic genomes (Kaggle snapshot, word size 11, Mac)",
        run_date="2026-12-13",
        include=["test8_background_pputida_KT2440", "test8_background_bsubtilis_168",
                 "test8_background_llactis_MG1363", "test8_background_ccrescentus_CB15"],
        rename={"test8_background_pputida_KT2440": "Harmless_Pputida_KT2440_complete_genome",
                "test8_background_bsubtilis_168": "Harmless_Bsubtilis_168_complete_genome",
                "test8_background_llactis_MG1363": "Harmless_Lcremoris_MG1363_complete_genome",
                "test8_background_ccrescentus_CB15": "Harmless_Ccrescentus_CB15_complete_genome"},
        note=("Rows of tab:background. Kaggle kept only summaries for these genomes, "
              "so the search was repeated; created by scripts/search_genomes.py."),
    ),
]


# Runs the thesis reports as FAILED: they get a listed sample with the reason and no
# results, so the app shows "Not analysed" instead of hiding the failure. The input
# statistics are copied from an archive sample of the same input file; the reason
# restates the run's own log (every number below is in that log or its input file).
@dataclass
class FailedRun:
    name: str
    stats_db: Path           # archive database holding a sample of the same input
    stats_sample: str
    stage: str
    tool: str
    message: str
    source: str
    run_started: datetime    # from the run's own log


THESIS_FAILED_RUNS: list[FailedRun] = [
    FailedRun(
        name="T5_real_MRSA_Unicycler",
        stats_db=Path("data/t5t6-settings-check-2026-12-06/check.db"),
        stats_sample="t5_flye_isolate",
        stage="assembly",
        tool="Unicycler v0.5.1",
        message=("Unicycler built no assembly, so no gene search was run. After the "
                 "1,000 bp length filter, 1,725 of the 5,000 reads were left "
                 "(4,356,911 bp, about 1.5x of the 2.9 Mb MRSA252 genome). Its miniasm "
                 "step found 3,489 read overlaps but returned an empty assembly "
                 "(\"miniasm assembly failed\"). The T5 results come from the Flye "
                 "assembly and the raw reads."),
        source=("Kaggle main evaluation, 31 Oct 2026, 4 threads: "
                "data/assemblies_compare/test5_mrsa_real_sra/unicycler/unicycler.log. "
                "Reported in the thesis as \"Unicycler failed\" (tab:assembly)."),
        run_started=datetime(2026, 10, 31, 0, 4, 44),   # "Starting Unicycler" line
    ),
]


def add_failed_run(run: FailedRun, session, *, dry_run: bool, replace: bool) -> str:
    """Register one failed run as a sample with no hits and a recorded failure."""
    existing = session.query(Sample).filter(Sample.sample_name == run.name).one_or_none()
    if existing is not None:
        if not replace:
            return "already present"
        if not dry_run:
            session.delete(existing)
            session.flush()
    conn = open_readonly(ARCHIVE_ROOT / run.stats_db)
    try:
        src = conn.execute("SELECT * FROM samples WHERE sample_name = ?",
                           (run.stats_sample,)).fetchone()
    finally:
        conn.close()
    if src is None:
        return f"input statistics sample {run.stats_sample} not found"
    if not dry_run:
        session.add(Sample(
            sample_name=run.name, file_path=src["file_path"],
            description=f"{run.tool} failed at the {run.stage} step",
            total_reads=src["total_reads"], total_bases=src["total_bases"],
            mean_read_length=src["mean_read_length"], n50=src["n50"],
            mean_gc_content=src["mean_gc_content"], source_format=src["source_format"],
            created_at=run.run_started,
            provenance={"failure": {"stage": run.stage, "tool": run.tool,
                                    "message": run.message, "source": run.source}}))
    return "added (failed run, no results)"


def provenance_with_import(raw: str | None, run: ArchiveRun,
                           original_name: str, db_path: Path) -> dict:
    """Keep the archive's own provenance and record where this copy came from.

    A ``staged_workflow`` key is never added: its presence switches on the
    workflow gating in the API, which would hide an imported sample or
    suppress its hit counts.
    """
    provenance: dict = {}
    if raw:
        try:
            parsed = json.loads(raw)
            if isinstance(parsed, dict):
                provenance = parsed
        except ValueError:
            provenance = {"unparsed_source_provenance": raw}
    provenance.pop("staged_workflow", None)
    provenance["archive_import"] = {
        "imported_from_db": str(db_path),
        "original_sample_name": original_name,
        "run_label": run.run_label,
        "run_date": run.run_date,
        "note": run.note or None,
        "importer": "scripts/import_archive_results.py",
    }
    if run.thresholds is not None:
        provenance["search_thresholds"] = {"VF": dict(run.thresholds),
                                           "AMR": dict(run.thresholds)}
    return provenance


def describe(run: ArchiveRun, original_name: str, existing: str | None) -> str:
    """One provenance line, shown in the UI, prepended to any existing text."""
    line = (f"Imported from archived run: {run.run_label}, {run.run_date} "
            f"(source sample '{original_name}', {run.db}).")
    if existing and existing.strip() and not existing.startswith("Imported from archived run"):
        return f"{line} {existing.strip()}"
    return line


def import_run(run: ArchiveRun, session, index: dict, *,
               dry_run: bool, replace: bool) -> dict:
    """Copy one archive run's samples into the target database."""
    db_path = ARCHIVE_ROOT / run.db
    report = {"run": run.key, "db": str(db_path), "imported": [],
              "skipped": [], "unresolved_hits": 0, "hits": 0,
              "classifications": 0, "evaluations": 0}

    conn = open_readonly(db_path)
    try:
        rows = conn.execute("SELECT * FROM samples ORDER BY id").fetchall()
        for src in rows:
            original_name = src["sample_name"]
            if run.include and original_name not in run.include:
                continue
            if original_name in run.exclude:
                report["skipped"].append((original_name, "excluded as duplicate"))
                continue

            target_name = run.rename.get(original_name, f"{run.prefix}{original_name}")
            if "/" in target_name:
                report["skipped"].append((original_name, "name contains '/'"))
                continue

            hit_rows = conn.execute(
                "SELECT * FROM alignment_hits WHERE sample_id = ?",
                (src["id"],)).fetchall()
            class_rows = conn.execute(
                "SELECT * FROM classification_results WHERE sample_id = ?",
                (src["id"],)).fetchall()
            eval_rows = conn.execute(
                "SELECT * FROM evaluation_results WHERE sample_id = ?",
                (src["id"],)).fetchall()

            if not hit_rows and not class_rows:
                report["skipped"].append(
                    (original_name, "no alignment hits and no classification rows"))
                continue

            existing = (session.query(Sample)
                        .filter(Sample.sample_name == target_name).one_or_none())
            if existing is not None:
                if not replace:
                    report["skipped"].append((target_name, "already present"))
                    continue
                if not dry_run:
                    session.query(AlignmentHit).filter_by(sample_id=existing.id).delete()
                    session.query(ClassificationResult).filter_by(sample_id=existing.id).delete()
                    session.query(EvaluationResult).filter_by(sample_id=existing.id).delete()
                    session.delete(existing)
                    session.flush()

            if dry_run:
                report["imported"].append(
                    (target_name, len(hit_rows), len(class_rows), len(eval_rows)))
                report["hits"] += len(hit_rows)
                report["classifications"] += len(class_rows)
                report["evaluations"] += len(eval_rows)
                continue

            values = {col: src[col] for col in SAMPLE_COLUMNS}
            values["created_at"] = as_datetime(src["created_at"])
            values["sample_name"] = target_name
            values["description"] = describe(run, original_name, src["description"])
            values["provenance"] = provenance_with_import(
                src["provenance"], run, original_name, db_path)
            sample = Sample(**values)
            session.add(sample)
            session.flush()

            unresolved = 0
            for hit in hit_rows:
                ref_id, amr_ref_id = resolve_reference(hit, index)
                if ref_id is None and amr_ref_id is None:
                    unresolved += 1
                session.add(AlignmentHit(
                    sample_id=sample.id, reference_id=ref_id,
                    amr_reference_id=amr_ref_id,
                    **{col: hit[col] for col in HIT_COLUMNS}))

            for row in class_rows:
                payload = {col: row[col] for col in CLASSIFICATION_COLUMNS}
                payload["created_at"] = as_datetime(payload["created_at"])
                session.add(ClassificationResult(sample_id=sample.id, **payload))

            for row in eval_rows:
                payload = {col: row[col] for col in EVALUATION_COLUMNS}
                payload["created_at"] = as_datetime(payload["created_at"])
                for key in ("missed_genes", "found_genes"):
                    if isinstance(payload[key], str):
                        try:
                            payload[key] = json.loads(payload[key])
                        except ValueError:
                            pass
                session.add(EvaluationResult(sample_id=sample.id, **payload))

            session.flush()
            report["imported"].append(
                (target_name, len(hit_rows), len(class_rows), len(eval_rows)))
            report["hits"] += len(hit_rows)
            report["classifications"] += len(class_rows)
            report["evaluations"] += len(eval_rows)
            report["unresolved_hits"] += unresolved
    finally:
        conn.close()
    return report


# The filters applied by the runs the thesis reports. The archived databases do not
# store them. Each of these runs called the pipeline without its own thresholds, so it
# used config/settings.py, which holds these three values in the code bundle uploaded
# for the Kaggle runs (30 Oct 2026; also used by the checks of 6 and 8 Dec) and in
# every later revision (the search of 13 Dec). They are written out here, not read from
# the current settings, so a later change of the settings cannot rewrite the record.
THESIS_THRESHOLDS = {"min_identity": 70.0, "min_gene_coverage": 60.0, "max_evalue": 1e-10}
for _run in THESIS_MANIFEST:
    _run.thresholds = THESIS_THRESHOLDS


def record_thresholds(session, *, dry_run: bool) -> list[str]:
    """Add the known filters to samples of the thesis runs imported before they were kept.

    Samples searched again in the app already carry the filters of that newer search
    and are left alone.
    """
    known = {(run.run_label, source): run.thresholds
             for run in THESIS_MANIFEST for source in run.include}
    updated = []
    for sample in session.query(Sample).order_by(Sample.id):
        provenance = dict(sample.provenance or {})
        record = provenance.get("archive_import") or {}
        thresholds = known.get((record.get("run_label"), record.get("original_sample_name")))
        if thresholds is None or provenance.get("search_thresholds"):
            continue
        if not dry_run:
            provenance["search_thresholds"] = {"VF": dict(thresholds), "AMR": dict(thresholds)}
            sample.provenance = provenance
        updated.append(sample.sample_name)
    return updated


UNRESOLVED_CAVEAT = (
    "CAVEAT: {n} retained hit(s) covering {g} gene(s) in this sample cannot be "
    "resolved against the seeded reference tables, because this run used a later "
    "reference release than the frozen snapshot this repository seeds. Those hits "
    "are stored and listed, but they are invisible to the recomputed category "
    "profile, so the affected categories are understated here relative to the "
    "run's own report."
)


def annotate_unresolved(session) -> list[tuple[str, int, int]]:
    """Record on each sample how many of its hits have no reference entry.

    A hit whose reference is missing from the seeded snapshot still exists and is
    still listed by the API (``reference_resolved: false``), but it cannot enter
    the recomputed category profile. Recording it on the sample keeps the
    discrepancy traceable instead of silently understating a category.

    Note that the current frontend renders neither ``description`` (which the
    sample endpoints do not even return) nor ``provenance.archive_import``, so
    this is visible in the database and in the ``/api/samples/{id}`` JSON, but
    not on screen.
    """
    affected = []
    rows = session.query(
        AlignmentHit.sample_id,
        AlignmentHit.subject_accession,
    ).filter(AlignmentHit.reference_id.is_(None),
             AlignmentHit.amr_reference_id.is_(None)).all()

    counts: dict[int, list[int, set]] = {}
    for sample_id, accession in rows:
        entry = counts.setdefault(sample_id, [0, set()])
        entry[0] += 1
        if accession:
            entry[1].add(accession)

    for sample_id, (n_hits, genes) in counts.items():
        sample = session.get(Sample, sample_id)
        if sample is None:
            continue
        caveat = UNRESOLVED_CAVEAT.format(n=n_hits, g=len(genes))
        existing = sample.description or ""
        if "CAVEAT:" in existing:
            existing = existing.split("CAVEAT:")[0].strip()
        sample.description = f"{existing} {caveat}".strip()
        provenance = dict(sample.provenance or {})
        record = dict(provenance.get("archive_import") or {})
        record["unresolved_hits"] = n_hits
        record["unresolved_reference_accessions"] = sorted(genes)
        provenance["archive_import"] = record
        sample.provenance = provenance
        affected.append((sample.sample_name, n_hits, len(genes)))
    return sorted(affected)


def main() -> int:
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--thesis", action="store_true",
                    help="import the runs the thesis reports (THESIS_MANIFEST)")
    ap.add_argument("--all", action="store_true",
                    help="import every run, including the experiment cells")
    ap.add_argument("--run", action="append", default=[],
                    help="import only the named run key (repeatable)")
    ap.add_argument("--source", type=Path,
                    help="import an arbitrary archive database instead")
    ap.add_argument("--run-label", default="unlabelled archive run")
    ap.add_argument("--run-date", default="unknown")
    ap.add_argument("--prefix", default="")
    ap.add_argument("--include", action="append", default=[])
    ap.add_argument("--exclude", action="append", default=[])
    ap.add_argument("--replace", action="store_true",
                    help="replace samples already present under the same name")
    ap.add_argument("--record-thresholds", action="store_true",
                    help="only add the known search thresholds to thesis runs already imported")
    ap.add_argument("--dry-run", action="store_true",
                    help="report what would be imported without writing")
    args = ap.parse_args()

    if args.record_thresholds:
        with Database.resolve(settings.DATABASE_URL).session() as session:
            names = record_thresholds(session, dry_run=args.dry_run)
            if not args.dry_run:
                session.commit()
        print(f"Target database: {settings.DATABASE_URL}")
        print(f"Thresholds {'would be ' if args.dry_run else ''}recorded for {len(names)} sample(s):")
        for name in names:
            print(f"  {name}")
        return 0

    if args.source:
        # An explicit --source is resolved against the filesystem root, so the
        # path is used exactly as given rather than relative to the archive.
        global ARCHIVE_ROOT
        ARCHIVE_ROOT = Path("/")
        runs = [ArchiveRun(
            key="custom",
            db=Path(args.source).resolve().relative_to("/"),
            run_label=args.run_label, run_date=args.run_date,
            prefix=args.prefix, include=args.include, exclude=args.exclude)]
    elif args.run:
        keys = set(args.run)
        runs = [r for r in ARCHIVE_RUNS + THESIS_MANIFEST if r.key in keys]
        missing = keys - {r.key for r in runs}
        if missing:
            ap.error(f"unknown run key(s): {', '.join(sorted(missing))}")
    elif args.thesis:
        runs = list(THESIS_MANIFEST)
    elif args.all:
        runs = list(ARCHIVE_RUNS)
    else:
        ap.error("give --thesis, --all, --run KEY, or --source PATH")

    db = Database.resolve(settings.DATABASE_URL)
    print(f"Target database: {settings.DATABASE_URL}")
    if args.dry_run:
        print("DRY RUN: nothing will be written.\n")

    with db.session() as session:
        references = (session.query(VirulenceFactorEntry).count(),
                      session.query(AMREntry).count())
        print(f"Reference tables: {references[0]} VFDB, {references[1]} CARD")
        if not all(references):
            print("\nReference tables are empty. Seed them first:\n"
                  "  python -m nanopore_pipeline.db.seed_references --reset")
            return 1
        index = build_reference_index(session)

        reports = []
        for run in runs:
            try:
                reports.append(import_run(run, session, index,
                                          dry_run=args.dry_run,
                                          replace=args.replace))
            except FileNotFoundError as exc:
                print(f"\n!! {run.key}: archive database not found: {exc}")
                reports.append({"run": run.key, "db": str(exc), "imported": [],
                                "skipped": [("*", "database not found")],
                                "unresolved_hits": 0, "hits": 0,
                                "classifications": 0, "evaluations": 0})
        failed = []
        if args.thesis:
            for run in THESIS_FAILED_RUNS:
                failed.append((run.name, add_failed_run(run, session, dry_run=args.dry_run,
                                                        replace=args.replace)))
        annotated = []
        if not args.dry_run:
            session.flush()
            annotated = annotate_unresolved(session)
            session.commit()

    total_samples = 0
    total_unresolved = 0
    for rep in reports:
        print(f"\n=== {rep['run']} ===\n  {rep['db']}")
        for name, hits, classes, evals in rep["imported"]:
            print(f"  + {name}: {hits} hits, {classes} category rows, {evals} evaluations")
            total_samples += 1
        for name, reason in rep["skipped"]:
            print(f"  - {name}: {reason}")
        if rep["unresolved_hits"]:
            print(f"  !! {rep['unresolved_hits']} hits could not be resolved "
                  f"to a reference entry")
        total_unresolved += rep["unresolved_hits"]

    for name, outcome in failed:
        print(f"  x {name}: {outcome}")
    print(f"\n{total_samples} samples imported, "
          f"{sum(r['hits'] for r in reports)} alignment hits, "
          f"{sum(r['classifications'] for r in reports)} classification rows, "
          f"{sum(r['evaluations'] for r in reports)} evaluation rows.")
    if annotated:
        print(f"\nSamples carrying hits with no entry in the seeded references "
              f"({len(annotated)}); a caveat was recorded on each:")
        for name, n_hits, n_genes in annotated:
            print(f"  ! {name}: {n_hits} hits, {n_genes} distinct reference accessions")
    if total_unresolved:
        print(f"\nWARNING: {total_unresolved} hits unresolved against the "
              f"reference tables; check that the seeded references match the run.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
