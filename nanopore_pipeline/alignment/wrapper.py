"""
Module 2 -- Alignment Wrapper
Python interface to run BLAST+ / DIAMOND on Nanopore reads against the
local VFDB and CARD databases.  Handles:
  - makeblastdb / diamond makedb
  - blastn / diamond blastx
  - Output parsing into AlignmentHit ORM objects
Alignment parameters are tuned for Nanopore error profiles (~10% error).
"""

from __future__ import annotations

import csv
import os
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

# Ensure conda bin directory is in PATH so blastn/makeblastdb are found
# even when called from cron or subprocesses without a full shell environment.
_CONDA_BINS = [
    "/opt/homebrew/Caskroom/miniconda/base/envs/bioinfo/bin",  # bioinfo env (Python 3.11 + unicycler)
    "/opt/homebrew/Caskroom/miniconda/base/bin",
    "/opt/miniconda3/bin",
    "/usr/local/bin",
]
_extra = ":".join(p for p in _CONDA_BINS if os.path.isdir(p))
if _extra:
    os.environ["PATH"] = _extra + ":" + os.environ.get("PATH", "")

from sqlalchemy.orm import Session

from config import settings
from nanopore_pipeline.alignment.hit_filtering import (
    deduplicate_by_locus as _deduplicate_by_locus,
    filter_hits as _filter_hits,
    query_coverage as _query_coverage,
    subject_coverage as _subject_coverage,
)
from nanopore_pipeline.db.session import Database
from nanopore_pipeline.utils.accessions import accession_for
from nanopore_pipeline.models.database import (
    AlignmentHit, Sample, VirulenceFactorEntry, AMREntry,
)
from nanopore_pipeline.utils.logging_config import setup_logging
from nanopore_pipeline.utils.sequence_io import fasta_for_search

logger = setup_logging("alignment.wrapper")


@dataclass
class BlastHitRow:
    qseqid: str
    sseqid: str
    pident: float
    length: int
    mismatch: int
    gapopen: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    qlen: int = 0
    slen: int = 0


class AlignmentWrapper:
    """Runs BLAST+/DIAMOND against VFDB or CARD and stores hits in DB."""

    BLAST_FIELDS = (
        "qseqid sseqid pident length mismatch gapopen "
        "qstart qend sstart send evalue bitscore qlen slen"
    )

    def __init__(self, db: "Database | str" = settings.DATABASE_URL):
        # Accepts a shared Database handle or a URL string (own engine).
        self.database = Database.resolve(db)
        logger.info("AlignmentWrapper initialised")

    def _session(self) -> Session:
        return self.database.session()

    # ── BLAST+ database creation ──────────────────────────────────────────

    @staticmethod
    def ensure_blast_db(db_path: Path) -> Path:
        """Build the BLAST index for ``db_path`` if it is not already present.

        The runner passes an index *prefix* such as ``…/VFDB_setA_nt.fas.blastdb``;
        the source FASTA is that prefix with the ``.blastdb`` suffix removed. BLAST
        writes several files per index, so presence is tested on the ``.nin``/``.nsq``
        pair rather than on the prefix itself, which never exists as a file.

        ``-parse_seqids`` is deliberately NOT used: VFDB headers contain ``|``
        characters that makeblastdb interprets as sequence-id delimiters, which makes
        it reject the file. Subject ids are recovered from the FASTA headers instead.
        """
        db_path = Path(db_path)
        if any(db_path.with_suffix(db_path.suffix + ext).exists() for ext in (".nin", ".nsq")) \
                or Path(str(db_path) + ".nin").exists():
            return db_path

        source = Path(str(db_path)[: -len(".blastdb")]) if str(db_path).endswith(".blastdb") else db_path
        if not source.exists():
            raise FileNotFoundError(
                f"Cannot build BLAST index: reference FASTA not found at {source}. "
                f"Download the reference databases first (see README)."
            )

        cmd = [
            "makeblastdb",
            "-in", str(source),
            "-dbtype", "nucl",
            "-out", str(db_path),
            "-title", source.stem,
        ]
        logger.info("BLAST index absent; building it now: %s", " ".join(cmd))
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        return db_path

    @staticmethod
    def make_blast_db(fasta_path: Path, db_type: str = "nucl", title: str = "", parse_seqids: bool = True) -> Path:
        out_db = fasta_path.with_suffix(".blastdb")
        cmd = [
            "makeblastdb",
            "-in", str(fasta_path),
            "-dbtype", db_type,
            "-out", str(out_db),
            "-title", title or fasta_path.stem,
        ]
        if parse_seqids:
            cmd.append("-parse_seqids")
        logger.info("Creating BLAST DB: %s", " ".join(cmd))
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        logger.debug("makeblastdb stdout: %s", result.stdout)
        return out_db

    # ── DIAMOND database creation ─────────────────────────────────────────

    @staticmethod
    def make_diamond_db(fasta_path: Path) -> Path:
        out_db = fasta_path.with_suffix(".dmnd")
        cmd = [
            "diamond", "makedb",
            "--in", str(fasta_path),
            "--db", str(out_db),
        ]
        logger.info("Creating DIAMOND DB: %s", " ".join(cmd))
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        return out_db

    # ── Run BLAST ─────────────────────────────────────────────────────────

    def run_blastn(
        self,
        query_path: Path,
        db_path: Path,
        evalue: float = settings.BLAST_EVALUE,
        num_threads: int = settings.BLAST_NUM_THREADS,
        output_path: Optional[Path] = None,
        word_size: int = settings.BLAST_WORD_SIZE,
    ) -> Path:
        if output_path is None:
            output_path = Path(tempfile.mktemp(suffix=".blast6"))

        cmd = [
            "blastn",
            "-query", str(query_path),
            "-db", str(db_path),
            "-out", str(output_path),
            "-outfmt", f"6 {self.BLAST_FIELDS}",
            "-evalue", str(evalue),
            "-num_threads", str(num_threads),
            "-word_size", str(word_size),
            "-reward", str(settings.BLAST_REWARD),
            "-penalty", str(settings.BLAST_PENALTY),
            "-gapopen", str(settings.BLAST_GAPOPEN),
            "-gapextend", str(settings.BLAST_GAPEXTEND),
            # A whole-genome or assembly query legitimately matches hundreds of
            # distinct reference genes. The previous value of 5 silently capped
            # every query at five database subjects, which alone made it
            # impossible for a reference genome to report its full gene content
            # regardless of downstream filtering. See docs/AUDIT_FINDINGS.md (F14).
            "-max_target_seqs", str(settings.BLAST_MAX_TARGET_SEQS),
            # Low-complexity filtering is disabled because Nanopore reads carry
            # homopolymer error, and DUST masking removes exactly the regions
            # where indel error concentrates.
            "-dust", "no",
        ]
        logger.info("Running blastn: query=%s db=%s", query_path, db_path)
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        logger.info("BLAST complete -> %s", output_path)
        return output_path

    # ── Run DIAMOND ───────────────────────────────────────────────────────

    def run_diamond_blastx(
        self,
        query_path: Path,
        db_path: Path,
        evalue: float = settings.DIAMOND_EVALUE,
        output_path: Optional[Path] = None,
    ) -> Path:
        if output_path is None:
            output_path = Path(tempfile.mktemp(suffix=".diamond6"))

        cmd = [
            "diamond", "blastx",
            "--query", str(query_path),
            "--db", str(db_path),
            "--out", str(output_path),
            "--outfmt", "6", "qseqid", "sseqid", "pident", "length",
            "mismatch", "gapopen", "qstart", "qend", "sstart", "send",
            "evalue", "bitscore", "qlen", "slen",
            "--evalue", str(evalue),
            "--id", str(settings.DIAMOND_MIN_IDENTITY),
            "--query-cover", str(settings.DIAMOND_MIN_COVERAGE),
            "--block-size", str(settings.DIAMOND_BLOCK_SIZE),
            "--index-chunks", str(settings.DIAMOND_INDEX_CHUNKS),
            "--max-target-seqs", "5",
            "--long-reads",  # Nanopore mode
        ]
        logger.info("Running diamond blastx: query=%s db=%s", query_path, db_path)
        subprocess.run(cmd, capture_output=True, text=True, check=True)
        logger.info("DIAMOND complete -> %s", output_path)
        return output_path

    # ── Parse BLAST6 output ───────────────────────────────────────────────

    @staticmethod
    def parse_blast6(result_path: Path) -> list[BlastHitRow]:
        hits: list[BlastHitRow] = []
        with open(result_path, "r") as fh:
            reader = csv.reader(fh, delimiter="\t")
            for row in reader:
                if len(row) < 12:
                    continue
                hits.append(BlastHitRow(
                    qseqid=row[0],
                    sseqid=row[1],
                    pident=float(row[2]),
                    length=int(row[3]),
                    mismatch=int(row[4]),
                    gapopen=int(row[5]),
                    qstart=int(row[6]),
                    qend=int(row[7]),
                    sstart=int(row[8]),
                    send=int(row[9]),
                    evalue=float(row[10]),
                    bitscore=float(row[11]),
                    qlen=int(row[12]) if len(row) > 12 else 0,
                    slen=int(row[13]) if len(row) > 13 else 0,
                ))
        logger.info("Parsed %d hits from %s", len(hits), result_path)
        return hits

    # ── Filter hits ───────────────────────────────────────────────────────

    @staticmethod
    def filter_hits(
        hits: list[BlastHitRow],
        min_identity: float = settings.BLAST_MIN_IDENTITY,
        min_coverage: float = settings.BLAST_MIN_GENE_COVERAGE,
        max_evalue: float | None = settings.BLAST_EVALUE,
    ) -> list[BlastHitRow]:
        """Apply identity, reference-gene-coverage and e-value thresholds.

        Delegates to :func:`nanopore_pipeline.alignment.hit_filtering.filter_hits`.
        The previous inline implementation measured coverage as
        ``alignment_length / slen``, which over-credits gapped alignments, and
        *passed through* any hit whose subject length was unknown rather than
        rejecting it. Both are corrected here. This is a defect found while
        implementing the audit fixes; it is not itself one of the numbered
        findings in docs/AUDIT_FINDINGS.md.
        """
        return _filter_hits(
            hits,
            min_identity=min_identity,
            min_subject_coverage=min_coverage,
            max_evalue=max_evalue,
        )

    # ── Locus-aware de-duplication ────────────────────────────────────────

    @staticmethod
    def select_best_hits(
        hits: list[BlastHitRow],
        overlap_fraction: float = settings.LOCUS_OVERLAP_FRACTION,
    ) -> list[BlastHitRow]:
        """Collapse competing annotations of the same query locus.

        The original implementation kept one hit per *query sequence*. That is
        defensible for short reads spanning a single gene, but this pipeline also
        processes whole reference genomes and Flye assemblies, where one query is
        a multi-megabase replicon carrying dozens of virulence genes — so a
        genome could report at most one gene per contig, and the genome-based and
        read-based conditions were not comparable.

        The supervisor's question that motivated the original code ("the same gene
        aligned against seven different database hits — which one is good?") is
        still answered, but at the right granularity: alignments that *overlap on
        the query* are competing annotations of one locus and collapse to the
        best-scoring one, while alignments at disjoint query positions are
        distinct genes and are all retained.

        For presence/absence questions, use
        :func:`nanopore_pipeline.alignment.hit_filtering.best_hit_per_gene`.
        """
        return _deduplicate_by_locus(hits, overlap_fraction=overlap_fraction)

    # ── Store hits in DB ──────────────────────────────────────────────────

    def store_hits(
        self,
        hits: list[BlastHitRow],
        sample_id: int,
        hit_type: str,  # "VF" or "AMR"
        replace: bool = True,
        thresholds: dict | None = None,
    ) -> int:
        """Persist BLAST hits for one sample.

        ``replace=True`` (the default) first clears any hits already stored for
        this ``(sample_id, hit_type)`` pair, making the write idempotent.
        Without this, re-running alignment for a sample *appends* a second copy
        of every hit: the pipeline's own database accumulated three identical
        copies of every row for five of its benchmark samples (915 rows for 305
        real hits), silently inflating every downstream hit count threefold.
        ``ClassificationResult`` already had this guard; ``AlignmentHit`` did not.

        Pass ``replace=False`` only to deliberately append to an existing
        alignment set (e.g. streaming a sample in chunks).

        ``thresholds`` are the filters the hits passed (min_identity,
        min_gene_coverage, max_evalue). They are written to the sample's provenance
        in the same commit that removes the previous hits, so a report can state
        what was applied and can never show the thresholds of an earlier search.
        """
        session = self._session()
        count = 0
        unresolved = 0
        unresolved_examples: list[str] = []
        try:
            if replace:
                session.query(AlignmentHit).filter_by(
                    sample_id=sample_id, hit_type=hit_type
                ).delete()
                self._record_thresholds(session, sample_id, hit_type, thresholds)
                session.commit()
            for h in hits:
                # Coordinate spans, not alignment length: a gapped alignment must
                # not be credited with more coverage than it actually spans.
                qcov = _query_coverage(h)
                scov = _subject_coverage(h)

                # Resolve the hit to its reference row. BLAST reports the full FASTA
                # sequence id, which is a composite string in both databases
                # ("VFG002420(gb|WP_000645781)",
                #  "gb|K02551.1|+|240-1002|ARO:3002623|ANT(4')-Ia"), whereas the
                # reference tables are keyed on the bare accession. Comparing the two
                # directly failed for almost every hit, and because the miss produced
                # a NULL foreign key rather than an error the hits were stored
                # unlinked and disappeared from every downstream count
                # (docs/AUDIT_FINDINGS.md F18).
                #
                # Two-stage lookup: prefer the exact sequence id, so a hit is credited
                # to the specific allele it aligned against (alleles of one ARO term
                # differ in length, and gene coverage depends on that length); fall
                # back to the accession, which resolves to a representative allele of
                # the same gene.
                ref_id = None
                amr_ref_id = None
                accession = accession_for(h.sseqid, hit_type)

                if hit_type == "VF":
                    vf = (session.query(VirulenceFactorEntry)
                          .filter_by(sequence_id=h.sseqid).first())
                    if vf is None and accession:
                        vf = (session.query(VirulenceFactorEntry)
                              .filter_by(vfdb_id=accession).first())
                    ref_id = vf.id if vf else None
                elif hit_type == "AMR":
                    amr = (session.query(AMREntry)
                           .filter_by(sequence_id=h.sseqid).first())
                    if amr is None and accession:
                        amr = (session.query(AMREntry)
                               .filter_by(aro_accession=accession).first())
                    amr_ref_id = amr.id if amr else None

                if ref_id is None and amr_ref_id is None:
                    unresolved += 1
                    unresolved_examples.append(h.sseqid)

                db_hit = AlignmentHit(
                    sample_id=sample_id,
                    query_id=h.qseqid,
                    hit_type=hit_type,
                    reference_id=ref_id,
                    amr_reference_id=amr_ref_id,
                    subject_id=h.sseqid,
                    subject_accession=accession,
                    percent_identity=h.pident,
                    alignment_length=h.length,
                    mismatches=h.mismatch,
                    gap_opens=h.gapopen,
                    query_start=h.qstart,
                    query_end=h.qend,
                    subject_start=h.sstart,
                    subject_end=h.send,
                    evalue=h.evalue,
                    bitscore=h.bitscore,
                    query_length=h.qlen,
                    subject_length=h.slen,
                    query_coverage=qcov,
                    subject_coverage=scov,
                )
                session.add(db_hit)
                count += 1

                if count % 1000 == 0:
                    session.commit()

            session.commit()
            logger.info("Stored %d %s hits for sample_id=%d", count, hit_type, sample_id)
            if unresolved:
                # An unresolved hit contributes no category, no drug class and no risk
                # score, so a silent miss understates pathogenicity. Surface it.
                logger.error(
                    "%d/%d %s hits could not be resolved to a reference entry and will "
                    "be invisible to classification. Examples: %s. This usually means "
                    "the reference tables were seeded from a different FASTA than the "
                    "BLAST index was built from — re-seed and rebuild.",
                    unresolved, count, hit_type, unresolved_examples[:3],
                )
        except Exception:
            session.rollback()
            logger.exception("Error storing hits")
            raise
        finally:
            session.close()
        return count

    @staticmethod
    def _record_thresholds(session, sample_id: int, hit_type: str,
                           thresholds: dict | None) -> None:
        """Set (or, when unknown, remove) the recorded filters of one hit set."""
        sample = session.get(Sample, sample_id)
        if sample is None:
            return
        provenance = dict(sample.provenance or {})
        recorded = dict(provenance.get("search_thresholds") or {})
        recorded.pop(hit_type, None)
        if thresholds is not None:
            recorded[hit_type] = dict(thresholds)
        if recorded:
            provenance["search_thresholds"] = recorded
        else:
            provenance.pop("search_thresholds", None)
        if provenance != (sample.provenance or {}):
            sample.provenance = provenance

    # ── High-level: align sample against a DB ─────────────────────────────

    def align_sample(
        self,
        sample_path: Path,
        blast_db_path: Path,
        sample_id: int,
        hit_type: str = "VF",
        tool: str = "blastn",
        word_size: int = settings.BLAST_WORD_SIZE,
        min_identity: float | None = None,
        min_coverage: float | None = None,
    ) -> tuple[int, list[BlastHitRow]]:
        """
        Run alignment, filter hits, apply best-hit selection, and store in DB.

        Returns:
            (hits_stored, best_hits) - count of stored hits and the filtered
            BlastHitRow list (used for quality-distribution plots).
        """
        # Build the BLAST index on first use. Previously `make_blast_db` existed but
        # was never called, so a clean checkout failed at the first alignment with an
        # opaque `blastn ... returned non-zero exit status 3` and the reference indexes
        # had to be built by hand — the pipeline was not reproducible from a fresh
        # clone (docs/AUDIT_FINDINGS.md F16).
        if tool not in ("blastn", "diamond"):
            raise ValueError(f"Unknown alignment tool: {tool}")
        # blastn reads FASTA only. A FASTQ or gzip sample (raw reads searched without
        # assembly) is converted to FASTA first, keeping every read; plain FASTA and
        # contigs are passed through unchanged (sequence_io.fasta_for_search). Every
        # caller goes through here: the pipeline steps, the website's staged workflow
        # and the older /run and /align routes.
        with fasta_for_search(sample_path) as query_path:
            if tool == "blastn":
                self.ensure_blast_db(blast_db_path)
                result_file = self.run_blastn(query_path, blast_db_path, word_size=word_size)
            else:
                result_file = self.run_diamond_blastx(query_path, blast_db_path)

        raw_hits = self.parse_blast6(result_file)
        # None means "use the settings default", so an unspecified threshold keeps the
        # run reproducible from settings alone.
        thresholds = {
            "min_identity": (settings.BLAST_MIN_IDENTITY if min_identity is None
                             else min_identity),
            "min_gene_coverage": (settings.BLAST_MIN_GENE_COVERAGE if min_coverage is None
                                  else min_coverage),
            "max_evalue": settings.BLAST_EVALUE,
        }
        filtered = self.filter_hits(
            raw_hits,
            min_identity=thresholds["min_identity"],
            min_coverage=thresholds["min_gene_coverage"],
            max_evalue=thresholds["max_evalue"],
        )
        best_hits = self.select_best_hits(filtered)
        count = self.store_hits(best_hits, sample_id, hit_type, thresholds=thresholds)
        return count, best_hits
