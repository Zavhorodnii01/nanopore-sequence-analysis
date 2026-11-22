"""
SQLAlchemy ORM models for the Nanopore Pathogenicity Pipeline.
Stores VFDB/CARD reference entries, sample metadata, alignment hits,
and classification results.
"""

from __future__ import annotations

from datetime import datetime, timezone

from sqlalchemy import (
    Column, Integer, String, Float, Text, DateTime, Boolean,
    ForeignKey, Index, create_engine, Enum, JSON,
)
from sqlalchemy.orm import declarative_base, relationship, sessionmaker

from config.settings import DATABASE_URL

Base = declarative_base()


# ── Reference tables ──────────────────────────────────────────────────────────

class VirulenceFactorEntry(Base):
    __tablename__ = "virulence_factors"

    id = Column(Integer, primary_key=True, autoincrement=True)
    vfdb_id = Column(String(64), unique=True, nullable=False, index=True)
    # The raw FASTA sequence id as BLAST reports it, e.g.
    # "VFG002420(gb|WP_000645781)". Kept alongside the bare accession so an
    # alignment can be resolved to the exact reference allele it hit rather than to
    # any allele sharing the accession (docs/AUDIT_FINDINGS.md F18).
    sequence_id = Column(String(256), index=True)
    gene_name = Column(String(128), nullable=False)
    product = Column(Text)
    organism = Column(String(256))
    # VFDB's own curated category and its stable identifier, parsed from the
    # bracketed header field rather than inferred from keywords. See
    # nanopore_pipeline/db/reference_parsers.py and docs/AUDIT_FINDINGS.md
    # (F6: header parsing failed and gene_name held the entire header;
    #  F7: the official structured identifiers were being discarded).
    category = Column(String(64))           # e.g. Exotoxin, Adherence, Motility
    vfc_id = Column(String(16), index=True)  # e.g. VFC0235
    vf_id = Column(String(16))               # virulence factor id, e.g. VF0470
    vf_name = Column(String(256))            # virulence factor name
    subcategory = Column(String(128))
    header_parsed = Column(Boolean, default=True)  # False -> category is 'Unclassified'
    sequence = Column(Text, nullable=False)
    seq_length = Column(Integer, nullable=False)
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    hits = relationship("AlignmentHit", back_populates="vf_entry",
                        foreign_keys="AlignmentHit.reference_id")

    __table_args__ = (
        Index("ix_vf_category", "category"),
        Index("ix_vf_organism", "organism"),
    )


class AMREntry(Base):
    __tablename__ = "amr_entries"

    id = Column(Integer, primary_key=True, autoincrement=True)
    card_id = Column(String(64), unique=True, nullable=False, index=True)
    # The raw FASTA sequence id as BLAST reports it, e.g.
    # "gb|K02551.1|+|240-1002|ARO:3002623|ANT(4')-Ia". card_id is this string
    # truncated to 64 characters to satisfy a uniqueness constraint and so cannot be
    # compared against BLAST output; this column can (docs/AUDIT_FINDINGS.md F18).
    sequence_id = Column(String(256), index=True)
    gene_name = Column(String(128), nullable=False)
    # The aro_accession column already existed but was never populated by the
    # seeder. All annotation below is now resolved through the CARD Antibiotic
    # Resistance Ontology via the ARO accession in the FASTA header, replacing the
    # substring keyword rule that filed 5,791/6,052 entries as "Other".
    # See docs/AUDIT_FINDINGS.md (F5: keyword drug-class assignment close to
    # random; F8: the ontology is available and covers CARD).
    aro_accession = Column(String(64), index=True)
    aro_name = Column(String(256))
    drug_class = Column(String(128))         # primary class, or 'Multidrug'
    drug_classes = Column(JSON)              # full list from the ontology
    antibiotics = Column(JSON)               # specific antibiotics, when asserted
    resistance_mechanism = Column(String(256))
    genbank_accession = Column(String(64))
    organism = Column(String(256))
    sequence = Column(Text, nullable=False)
    seq_length = Column(Integer, nullable=False)
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    hits = relationship("AlignmentHit", back_populates="amr_entry",
                        foreign_keys="AlignmentHit.amr_reference_id")

    __table_args__ = (
        Index("ix_amr_drug_class", "drug_class"),
        Index("ix_amr_organism", "organism"),
    )


# ── Sample & results tables ──────────────────────────────────────────────────

class Sample(Base):
    __tablename__ = "samples"

    id = Column(Integer, primary_key=True, autoincrement=True)
    sample_name = Column(String(256), unique=True, nullable=False, index=True)
    description = Column(Text)
    file_path = Column(String(1024))
    total_reads = Column(Integer, default=0)
    total_bases = Column(Integer, default=0)
    mean_read_length = Column(Float)
    n50 = Column(Integer)
    mean_gc_content = Column(Float)
    # Detected from file content, not from the extension: two of the shipped
    # ".fasta" sample files (ecoli_O157H7_real_sra.fasta and
    # ecoli_O157H7_simulated.fasta) are in fact FASTQ content.
    # See docs/AUDIT_FINDINGS.md (F1).
    source_format = Column(String(16))       # 'fasta' | 'fastq'
    mean_quality = Column(Float)             # Phred mean, FASTQ only; None for FASTA
    # Provenance for externally-obtained data (docs/DATA_PROVENANCE.md).
    provenance = Column(JSON)                # {database, accession, organism, platform,
                                             #  retrieved_on, citation, preprocessing}
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    # Assembly metadata
    assembly_performed = Column(Boolean, default=False)
    assembly_path = Column(String(1024), nullable=True)
    assembly_contigs = Column(Integer, default=0)
    assembly_n50 = Column(Integer, nullable=True)
    assembly_total_bases = Column(Integer, nullable=True)
    assembly_mean_contig_length = Column(Float, nullable=True)
    assembly_status = Column(String(64), nullable=True)  # "success", "failed", "skipped"

    hits = relationship("AlignmentHit", back_populates="sample")
    classifications = relationship("ClassificationResult", back_populates="sample")
    evaluations = relationship("EvaluationResult", back_populates="sample")


class AlignmentHit(Base):
    __tablename__ = "alignment_hits"

    id = Column(Integer, primary_key=True, autoincrement=True)
    sample_id = Column(Integer, ForeignKey("samples.id"), nullable=False, index=True)
    query_id = Column(String(256), nullable=False)
    hit_type = Column(Enum("VF", "AMR", name="hit_type_enum"), nullable=False)

    # VF reference
    reference_id = Column(Integer, ForeignKey("virulence_factors.id"), nullable=True)
    # AMR reference
    amr_reference_id = Column(Integer, ForeignKey("amr_entries.id"), nullable=True)

    subject_id = Column(String(256), nullable=False)
    # The stable accession extracted from subject_id (VFG\d+ or ARO:\d+). Stored so
    # that a hit remains traceable to its reference even if the composite id format
    # changes, and so unresolved hits can be counted (docs/AUDIT_FINDINGS.md F18).
    subject_accession = Column(String(64), index=True)
    percent_identity = Column(Float, nullable=False)
    alignment_length = Column(Integer, nullable=False)
    mismatches = Column(Integer)
    gap_opens = Column(Integer)
    query_start = Column(Integer)
    query_end = Column(Integer)
    subject_start = Column(Integer)
    subject_end = Column(Integer)
    evalue = Column(Float, nullable=False)
    bitscore = Column(Float, nullable=False)
    query_length = Column(Integer)
    subject_length = Column(Integer)
    query_coverage = Column(Float)
    subject_coverage = Column(Float)

    sample = relationship("Sample", back_populates="hits")
    vf_entry = relationship("VirulenceFactorEntry", back_populates="hits",
                            foreign_keys=[reference_id])
    amr_entry = relationship("AMREntry", back_populates="hits",
                             foreign_keys=[amr_reference_id])

    __table_args__ = (
        Index("ix_hit_sample_type", "sample_id", "hit_type"),
    )


class ClassificationResult(Base):
    __tablename__ = "classification_results"

    id = Column(Integer, primary_key=True, autoincrement=True)
    sample_id = Column(Integer, ForeignKey("samples.id"), nullable=False, index=True)
    category = Column(String(64), nullable=False)
    gene_count = Column(Integer, default=0)
    total_hits = Column(Integer, default=0)
    mean_identity = Column(Float)
    mean_gene_coverage = Column(Float)      # mean fraction of reference gene covered
    # Abundance. TPM was removed: it is defined for RNA-seq transcript pools and
    # the previous implementation additionally rescaled it within each category,
    # making categories and samples mutually incomparable. See AUDIT_FINDINGS F9.
    read_count = Column(Integer, default=0)
    rpk = Column(Float)                     # reads per kb of reference gene
    rpkm = Column(Float)                    # ... per million sample reads
    reads_per_kb_per_gb = Column(Float)     # ... per Gb sequenced (preferred)
    # Sample-level risk band, denormalised onto every category row of that sample so a
    # single query returns it. It is NOT a per-category tier: all rows for one sample
    # hold the same value, and grouping by category to compare risk is meaningless.
    risk_level = Column(String(32))         # Low, Medium, High, Critical
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    sample = relationship("Sample", back_populates="classifications")

    __table_args__ = (
        Index("ix_class_sample_cat", "sample_id", "category"),
    )


# ── Ground truth evaluation table ────────────────────────────────────────────

class EvaluationResult(Base):
    """Per-category recall from Test 4 (ground truth GFF comparison)."""

    __tablename__ = "evaluation_results"

    id = Column(Integer, primary_key=True, autoincrement=True)
    sample_id = Column(Integer, ForeignKey("samples.id"), nullable=False, index=True)
    category = Column(String(64), nullable=False)
    expected_count = Column(Integer, default=0)   # genes in GFF annotation
    found_count = Column(Integer, default=0)       # genes detected by pipeline
    recall = Column(Float, default=0.0)            # found / expected
    missed_genes = Column(JSON, nullable=True)     # list of gene names missed
    found_genes = Column(JSON, nullable=True)      # list of gene names found
    failure_reason = Column(String(64), nullable=True)
    created_at = Column(DateTime, default=lambda: datetime.now(timezone.utc))

    sample = relationship("Sample", back_populates="evaluations")

    __table_args__ = (
        Index("ix_eval_sample_cat", "sample_id", "category"),
    )


# ── Engine / session factory ─────────────────────────────────────────────────

def get_engine(url: str = DATABASE_URL):
    return create_engine(url, echo=False, future=True)


def get_session_factory(url: str = DATABASE_URL):
    engine = get_engine(url)
    return sessionmaker(bind=engine, expire_on_commit=False)


def init_db(url: str = DATABASE_URL):
    engine = get_engine(url)
    Base.metadata.create_all(engine)
    return engine
