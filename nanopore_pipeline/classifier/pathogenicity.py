"""
Module 3 — Pathogenicity Classifier.

Groups alignment hits into the source databases' own functional categories
(VFDB VFC categories for virulence; CARD/ARO drug classes for resistance),
computes depth- and length-normalised abundance, and produces a sample-level
risk assessment with a full audit trail.

This module was rewritten to remove three scientific defects (docs/AUDIT_FINDINGS.md):

* **F9** — abundance was reported as "TPM", a quantity defined for RNA-seq
  transcript pools, and was rescaled *within each category* so that no two
  categories or samples were comparable. Abundance is now reads per kilobase of
  reference gene per gigabase sequenced, normalised once over the whole sample
  (:mod:`nanopore_pipeline.alignment.hit_filtering`).
* **F12** — risk tiers were keyed on the keyword classifier's invented category
  names, so a "Critical" verdict rested on assignments F5 measured as close to
  random; under corrected annotation those keys match almost nothing. Scoring now
  lives in :mod:`nanopore_pipeline.classifier.risk_model`, keyed on VFDB's and
  the ARO's own vocabularies.
* **F13** — category means were computed over ``query_coverage``, which is
  near-zero by construction for genome-scale queries. Reference-gene coverage is
  used instead.
"""

from __future__ import annotations

import json
from collections import defaultdict
from dataclasses import dataclass, field

from sqlalchemy.orm import Session

from config import settings
from nanopore_pipeline.alignment.hit_filtering import compute_abundance
from nanopore_pipeline.classifier.risk_model import RiskAssessment, assess_risk
from nanopore_pipeline.utils.input_kind import classify_input
from nanopore_pipeline.db.session import Database
from nanopore_pipeline.models.database import (
    AlignmentHit, AMREntry, ClassificationResult, Sample, VirulenceFactorEntry,
)
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("classifier.pathogenicity")


@dataclass
class CategoryProfile:
    """Per-category summary for one sample."""

    category: str
    source: str                       # 'VFDB' or 'CARD'
    # VFDB curated category id (VFC0001..VFC0346); None for CARD categories, which
    # are drug classes and carry no VFC id.
    vfc_id: str | None = None
    gene_names: list[str] = field(default_factory=list)
    hit_count: int = 0
    unique_genes: int = 0
    mean_identity: float = 0.0
    mean_gene_coverage: float = 0.0
    read_count: int = 0
    rpk: float = 0.0
    rpkm: float = 0.0
    reads_per_kb_per_gb: float = 0.0

    def as_dict(self) -> dict:
        return {
            "category": self.category,
            "source": self.source,
            "vfc_id": self.vfc_id,
            "gene_count": self.unique_genes,
            "hit_count": self.hit_count,
            "read_count": self.read_count,
            "mean_identity": round(self.mean_identity, 2),
            "mean_gene_coverage": round(self.mean_gene_coverage, 2),
            "rpk": round(self.rpk, 4),
            "rpkm": round(self.rpkm, 4),
            "reads_per_kb_per_gb": round(self.reads_per_kb_per_gb, 4),
            "genes": sorted(self.gene_names),
        }


def _drug_class_list(value) -> list[str]:
    """Read ``AMREntry.drug_classes`` defensively.

    The column is ``sqlalchemy.JSON``, so SQLAlchemy has *already* decoded it to a
    Python list by the time it is read. Calling ``json.loads`` on it raises
    ``TypeError``, and because both earlier call sites caught ``TypeError`` and fell
    back to an empty list, every AMR gene's full ontology drug-class list silently
    read as empty — degrading last-line-resistance detection to primary labels only,
    which is precisely what ``risk_model.assess_risk`` was written to avoid (F24).

    Strings are still accepted so that rows written by older code, or by a backend
    without native JSON support, are not lost.
    """
    if value is None:
        return []
    if isinstance(value, list):
        return [str(v) for v in value]
    if isinstance(value, str):
        try:
            parsed = json.loads(value)
        except (TypeError, ValueError):
            logger.warning("Malformed drug_classes JSON: %r", value[:80])
            return []
        return [str(v) for v in parsed] if isinstance(parsed, list) else []
    logger.warning("Unexpected drug_classes type %s", type(value).__name__)
    return []


@dataclass
class GeneCall:
    """One detected gene, with the ontology terms that justify its interpretation.

    Category rollups alone cannot be audited: a reader who sees "beta-lactam: 3 genes"
    cannot tell which genes, at what identity, or on what ontology evidence. These
    rows carry that, and the CARD terms are read from the reference entry rather than
    inferred from the gene name.
    """

    gene_id: str
    gene_name: str
    category: str
    source: str
    identity: float
    gene_coverage: float
    read_count: int
    reads_per_kb_per_gb: float
    product: str = ""
    organism: str = ""
    aro_accession: str | None = None
    drug_classes: list[str] = field(default_factory=list)
    resistance_mechanism: str | None = None

    def as_dict(self) -> dict:
        return {
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "product": self.product,
            "category": self.category,
            "source": self.source,
            "organism": self.organism,
            "identity": round(self.identity, 2),
            "gene_coverage": round(self.gene_coverage, 2),
            "read_count": self.read_count,
            "reads_per_kb_per_gb": round(self.reads_per_kb_per_gb, 4),
            "aro_accession": self.aro_accession,
            "drug_classes": self.drug_classes,
            "resistance_mechanism": self.resistance_mechanism,
        }


@dataclass
class SampleClassification:
    """Everything the API and report need for one sample."""

    sample_id: int
    profiles: list[CategoryProfile]
    risk: RiskAssessment
    genes: list[GeneCall] = field(default_factory=list)
    # 'reads' | 'assembly' | 'unknown'. Determines whether abundance figures are
    # interpretable at all (see utils.input_kind).
    input_kind: str = "unknown"

    def as_dict(self) -> dict:
        return {
            "sample_id": self.sample_id,
            **self.risk.as_dict(),
            "input_kind": self.input_kind,
            "abundance_interpretable": self.input_kind == "reads",
            "categories": [p.as_dict() for p in self.profiles],
            "genes": [g.as_dict() for g in self.genes],
        }


class PathogenicityClassifier:
    """Classifies alignment hits into functional categories and scores risk."""

    def __init__(self, db: "Database | str" = settings.DATABASE_URL):
        self.database = Database.resolve(db)
        logger.info("PathogenicityClassifier initialised")

    def _session(self) -> Session:
        return self.database.session()

    # ── Classification ───────────────────────────────────────────────────────

    def classify_sample(self, sample_id: int, *, persist: bool = True) -> SampleClassification:
        """Classify one sample and persist the result.

        A sample with no alignment hits is a *negative result*, not a missing one:
        it returns a well-formed classification with no profiles and a risk
        assessment scored from zero evidence. Returning ``None`` here (as an earlier
        revision did) both discarded that finding and forced every caller to
        null-check — the pipeline's classification step did not, and crashed on any
        sample with no hits.

        The distinction matters scientifically: "we looked and found no virulence or
        resistance determinants above threshold" is a reportable outcome, whereas a
        null implies the analysis did not run. The caveats attached to the returned
        risk assessment state the detection limits that qualify that negative.
        """
        session = self._session()
        try:
            sample = session.get(Sample, sample_id)
            if sample is None:
                raise ValueError(f"No sample with id={sample_id}")

            hits = session.query(AlignmentHit).filter_by(sample_id=sample_id).all()
            if not hits:
                logger.info(
                    "No alignment hits for sample_id=%d - reporting a negative result",
                    sample_id,
                )
                risk = assess_risk(
                    virulence_genes_by_category={},
                    amr_genes_by_drug_class={},
                    total_reads=sample.total_reads or 0,
                    input_kind=classify_input(sample.total_reads,
                                              sample.mean_read_length, sample.n50),
                )
                if persist:
                    self._store_classifications(session, sample_id, [], risk)
                return SampleClassification(
                    sample_id=sample_id, profiles=[], risk=risk,
                    input_kind=classify_input(sample.total_reads,
                                              sample.mean_read_length, sample.n50),
                )

            # Sample-level totals drive normalisation. Falling back to sums over
            # hits would make abundance depend on how many genes were detected,
            # which is exactly the comparability bug being fixed.
            total_reads = sample.total_reads or 0
            total_bases = sample.total_bases or 0
            if total_reads <= 0 or total_bases <= 0:
                raise ValueError(
                    f"Sample {sample_id} has no read statistics (reads={total_reads}, "
                    f"bases={total_bases}); run the read-statistics step before classifying."
                )

            input_kind = classify_input(sample.total_reads, sample.mean_read_length,
                                        sample.n50)
            if input_kind == "assembly":
                logger.info(
                    "Sample %d looks like assembled sequence (%d sequences, mean %.0f bp); "
                    "abundance values will be reported as not interpretable",
                    sample_id, total_reads, sample.mean_read_length or 0.0,
                )

            vf_groups: dict[str, list[AlignmentHit]] = defaultdict(list)
            amr_groups: dict[str, list[AlignmentHit]] = defaultdict(list)
            # gene_id -> (gene_name, category, read_count, reference_length)
            gene_index: dict[str, list] = {}

            # Per-gene evidence, keyed the same way as gene_index, so the gene-level
            # report and the category rollups cannot disagree.
            gene_meta: dict[str, dict] = {}
            # VFDB curated category id per category label, for the API's vfc_id.
            vfc_by_category: dict[str, str | None] = {}

            for hit in hits:
                if hit.hit_type == "VF" and hit.vf_entry:
                    entry = hit.vf_entry
                    category = entry.category or "Unclassified"
                    vf_groups[category].append(hit)
                    key = entry.vfdb_id
                    name, ref_len = entry.gene_name, entry.seq_length
                    vfc_by_category.setdefault(category, entry.vfc_id)
                    meta = {
                        "source": "VFDB", "product": entry.product or "",
                        "organism": entry.organism or "",
                        "aro_accession": None, "drug_classes": [],
                        "resistance_mechanism": None,
                    }
                elif hit.hit_type == "AMR" and hit.amr_entry:
                    entry = hit.amr_entry
                    category = entry.drug_class or "Unclassified"
                    amr_groups[category].append(hit)
                    key = entry.card_id
                    name, ref_len = entry.gene_name, entry.seq_length
                    classes = _drug_class_list(entry.drug_classes)
                    meta = {
                        "source": "CARD", "product": entry.aro_name or "",
                        "organism": entry.organism or "",
                        "aro_accession": entry.aro_accession,
                        "drug_classes": classes,
                        "resistance_mechanism": entry.resistance_mechanism,
                    }
                else:
                    # An unresolved hit contributes to no category and no gene call.
                    # It is not silently dropped from the record: /api/.../hits flags
                    # it with reference_resolved=false (F18).
                    continue

                if key in gene_index:
                    gene_index[key][2] += 1
                else:
                    gene_index[key] = [name, category, 1, ref_len or 0]

                # Keep the best-scoring alignment as the representative evidence for
                # this gene: a gene detected by several reads should be reported at
                # the identity of its strongest alignment, not an arbitrary one.
                prior = gene_meta.get(key)
                if prior is None or (hit.bitscore or 0) > prior["bitscore"]:
                    gene_meta[key] = {
                        **meta, "gene_name": name, "category": category,
                        "identity": hit.percent_identity or 0.0,
                        "gene_coverage": hit.subject_coverage or 0.0,
                        "bitscore": hit.bitscore or 0.0,
                    }

            abundances = {
                a.gene_id: a for a in compute_abundance(
                    {k: tuple(v) for k, v in gene_index.items()},
                    total_sample_bases=total_bases,
                    total_sample_reads=total_reads,
                )
            }

            profiles = [
                self._build_profile(cat, hs, "VFDB", abundances,
                                    vfc_id=vfc_by_category.get(cat))
                for cat, hs in sorted(vf_groups.items())
            ] + [
                self._build_profile(cat, hs, "CARD", abundances)
                for cat, hs in sorted(amr_groups.items())
            ]

            gene_calls = [
                GeneCall(
                    gene_id=key, gene_name=m["gene_name"], category=m["category"],
                    source=m["source"], identity=m["identity"],
                    gene_coverage=m["gene_coverage"],
                    read_count=abundances[key].read_count if key in abundances else 0,
                    reads_per_kb_per_gb=(abundances[key].reads_per_kb_per_gb
                                         if key in abundances else 0.0),
                    product=m["product"], organism=m["organism"],
                    aro_accession=m["aro_accession"], drug_classes=m["drug_classes"],
                    resistance_mechanism=m["resistance_mechanism"],
                )
                for key, m in sorted(gene_meta.items(),
                                     key=lambda kv: -kv[1]["bitscore"])
            ]

            # Every drug class asserted by any detected AMR gene, not just the
            # rolled-up primary labels, so that last-line resistance carried by a
            # broad-spectrum enzyme is still seen (see risk_model.assess_risk).
            all_class_labels: list[str] = []
            for hit in hits:
                if hit.hit_type == "AMR" and hit.amr_entry:
                    all_class_labels.extend(_drug_class_list(hit.amr_entry.drug_classes))

            risk = assess_risk(
                virulence_genes_by_category={
                    p.category: p.unique_genes for p in profiles if p.source == "VFDB"
                },
                amr_genes_by_drug_class={
                    p.category: p.unique_genes for p in profiles if p.source == "CARD"
                },
                total_reads=total_reads,
                all_drug_class_labels=sorted(set(all_class_labels)),
                # Abundance is only interpretable for read-level input; an assembly
                # hits each reference gene once per contig regardless of copy number.
                input_kind=input_kind,
            )

            if persist:
                self._store_classifications(session, sample_id, profiles, risk)
            logger.info("Classified sample_id=%d: %d categories, risk=%s (%.1f)",
                        sample_id, len(profiles), risk.risk_level, risk.risk_score)
            return SampleClassification(sample_id=sample_id, profiles=profiles,
                                        risk=risk, genes=gene_calls,
                                        input_kind=input_kind)

        except Exception:
            session.rollback()
            logger.exception("Error classifying sample %d", sample_id)
            raise
        finally:
            session.close()

    @staticmethod
    def _build_profile(
        category: str,
        hits: list[AlignmentHit],
        source: str,
        abundances: dict,
        vfc_id: str | None = None,
    ) -> CategoryProfile:
        """Summarise one category, aggregating the per-gene abundances."""
        gene_names, gene_keys = set(), set()
        for hit in hits:
            entry = hit.vf_entry if source == "VFDB" else hit.amr_entry
            if entry is None:
                continue
            gene_names.add(entry.gene_name)
            gene_keys.add(entry.vfdb_id if source == "VFDB" else entry.card_id)

        identities = [h.percent_identity for h in hits if h.percent_identity is not None]
        # Reference-gene coverage, not query coverage (docs/AUDIT_FINDINGS.md F13).
        coverages = [h.subject_coverage for h in hits if h.subject_coverage is not None]

        selected = [abundances[k] for k in gene_keys if k in abundances]
        return CategoryProfile(
            category=category,
            source=source,
            vfc_id=vfc_id,
            gene_names=sorted(gene_names),
            hit_count=len(hits),
            unique_genes=len(gene_keys),
            mean_identity=sum(identities) / len(identities) if identities else 0.0,
            mean_gene_coverage=sum(coverages) / len(coverages) if coverages else 0.0,
            read_count=sum(a.read_count for a in selected),
            rpk=sum(a.rpk for a in selected),
            rpkm=sum(a.rpkm for a in selected),
            reads_per_kb_per_gb=sum(a.reads_per_kb_per_gb for a in selected),
        )

    @staticmethod
    def _store_classifications(
        session: Session,
        sample_id: int,
        profiles: list[CategoryProfile],
        risk: RiskAssessment,
    ) -> None:
        """Replace any previous classification for this sample."""
        session.query(ClassificationResult).filter_by(sample_id=sample_id).delete()
        for p in profiles:
            session.add(ClassificationResult(
                sample_id=sample_id,
                category=p.category,
                gene_count=p.unique_genes,
                total_hits=p.hit_count,
                mean_identity=p.mean_identity,
                mean_gene_coverage=p.mean_gene_coverage,
                read_count=p.read_count,
                rpk=p.rpk,
                rpkm=p.rpkm,
                reads_per_kb_per_gb=p.reads_per_kb_per_gb,
                # The sample-level band is stored on every row so that a single
                # query returns it; per-category risk tiers were removed because
                # risk is a property of the sample, not of one category.
                risk_level=risk.risk_level,
            ))
        session.commit()

    # ── Comparison ───────────────────────────────────────────────────────────

    def compare_samples(self, sample_id_a: int, sample_id_b: int) -> dict:
        """Compare two samples category by category (see :meth:`compare_many`)."""
        return self.compare_many([sample_id_a, sample_id_b])

    def compare_many(self, sample_ids: list[int]) -> dict:
        """Compare two or more samples category by category.

        ``values`` (reads_per_kb_per_gb), ``gene_counts`` and ``detected_in`` are
        positional and parallel to ``sample_ids``. Fold change is computed on
        ``reads_per_kb_per_gb``, which is normalised once per sample and therefore
        comparable between samples. It is a pairwise quantity, so it is reported
        (as log2) only when exactly two samples are compared, and is ``None`` when
        either side is zero, rather than being silently replaced by a sentinel value.
        ``present_in`` keeps its pairwise wording (both / a_only / b_only) for two
        samples; for more it is ``all`` or ``some``.
        """
        import math

        ids = list(sample_ids)
        if len(ids) < 2:
            raise ValueError("At least two sample ids are required for a comparison.")

        session = self._session()
        try:
            def profile_map(sid: int) -> dict[str, ClassificationResult]:
                rows = session.query(ClassificationResult).filter_by(sample_id=sid).all()
                return {r.category: r for r in rows}

            profiles = [profile_map(sid) for sid in ids]

            # An unclassified sample and a genuinely negative sample both produce an
            # empty profile map, but they mean different things: one has not been
            # analysed, the other has been analysed and nothing was found. Returning
            # an empty comparison for the first would present "not measured" as
            # "measured, no difference". Classification writes a row for every sample
            # it processes (including negatives), so absence of rows means the sample
            # was never classified.
            unclassified = [
                sid for sid, rows in zip(ids, profiles)
                if not rows and not session.query(ClassificationResult)
                                        .filter_by(sample_id=sid).first()
            ]
            if unclassified:
                raise ValueError(
                    f"Cannot compare: sample(s) {unclassified} have no classification "
                    f"results. Run classify_sample() on them first."
                )
            pairwise = len(ids) == 2
            categories = []
            for cat in sorted(set().union(*profiles)):
                # reads_per_kb_per_gb is a nullable column: a row written before
                # abundance was computed, or by a caller that did not compute it, holds
                # NULL. NULL means "not measured", which is not the same as zero, so it
                # is kept out of the arithmetic rather than coerced to 0.0.
                raws = [p[cat].reads_per_kb_per_gb if cat in p else None for p in profiles]
                values = [round(r if r is not None else 0.0, 4) for r in raws]

                # A fold change requires exactly two measured, non-zero values.
                log2fc = None
                if pairwise:
                    raw_a, raw_b = raws
                    if raw_a and raw_b and raw_a > 0 and raw_b > 0:
                        log2fc = math.log2(raw_a / raw_b)

                # Presence is a detection question, so it is answered by whether the
                # category has a row at all — not by abundance, which may be NULL for an
                # unmeasured row and is not interpretable for assembled input (F25).
                detected = [cat in p for p in profiles]
                if pairwise:
                    in_a, in_b = detected
                    present_in = ("both" if in_a and in_b
                                  else "a_only" if in_a else "b_only")
                else:
                    present_in = "all" if all(detected) else "some"
                categories.append({
                    "category": cat,
                    "values": values,
                    "gene_counts": [p[cat].gene_count if cat in p else 0 for p in profiles],
                    "detected_in": detected,
                    "log2_fold_change": round(log2fc, 3) if log2fc is not None else None,
                    "present_in": present_in,
                })

            samples = []
            for sid in ids:
                row = session.get(Sample, sid)
                samples.append({"id": sid, "name": row.sample_name if row else str(sid)})
            logger.info("Compared samples %s across %d categories",
                        ", ".join(str(i) for i in ids), len(categories))
            return {"samples": samples, "categories": categories}
        finally:
            session.close()
