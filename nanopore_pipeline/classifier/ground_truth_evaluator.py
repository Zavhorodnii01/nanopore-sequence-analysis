"""
Ground Truth Evaluator
======================
Compares pipeline-detected genes against a known GFF annotation (ground truth)
to compute per-category recall and identify WHERE in the pipeline genes were missed.

Used for Test 4 (MRSA RefSeq reference) where we know exactly what genes are
present in the genome.

Per-category failure reasons actually returned by `_classify_failure`:
  - "no_annotation"      : the annotation lists no genes for this category
  - "all_found"          : every annotated gene in the category was detected
  - "not_detected"       : the pipeline produced no genes at all in this category
  - "gene_name_mismatch" : the pipeline detected genes here, but none of the annotated
                           names matched them
  - "partial_detection"  : some annotated genes matched, others did not

Note on what these do NOT distinguish. The evaluator compares *names* — the annotation
against the pipeline's output. It cannot see whether a miss was caused by the gene being
absent from VFDB/CARD (a database gap), by BLAST finding nothing, or by a hit being
removed at the identity/coverage filter, because none of those states reach this module.
Attributing a miss to a specific pipeline stage requires the alignment output and the
reference tables; `per_gene_failures` therefore reports only the two states that are
observable here ("category_not_detected" / "name_mismatch").
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("classifier.ground_truth_evaluator")


def normalise_gene_name(name: str) -> str:
    """Return a comparison key for a gene name: trimmed and case-folded, nothing more.

    Recall is a validation claim, so the matching rule that produces it must not invent
    agreement. This deliberately does NOT strip punctuation and does NOT do substring
    matching (see F27):

    * Substring matching is unbounded in both directions. Measured against this
      project's own reference tables (9,574 distinct gene names), it makes 7,738 pairs
      of *different* determinants compare equal — ``AAC(6')-Ia`` matches ``AAC(6')-Iaa``,
      ``AAC(6')-Iad`` and 10 further distinct enzymes, and 2,585 names are four
      characters or fewer, so short names match almost anything containing them. On the
      pipeline's own MRSA run it scored 73 undetected genes as found, reporting 100%
      recall where exact matching gives 58.3%.
    * Stripping punctuation is also unsafe here: it merges ``APH(3')-Ia`` with
      ``APH(3'')-Ia``, which are distinct aminoglycoside phosphotransferases.

    Case folding alone merges only 4 name pairs across those 9,574 names, and all 4 are
    genuine case variants of one gene (``LpeA``/``lpeA``), so it adds no false agreement.

    Genuine synonyms (a locus tag versus a gene symbol, VFDB versus CARD naming) are
    real, but they are a curation problem, not a string problem: pass them explicitly
    via the ``aliases`` argument to ``evaluate`` so each one is visible and auditable.
    """
    return name.strip().casefold()


@dataclass
class CategoryEvaluation:
    category: str
    expected_genes: list[str]       # genes found in GFF annotation
    found_genes: list[str]          # genes detected by pipeline
    missed_genes: list[str]         # expected but not detected
    found_count: int = 0
    total_count: int = 0
    # found / total (0–1). Name-level agreement with the supplied annotation, NOT a
    # sensitivity benchmark: bounded by VFDB/CARD content and by naming agreement.
    recall: float = 0.0
    failure_reason: str = ""        # dominant failure mode for this category
    per_gene_failures: dict[str, str] = field(default_factory=dict)
    # {expected gene -> detected gene} for matches made only via a curated alias, so a
    # reader can see exactly which agreements were asserted rather than measured.
    alias_matches: dict[str, str] = field(default_factory=dict)


@dataclass
class EvaluationReport:
    sample_name: str
    categories: list[CategoryEvaluation] = field(default_factory=list)

    @property
    def overall_recall(self) -> float:
        """Gene-weighted recall across all categories.

        Weighted by gene count, not averaged over categories, so a category holding one
        annotated gene cannot count as much as one holding fifty. Returns 0.0 when the
        annotation is empty — there is nothing to recall, and 0.0 is reported rather
        than raising so a report over an empty annotation is still printable.
        """
        total = sum(c.total_count for c in self.categories)
        found = sum(c.found_count for c in self.categories)
        return found / total if total > 0 else 0.0

    @property
    def alias_matched_count(self) -> int:
        """Genes counted as found only because a curated alias said so.

        Reported separately so a reader can subtract asserted agreement from measured
        agreement; a large value means the recall figure rests on the alias table.
        """
        return sum(len(c.alias_matches) for c in self.categories)

    def summary_table(self) -> str:
        """Return a formatted console table."""
        lines = [
            f"\n{'Category':<30} {'Expected':>8} {'Found':>6} {'Recall':>8}  Failure",
            "-" * 68,
        ]
        for c in sorted(self.categories, key=lambda x: -x.recall):
            recall_pct = f"{c.recall * 100:.0f}%"
            lines.append(
                f"{c.category:<30} {c.total_count:>8} {c.found_count:>6} {recall_pct:>8}  {c.failure_reason}"
            )
        lines.append("-" * 68)
        overall = f"{self.overall_recall * 100:.0f}%"
        lines.append(f"{'OVERALL':<30} {sum(c.total_count for c in self.categories):>8} "
                     f"{sum(c.found_count for c in self.categories):>6} {overall:>8}")
        aliased = self.alias_matched_count
        if aliased:
            lines.append(f"  ({aliased} of the matches above came from the curated alias "
                         f"table, not from name agreement)")
        lines.append("  Recall = name-level agreement with the supplied annotation; "
                     "not a sensitivity benchmark.")
        return "\n".join(lines)

    def detailed_error_table(self) -> str:
        """Return a per-gene breakdown of missed genes and why they were missed."""
        lines = [
            f"\nMissed Gene Analysis",
            f"{'Category':<30} {'Missed Gene':<28} Failure Reason",
            "-" * 80,
        ]
        has_misses = False
        for c in sorted(self.categories, key=lambda x: x.recall):
            for gene, reason in sorted(c.per_gene_failures.items()):
                has_misses = True
                lines.append(f"{c.category:<30} {gene:<28} {reason}")
        if not has_misses:
            lines.append("  All expected genes were detected.")
        lines.append("-" * 80)
        return "\n".join(lines)


class GroundTruthEvaluator:
    """
    Compares pipeline ClassificationResult profiles against ground truth
    built from a GFF3 annotation file.
    """

    def evaluate(
        self,
        ground_truth: dict[str, list[str]],
        pipeline_profiles: list,          # list[CategoryProfile] from classifier
        sample_name: str,
        aliases: Optional[dict[str, str]] = None,
    ) -> EvaluationReport:
        """
        Args:
            ground_truth:      {category: [gene_names]} from GFFGroundTruth.build()
            pipeline_profiles: CategoryProfile objects from PipelineResult.profiles
            sample_name:       Used for labelling the report
            aliases:           Optional curated synonyms, {normalised expected name ->
                               detected name}. Matching is otherwise exact after
                               `normalise_gene_name`; an alias is the only permitted
                               non-exact match and each one is recorded on the
                               CategoryEvaluation so the report stays auditable.

        Returns:
            EvaluationReport with per-category recall and failure reasons

        Recall reported here is *name-level agreement against the supplied annotation*,
        not a benchmark of biological sensitivity: it is bounded by which genes VFDB and
        CARD contain at all, and by whether the annotation and the reference databases
        use the same names for the same locus.
        """
        # Index profiles by category for fast lookup
        detected: dict[str, list[str]] = {
            p.category: p.gene_names for p in pipeline_profiles
        }

        report = EvaluationReport(sample_name=sample_name)

        for category, expected_genes in ground_truth.items():
            found_in_pipeline = detected.get(category, [])

            # Match expected against detected gene names. See `normalise_gene_name`
            # and F27 for why this is exact-after-normalisation rather than substring.
            detected_index: dict[str, str] = {}
            for pg in found_in_pipeline:
                detected_index.setdefault(normalise_gene_name(pg), pg)

            found = []
            missed = []
            per_gene_failures: dict[str, str] = {}
            alias_hits: dict[str, str] = {}
            for expected_gene in expected_genes:
                key = normalise_gene_name(expected_gene)
                if key in detected_index:
                    found.append(expected_gene)
                    continue
                # An explicit, caller-supplied synonym is the ONLY permitted
                # non-exact match, so every such match is auditable.
                alias = aliases.get(key) if aliases else None
                alias_key = normalise_gene_name(alias) if alias else None
                if alias_key and alias_key in detected_index:
                    found.append(expected_gene)
                    alias_hits[expected_gene] = detected_index[alias_key]
                    continue
                missed.append(expected_gene)
                if not found_in_pipeline:
                    per_gene_failures[expected_gene] = "category_not_detected"
                else:
                    per_gene_failures[expected_gene] = "name_mismatch"

            found_count = len(found)
            total_count = len(expected_genes)
            recall = found_count / total_count if total_count > 0 else 0.0

            # Determine dominant failure reason
            failure_reason = self._classify_failure(
                category, found_count, total_count, found_in_pipeline
            )

            report.categories.append(CategoryEvaluation(
                category=category,
                expected_genes=expected_genes,
                found_genes=found,
                missed_genes=missed,
                found_count=found_count,
                total_count=total_count,
                recall=recall,
                failure_reason=failure_reason,
                per_gene_failures=per_gene_failures,
                alias_matches=alias_hits,
            ))

        logger.info(
            "Evaluation complete for '%s': overall recall=%.1f%%",
            sample_name, report.overall_recall * 100,
        )
        return report

    @staticmethod
    def _classify_failure(
        category: str,
        found: int,
        total: int,
        pipeline_genes: list[str],
    ) -> str:
        """Assign a human-readable failure reason for the category."""
        if total == 0:
            return "no_annotation"
        if found == total:
            return "all_found"
        if found == 0 and not pipeline_genes:
            return "not_detected"          # pipeline found nothing in this category
        if found == 0 and pipeline_genes:
            return "gene_name_mismatch"    # pipeline found something but names don't match
        if found < total:
            return "partial_detection"     # found some but not all
        return "unknown"
