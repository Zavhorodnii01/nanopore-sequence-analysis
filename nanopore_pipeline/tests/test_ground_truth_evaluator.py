"""Tests for `GroundTruthEvaluator` — the module that produces recall figures.

Recall is a validation claim, so these tests are mostly about what must NOT be counted
as agreement. The substring rule this module used before F27 reported 100% recall on the
project's MRSA run where exact matching gives 58.3%, by scoring 73 undetected genes as
found. The gene names used below are real names taken from the project's own reference
tables, so the collisions being asserted are collisions that actually occur.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import pytest

from nanopore_pipeline.classifier.ground_truth_evaluator import (
    GroundTruthEvaluator, normalise_gene_name,
)


@dataclass
class FakeProfile:
    """Minimal stand-in for CategoryProfile — the evaluator reads only these two."""
    category: str
    gene_names: list[str] = field(default_factory=list)


@pytest.fixture()
def evaluator():
    return GroundTruthEvaluator()


class TestNormaliseGeneName:
    def test_case_and_surrounding_whitespace_are_ignored(self):
        # VFDB and CARD disagree on capitalisation for the same locus (LpeA/lpeA).
        assert normalise_gene_name("  LpeA ") == normalise_gene_name("lpea")

    def test_punctuation_is_preserved_because_it_is_meaningful(self):
        # APH(3')-Ia and APH(3'')-Ia are distinct aminoglycoside phosphotransferases;
        # stripping punctuation would merge them.
        assert normalise_gene_name("APH(3')-Ia") != normalise_gene_name("APH(3'')-Ia")

    def test_distinct_determinants_sharing_a_prefix_stay_distinct(self):
        assert normalise_gene_name("AAC(6')-Ia") != normalise_gene_name("AAC(6')-Iaa")


class TestExactMatchingPreventsInflatedRecall:
    def test_prefix_relative_is_not_counted_as_found(self, evaluator):
        """The F27 case: a detected gene must not vouch for its longer relatives."""
        profiles = [FakeProfile("Multidrug", ["AAC(6')-Ia"])]
        truth = {"Multidrug": ["AAC(6')-Ia", "AAC(6')-Iaa", "AAC(6')-Iad"]}

        report = evaluator.evaluate(truth, profiles, "s")

        category = report.categories[0]
        assert category.found_genes == ["AAC(6')-Ia"]
        assert set(category.missed_genes) == {"AAC(6')-Iaa", "AAC(6')-Iad"}
        assert report.overall_recall == pytest.approx(1 / 3)

    def test_short_name_does_not_match_every_gene_containing_it(self, evaluator):
        """2,585 reference names are <=4 characters, so this was the worst case."""
        profiles = [FakeProfile("Exotoxin", ["chpA", "bsaK"])]
        truth = {"Exotoxin": ["SSA", "chpA"]}

        report = evaluator.evaluate(truth, profiles, "s")

        category = report.categories[0]
        assert category.found_genes == ["chpA"]
        assert category.missed_genes == ["SSA"]

    def test_detected_gene_longer_than_expected_is_not_a_match(self, evaluator):
        """The old rule matched in both directions, so this direction inflated too."""
        profiles = [FakeProfile("Multidrug", ["PC1_blaZ"])]
        truth = {"Multidrug": ["blaZ"]}

        report = evaluator.evaluate(truth, profiles, "s")

        assert report.categories[0].found_genes == []
        assert report.overall_recall == 0.0


class TestCuratedAliases:
    def test_alias_permits_a_match_and_records_it(self, evaluator):
        profiles = [FakeProfile("Multidrug", ["PC1_blaZ"])]
        truth = {"Multidrug": ["blaZ"]}

        report = evaluator.evaluate(
            truth, profiles, "s", aliases={"blaz": "PC1_blaZ"},
        )

        category = report.categories[0]
        assert category.found_genes == ["blaZ"]
        # The match is asserted by curation, not measured, so it must be visible.
        assert category.alias_matches == {"blaZ": "PC1_blaZ"}
        assert report.alias_matched_count == 1

    def test_alias_reliance_is_disclosed_in_the_summary(self, evaluator):
        profiles = [FakeProfile("Multidrug", ["PC1_blaZ"])]
        report = evaluator.evaluate(
            {"Multidrug": ["blaZ"]}, profiles, "s", aliases={"blaz": "PC1_blaZ"},
        )
        assert "curated alias table" in report.summary_table()

    def test_alias_to_an_undetected_gene_is_still_a_miss(self, evaluator):
        """An alias may not manufacture a detection that never happened."""
        profiles = [FakeProfile("Multidrug", ["mecA"])]
        report = evaluator.evaluate(
            {"Multidrug": ["blaZ"]}, profiles, "s", aliases={"blaz": "PC1_blaZ"},
        )
        assert report.categories[0].missed_genes == ["blaZ"]
        assert report.alias_matched_count == 0


class TestRecallArithmetic:
    def test_overall_recall_is_gene_weighted_not_category_averaged(self, evaluator):
        """A one-gene category must not outweigh a ten-gene one."""
        profiles = [FakeProfile("A", ["g1"]), FakeProfile("B", [])]
        truth = {"A": ["g1"], "B": [f"h{i}" for i in range(9)]}

        report = evaluator.evaluate(truth, profiles, "s")

        # Gene-weighted: 1 of 10. A per-category mean would report 50%.
        assert report.overall_recall == pytest.approx(0.1)

    def test_empty_annotation_reports_zero_rather_than_raising(self, evaluator):
        report = evaluator.evaluate({}, [], "s")
        assert report.overall_recall == 0.0
        assert report.summary_table()

    def test_category_with_no_annotated_genes_is_flagged(self, evaluator):
        report = evaluator.evaluate({"A": []}, [FakeProfile("A", ["x"])], "s")
        assert report.categories[0].failure_reason == "no_annotation"
        assert report.categories[0].recall == 0.0


class TestFailureReasons:
    @pytest.mark.parametrize(
        "detected, expected_reason",
        [
            (["g1", "g2"], "all_found"),
            ([], "not_detected"),
            (["unrelatedGene"], "gene_name_mismatch"),
            (["g1"], "partial_detection"),
        ],
    )
    def test_reason_matches_documented_taxonomy(self, evaluator, detected, expected_reason):
        report = evaluator.evaluate(
            {"A": ["g1", "g2"]}, [FakeProfile("A", detected)], "s",
        )
        assert report.categories[0].failure_reason == expected_reason

    def test_per_gene_reason_distinguishes_empty_category_from_mismatch(self, evaluator):
        empty = evaluator.evaluate({"A": ["g1"]}, [FakeProfile("A", [])], "s")
        assert empty.categories[0].per_gene_failures == {"g1": "category_not_detected"}

        mismatch = evaluator.evaluate({"A": ["g1"]}, [FakeProfile("A", ["other"])], "s")
        assert mismatch.categories[0].per_gene_failures == {"g1": "name_mismatch"}

    def test_summary_states_what_recall_means(self, evaluator):
        """The number must not travel without its qualifier."""
        report = evaluator.evaluate({"A": ["g1"]}, [FakeProfile("A", ["g1"])], "s")
        assert "not a sensitivity benchmark" in report.summary_table()

    def test_detailed_table_lists_missed_genes_with_reasons(self, evaluator):
        report = evaluator.evaluate({"A": ["g1", "g2"]}, [FakeProfile("A", ["g1"])], "s")
        table = report.detailed_error_table()
        assert "g2" in table and "name_mismatch" in table

    def test_detailed_table_says_so_when_nothing_was_missed(self, evaluator):
        report = evaluator.evaluate({"A": ["g1"]}, [FakeProfile("A", ["g1"])], "s")
        assert "All expected genes were detected" in report.detailed_error_table()


class TestPerCategoryRecall:
    """The recall field of each category: found expected genes / expected genes.

    The tests above check ``overall_recall``, which recomputes from the counts. This checks
    the per-category ``recall`` that the summary table prints, with more expected genes
    than detected ones, so a denominator taken from the detected side would give a
    different number.
    """

    def test_denominator_is_the_number_of_expected_genes(self, evaluator):
        profiles = [FakeProfile("Adherence", ["fimA", "unrelatedX"])]
        truth = {"Adherence": ["fimA", "fimC", "fimD", "fimH"]}

        category = evaluator.evaluate(truth, profiles, "s").categories[0]

        assert (category.found_count, category.total_count) == (1, 4)
        assert category.recall == pytest.approx(0.25)
