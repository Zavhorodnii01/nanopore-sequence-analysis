"""Regression tests for reading `AMREntry.drug_classes` (docs/AUDIT_FINDINGS.md F24).

`drug_classes` is a `sqlalchemy.JSON` column, so it is already a Python list when
read. Two call sites called `json.loads` on it inside `except (TypeError, ValueError)`,
so every gene's full ontology class list silently read as empty, and
`risk_model.assess_risk` fell back to primary drug-class labels only — defeating the
broad-spectrum-enzyme case it was written for.

These tests pin the decode helper and assert the end-to-end consequence: the full
class list must reach risk scoring.
"""

from __future__ import annotations

import pytest

from nanopore_pipeline.classifier.pathogenicity import _drug_class_list
from nanopore_pipeline.classifier.risk_model import assess_risk


class TestDecodeHelper:
    def test_already_decoded_list_passes_through(self):
        """The real database path: SQLAlchemy hands back a list, not a string."""
        assert _drug_class_list(["carbapenem", "cephalosporin"]) == [
            "carbapenem", "cephalosporin"]

    def test_json_string_is_still_accepted(self):
        """Rows written by older code stored a JSON string; those must not be lost."""
        assert _drug_class_list('["glycopeptide"]') == ["glycopeptide"]

    def test_none_is_empty(self):
        assert _drug_class_list(None) == []

    def test_malformed_string_is_empty_not_raising(self):
        assert _drug_class_list("not json") == []

    def test_scalar_json_is_not_treated_as_a_class(self):
        """A bare JSON scalar is not a class list and must not become ['1']."""
        assert _drug_class_list("1") == []

    def test_values_are_coerced_to_str(self):
        assert _drug_class_list([1, "carbapenem"]) == ["1", "carbapenem"]


class TestLastLineDetectionDependsOnFullList:
    """The reason the bug mattered: primary label alone hides last-line resistance."""

    def test_primary_label_alone_misses_carbapenem_resistance(self):
        """A broad-spectrum enzyme labelled 'cephalosporin' also confers carbapenem R.

        With only the primary label, no last-line class is found. This is the
        degraded behaviour the swallowed TypeError produced.
        """
        degraded = assess_risk(
            virulence_genes_by_category={},
            amr_genes_by_drug_class={"cephalosporin": 1},
            total_reads=1000,
        )
        assert degraded.last_line_classes == []

    def test_full_ontology_list_detects_it(self):
        full = assess_risk(
            virulence_genes_by_category={},
            amr_genes_by_drug_class={"cephalosporin": 1},
            total_reads=1000,
            all_drug_class_labels=["cephalosporin", "carbapenem", "penam"],
        )
        assert full.last_line_classes == ["carbapenem"]
        assert full.risk_score > 0

    def test_full_list_scores_at_least_as_high_as_the_degraded_call(self):
        kwargs = dict(virulence_genes_by_category={},
                      amr_genes_by_drug_class={"cephalosporin": 1},
                      total_reads=1000)
        degraded = assess_risk(**kwargs)
        full = assess_risk(**kwargs,
                           all_drug_class_labels=["cephalosporin", "carbapenem"])
        assert full.risk_score >= degraded.risk_score
