"""Tests for reads-vs-assembly detection and the caveats that depend on it.

The behaviour under test is a scientific claim, not a formatting preference: for
assembled input, alignment counts do not measure depth, so abundance figures must not
be presented and the low-depth caveat must not be emitted.
"""

from __future__ import annotations

from nanopore_pipeline.classifier.risk_model import assess_risk
from nanopore_pipeline.utils.input_kind import (
    abundance_is_interpretable,
    classify_input,
)


class TestClassifyInput:
    def test_single_large_contig_is_an_assembly(self):
        # data/samples/mrsa_reference.fasta: one 2.9 Mb contig, total_reads = 1.
        assert classify_input(1, 2_902_619.0, 2_902_619) == "assembly"

    def test_nanopore_reads_are_reads(self):
        assert classify_input(16_685, 3_900.0, 5_100) == "reads"

    def test_ultra_long_reads_are_still_reads(self):
        # Individual ONT reads can exceed 100 kb; the mean stays far below the cutoff,
        # which is why the threshold is on the mean rather than on the maximum.
        assert classify_input(50_000, 22_000.0, 45_000) == "reads"

    def test_multi_contig_draft_assembly_is_an_assembly(self):
        # Mean dragged down by short contigs, but few sequences and a long N50.
        assert classify_input(60, 45_000.0, 200_000) == "assembly"

    def test_missing_statistics_are_reported_as_unknown_not_guessed(self):
        assert classify_input(None, None) == "unknown"
        assert classify_input(0, 0.0) == "unknown"
        assert classify_input(1000, None) == "unknown"

    def test_abundance_only_interpretable_for_reads(self):
        assert abundance_is_interpretable("reads") is True
        assert abundance_is_interpretable("assembly") is False
        # 'unknown' is not a licence to present abundance as quantitative.
        assert abundance_is_interpretable("unknown") is False


class TestAssemblyCaveats:
    def _caveats(self, **kwargs) -> list[str]:
        # Both maps are {label: number of distinct genes}, not gene-name sets.
        return assess_risk(
            virulence_genes_by_category={"Exotoxin": 3},
            amr_genes_by_drug_class={"penicillin beta-lactam": 2},
            **kwargs,
        ).caveats

    def test_assembly_does_not_claim_low_sequencing_depth(self):
        text = " ".join(self._caveats(total_reads=1, input_kind="assembly"))
        assert "Low sequencing depth" not in text
        assert "1 reads" not in text

    def test_assembly_states_abundance_is_not_interpretable(self):
        text = " ".join(self._caveats(total_reads=1, input_kind="assembly"))
        assert "not" in text and "interpretable" in text
        assert "presence/absence" in text

    def test_assembly_warns_that_absence_is_weak_evidence(self):
        text = " ".join(self._caveats(total_reads=1, input_kind="assembly"))
        assert "plasmid" in text or "lost during assembly" in text

    def test_read_level_input_keeps_the_depth_caveat(self):
        text = " ".join(self._caveats(total_reads=500, input_kind="reads"))
        assert "Low sequencing depth (500 reads)" in text

    def test_deep_read_input_gets_neither_caveat(self):
        text = " ".join(self._caveats(total_reads=2_000_000, input_kind="reads"))
        assert "Low sequencing depth" not in text
        assert "assembled sequence" not in text

    def test_unknown_input_kind_preserves_prior_behaviour(self):
        # Default must not silently change results for callers that pass no input_kind.
        assert self._caveats(total_reads=500) == self._caveats(
            total_reads=500, input_kind="unknown"
        )

    def test_homology_caveat_is_always_present(self):
        for kind in ("reads", "assembly", "unknown"):
            text = " ".join(self._caveats(total_reads=1000, input_kind=kind))
            assert "Homology-based detection" in text
