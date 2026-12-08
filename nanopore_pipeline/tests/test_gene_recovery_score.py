"""Recovery and agreement of the gene-recovery and titration experiments (run_gene_recovery.score).

These two numbers are printed in the thesis (tab:gene_recovery, tab:titration_genes,
tab:titration_seeds):

* recovery (recall) = reference genes found / reference genes (the truth set);
* agreement (precision) = reference genes found / genes the arm reported.

A gene is the pair (database, gene id), so the same id from VFDB and from CARD are two
different genes. The examples are asymmetric (4 reference genes, 5 reported) so that
swapping the two denominators changes the result.
"""

from __future__ import annotations

import run_gene_recovery


def arm(genes, categories=()):
    return {"genes": [list(g) for g in genes], "categories": [list(c) for c in categories]}


TRUTH = arm(
    genes=[("VFDB", "VFG001"), ("VFDB", "VFG002"), ("VFDB", "VFG003"), ("CARD", "ARO:3000001")],
    categories=[("VFDB", "Adherence"), ("VFDB", "Exotoxin"), ("CARD", "tetracycline antibiotic")],
)
READS = arm(
    genes=[("VFDB", "VFG001"), ("VFDB", "VFG002"), ("CARD", "ARO:3000001"),
           ("VFDB", "VFG900"), ("CARD", "ARO:3000999")],
    categories=[("VFDB", "Adherence"), ("CARD", "tetracycline antibiotic")],
)


class TestGeneLevel:
    def test_counts(self):
        g = run_gene_recovery.score(READS, TRUTH)["gene"]
        assert (g["truth"], g["found"], g["true_pos"]) == (4, 5, 3)

    def test_recovery_is_found_reference_genes_over_reference_genes(self):
        assert run_gene_recovery.score(READS, TRUTH)["gene"]["recall"] == 0.75

    def test_agreement_is_found_reference_genes_over_reported_genes(self):
        assert run_gene_recovery.score(READS, TRUTH)["gene"]["precision"] == 0.6

    def test_missed_and_extra_lists(self):
        g = run_gene_recovery.score(READS, TRUTH)["gene"]
        assert g["missed"] == [["VFDB", "VFG003"]]
        assert g["extra"] == [["CARD", "ARO:3000999"], ["VFDB", "VFG900"]]

    def test_resistance_genes_are_matched_like_virulence_genes(self):
        only_card = arm(genes=[("CARD", "ARO:3000001")])
        g = run_gene_recovery.score(only_card, TRUTH)["gene"]
        assert g["true_pos"] == 1 and g["precision"] == 1.0

    def test_same_id_from_another_database_is_not_a_match(self):
        wrong_db = arm(genes=[("CARD", "VFG001")])
        g = run_gene_recovery.score(wrong_db, TRUTH)["gene"]
        assert g["true_pos"] == 0 and g["recall"] == 0.0


class TestCategoryLevel:
    def test_category_recovery_and_agreement(self):
        c = run_gene_recovery.score(READS, TRUTH)["category"]
        assert (c["true_pos"], c["recall"], c["precision"]) == (2, round(2 / 3, 4), 1.0)


class TestEmptySets:
    def test_nothing_reported_gives_zero_recovery_and_no_agreement(self):
        g = run_gene_recovery.score(arm(genes=[]), TRUTH)["gene"]
        assert g["recall"] == 0.0 and g["precision"] is None

    def test_empty_truth_gives_no_recovery(self):
        g = run_gene_recovery.score(READS, arm(genes=[]))["gene"]
        assert g["recall"] is None and g["precision"] == 0.0
