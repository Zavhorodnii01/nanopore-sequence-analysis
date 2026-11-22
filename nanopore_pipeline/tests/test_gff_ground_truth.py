"""Tests for GFF3 ground-truth construction.

The expected set this module builds is the denominator of every recall figure the
project reports. A name wrongly admitted here inflates the expected set and depresses
recall for a reason unrelated to the pipeline's sensitivity, so these tests are about
what must NOT enter the denominator as much as what must.

Regression cover for F30: `match_to_categories` previously tested
`keyword in gene_name + " " + product`, admitting any reference gene name that
appeared as a substring of any annotation word.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from config import settings

from nanopore_pipeline.utils.gff_parser import GFFGroundTruth

MRSA_GFF = Path("data/samples/mrsa_reference.gff")
requires_mrsa_gff = pytest.mark.skipif(
    not MRSA_GFF.exists(), reason=f"MRSA annotation not present at {MRSA_GFF}"
)


def _gff(tmp_path: Path, rows: list[tuple[str, str]]) -> Path:
    """Write a minimal GFF3 whose column 9 carries the given gene/product pairs."""
    lines = ["##gff-version 3"]
    for i, (gene, product) in enumerate(rows, start=1):
        attrs = []
        if gene:
            attrs.append(f"gene={gene}")
        if product:
            attrs.append(f"product={product}")
        attrs.append(f"ID=cds{i}")
        lines.append(
            f"chr1\tRefSeq\tCDS\t{i * 100}\t{i * 100 + 90}\t.\t+\t0\t" + ";".join(attrs)
        )
    p = tmp_path / "test.gff"
    p.write_text("\n".join(lines) + "\n")
    return p


class TestSubstringMatchesAreRejected:
    """The F30 defect, case by case, using the real collisions it produced."""

    def test_short_gene_name_does_not_match_a_longer_word(self, tmp_path):
        """`ace` (an adhesin) must not match `n-acetyltransferase`."""
        gff = _gff(tmp_path, [("metX", "homoserine o-acetyltransferase metx")])
        gt = GFFGroundTruth().build(gff, {"Adherence": ["ace"]}, {})
        assert gt == {}, f"substring match admitted: {gt}"

    def test_toxin_does_not_match_antitoxin(self, tmp_path):
        """`tox` must not match `antitoxin` — the opposite biological meaning."""
        gff = _gff(tmp_path, [("", "spr1629 family repressor/antitoxin")])
        gt = GFFGroundTruth().build(gff, {"Exotoxin": ["tox"]}, {})
        assert gt == {}, f"antitoxin admitted as a toxin: {gt}"

    def test_product_free_text_is_not_searched(self, tmp_path):
        """A determinant named only in prose is not name-level evidence.

        The annotation here describes a beta-lactam sensor in its product text. The
        expected set must not gain `mecR1` from prose: nomenclature lives in the
        gene/Name/locus_tag keys.
        """
        gff = _gff(tmp_path, [("someGene", "beta-lactam sensor/signal transducer mecr1")])
        gt = GFFGroundTruth().build(gff, {}, {"beta-lactam": ["mecR1"]})
        assert gt == {}, f"product text admitted a name: {gt}"

    def test_exact_name_still_matches(self, tmp_path):
        """The rule must not be so strict that nothing matches at all.

        `parse_gff` lowercases the annotation's gene name, so the label returned here
        is lowercase regardless of how the annotation cased it.
        """
        gff = _gff(tmp_path, [("mecA", "penicillin-binding protein 2a")])
        gt = GFFGroundTruth().build(gff, {}, {"beta-lactam": ["mecA"]})
        assert gt == {"beta-lactam": ["meca"]}

    def test_match_is_case_insensitive_via_shared_normaliser(self, tmp_path):
        """Case variants are the same gene; the evaluator normalises identically.

        The annotation cases it `MECA`, the reference database `mecA`; both sides pass
        through `normalise_gene_name`, so they agree.
        """
        gff = _gff(tmp_path, [("MECA", "penicillin-binding protein 2a")])
        gt = GFFGroundTruth().build(gff, {}, {"beta-lactam": ["mecA"]})
        assert gt == {"beta-lactam": ["meca"]}, gt

    def test_unnamed_feature_cannot_enter_the_expected_set(self, tmp_path):
        """An unnamed feature is not evidence that a determinant is present."""
        gff = _gff(tmp_path, [("", "hypothetical protein")])
        gt = GFFGroundTruth().build(gff, {"Adherence": ["hypothetical protein"]}, {})
        assert gt == {}, gt


@requires_mrsa_gff
class TestOnTheRealAnnotation:
    """Pins the measured effect of F30 on the annotation the project ships."""

    def test_expected_set_is_a_small_fraction_of_the_genome(self):
        """A denominator approaching the genome size is the F30 signature.

        Under the substring rule this claimed 1,644 of 4,567 named genes (36%) as
        expected virulence factors, which is not biologically plausible for
        S. aureus. Exact matching admits far fewer. The bound is loose so a database
        refresh does not fail the test, but it is far below the broken behaviour.
        """
        parser = GFFGroundTruth()
        genes = parser.parse_gff(MRSA_GFF)
        named = {g["gene_name"] for g in genes if g["gene_name"]}
        assert len(named) > 1000, f"annotation looks truncated: {len(named)} named genes"

        import sqlite3

        db = Path(str(settings.DATABASE_URL).replace("sqlite:///", ""))
        if not db.exists():
            pytest.skip(f"reference database not present at {db}")
        conn = sqlite3.connect(db)
        cur = conn.cursor()
        cur.execute("SELECT category, gene_name FROM virulence_factors WHERE gene_name IS NOT NULL")
        vf: dict[str, list[str]] = {}
        for cat, gene in cur.fetchall():
            vf.setdefault(cat, []).append(gene)
        if not vf:
            pytest.skip("virulence_factors table is empty; references not loaded")

        gt = parser.match_to_categories(genes, vf)
        distinct = {g for v in gt.values() for g in v}
        fraction = len(distinct) / len(named)
        assert fraction < 0.10, (
            f"{len(distinct)}/{len(named)} ({fraction:.1%}) of named genes claimed as "
            "expected VFs — substring matching has regressed (F30)"
        )
