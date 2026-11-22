"""Reference resolution of BLAST subject identifiers.

These tests exist because of docs/AUDIT_FINDINGS.md F18: alignment hits were stored
with a NULL reference foreign key because the raw BLAST subject id was compared
against columns holding bare accessions. Nothing errored — the hits simply stopped
existing as far as classification was concerned, and an MRSA genome carrying the whole
mec operon was reported as low risk with no resistance findings.

The pre-existing test fixtures seeded ``alignment_hits.subject_id`` with values that
already equalled the reference key, so the join succeeded in tests and failed only on
real BLAST output. Every identifier string used below is copied verbatim from the
databases shipped in ``data/`` or from the stored output of a real run, so the
fixtures cannot encode the mismatch away again.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from nanopore_pipeline.models.database import (
    AMREntry, VirulenceFactorEntry, get_session_factory, init_db,
)

from nanopore_pipeline.utils.accessions import (
    accession_for,
    aro_accession,
    vfdb_accession,
)

# Verbatim from data/vfdb/VFDB_setA_nt.fas and from alignment_hits after a real run.
REAL_VFDB_IDS = [
    ("VFG002420(gb|WP_000645781)", "VFG002420"),
    ("VFG001313(gb|WP_000728751)", "VFG001313"),
    ("VFG001297", "VFG001297"),
]

# Verbatim from data/card/nucleotide_fasta_protein_homolog_model.fasta.
# ARO:3000617 is mecA; ARO:3000215 is mecR1; ARO:3000124 is mecI. All three were
# present in the MRSA run's alignment output and none reached the classification.
REAL_CARD_IDS = [
    ("gb|K02551.1|+|240-1002|ARO:3002623|ANT(4')-Ia", "ARO:3002623"),
    ("gb|KC243783.1|+|0-2007|ARO:3000617|mecA", "ARO:3000617"),
    ("gb|CP000703.1|+|40848-42606|ARO:3000215|mecR1", "ARO:3000215"),
]


@pytest.fixture
def db_url(tmp_path: Path) -> str:
    return f"sqlite:///{tmp_path / 'test_accessions.db'}"


@pytest.mark.parametrize("sequence_id,expected", REAL_VFDB_IDS)
def test_vfdb_accession_extracted_from_real_headers(sequence_id: str, expected: str):
    assert vfdb_accession(sequence_id) == expected


@pytest.mark.parametrize("sequence_id,expected", REAL_CARD_IDS)
def test_aro_accession_extracted_from_real_headers(sequence_id: str, expected: str):
    assert aro_accession(sequence_id) == expected


def test_aro_underscore_form_normalised_to_colon_form():
    """The ontology writes ARO_3000617; the reference table stores ARO:3000617."""
    assert aro_accession("ARO_3000617") == "ARO:3000617"


def test_accession_absent_returns_none_rather_than_guessing():
    assert vfdb_accession("gb|K02551.1|+|240-1002") is None
    assert aro_accession("VFG002420(gb|WP_000645781)") is None
    assert vfdb_accession(None) is None


def test_unknown_hit_type_rejected():
    with pytest.raises(ValueError, match="Unknown hit_type"):
        accession_for("VFG002420", "PROTEIN")


class TestHitsResolveAgainstSeededReferences:
    """The join itself, against reference rows seeded the way the seeder seeds them."""

    def test_composite_vfdb_id_resolves_to_reference_row(self, db_url: str):
        init_db(db_url)
        session = get_session_factory(db_url)()
        try:
            session.add(VirulenceFactorEntry(
                vfdb_id="VFG002420",
                sequence_id="VFG002420(gb|WP_000645781)",
                gene_name="capA", product="capsular polysaccharide",
                organism="Staphylococcus aureus", category="Immune modulation",
                sequence="ATGC", seq_length=4,
            ))
            session.commit()

            # Exact sequence-id match, then accession fallback: both must find the row.
            exact = session.query(VirulenceFactorEntry).filter_by(
                sequence_id="VFG002420(gb|WP_000645781)").first()
            by_acc = session.query(VirulenceFactorEntry).filter_by(
                vfdb_id=vfdb_accession("VFG002420(gb|WP_000645781)")).first()
            assert exact is not None, "exact sequence-id lookup must resolve"
            assert by_acc is not None, "accession fallback must resolve"
            assert exact.id == by_acc.id
        finally:
            session.close()

    def test_truncated_card_id_cannot_match_but_accession_can(self, db_url: str):
        """card_id is the header truncated to 64 chars, so it must not be the join key.

        This is the AMR half of F18: 0 of 24 resistance hits resolved, because every
        CARD header is longer than the column that was being compared against it.
        """
        full_header = "gb|KC243783.1|+|0-2007|ARO:3000617|mecA [Staphylococcus aureus]"
        init_db(db_url)
        session = get_session_factory(db_url)()
        try:
            session.add(AMREntry(
                card_id=full_header[:64],
                sequence_id=full_header,
                gene_name="mecA", aro_accession="ARO:3000617", aro_name="mecA",
                drug_class="penam", drug_classes=["penam"], antibiotics=[],
                resistance_mechanism="antibiotic target replacement",
                sequence="ATGC", seq_length=4,
            ))
            session.commit()

            blast_subject = "gb|KC243783.1|+|0-2007|ARO:3000617|mecA"
            assert session.query(AMREntry).filter_by(
                card_id=blast_subject).first() is None, \
                "the old join key must not match — that was the defect"
            resolved = session.query(AMREntry).filter_by(
                aro_accession=aro_accession(blast_subject)).first()
            assert resolved is not None, "mecA must resolve via its ARO accession"
            assert resolved.gene_name == "mecA"
        finally:
            session.close()
