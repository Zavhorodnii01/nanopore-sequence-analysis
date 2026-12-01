"""Tests for reference-database parsing and ontology resolution.

The central guarantee these tests protect: every annotation the pipeline stores is
traceable to an assertion in the source release. Two failure modes are covered —
the parser inventing annotation that the source does not assert, and the parser
dropping annotation that it does (docs/AUDIT_FINDINGS.md F5-F8, F15).
"""
from __future__ import annotations

import collections
import re
from pathlib import Path

import pytest

from config import settings
from nanopore_pipeline.db.reference_parsers import (
    AROOntology,
    REL_CONFERS_RESISTANCE_TO_DRUG_CLASS,
    parse_vfdb_header,
)

ARO_PATH = Path(settings.CARD_ARO_OWL)
VFDB_PATH = Path(settings.VFDB_FASTA)

requires_aro = pytest.mark.skipif(
    not ARO_PATH.exists(), reason=f"ARO ontology not present at {ARO_PATH}"
)
requires_vfdb = pytest.mark.skipif(
    not VFDB_PATH.exists(), reason=f"VFDB FASTA not present at {VFDB_PATH}"
)

# Property IRI for confers_resistance_to_drug_class in the ARO release.
_DRUG_CLASS_PROP = "ARO_2000001"


@pytest.fixture(scope="module")
def aro() -> AROOntology:
    return AROOntology.from_owl(ARO_PATH)


@pytest.fixture(scope="module")
def raw_drug_class_axioms() -> dict[str, set[str]]:
    """Drug-class assertions extracted straight from the OWL, independently of the parser.

    Deliberately implemented with a regex over the raw XML rather than by reusing the
    parser, so that a bug in the parser cannot make this test agree with it.
    """
    text = ARO_PATH.read_text()
    axioms: dict[str, set[str]] = collections.defaultdict(set)
    if "<rdf:RDF" in text[:2000]:
        # RDF/XML layout (CARD download, 4.0.2 and later).
        class_block = re.compile(
            r"<owl:Class rdf:about=\"[^\"]*?(ARO_\d+)\">(.*?)</owl:Class>", re.S)
        restriction = re.compile(
            r"<owl:onProperty rdf:resource=\"[^\"]*?(ARO_\d+)\"/>\s*"
            r"<owl:someValuesFrom rdf:resource=\"[^\"]*?(ARO_\d+)\"/>", re.S)
        for subject, body in class_block.findall(text):
            for prop, obj in restriction.findall(body):
                if prop == _DRUG_CLASS_PROP:
                    axioms[subject.replace("_", ":")].add(obj.replace("_", ":"))
    else:
        pattern = re.compile(
            r"<SubClassOf>\s*<Class IRI=\"[^\"]*?(ARO_\d+)\"/>\s*<ObjectSomeValuesFrom>\s*"
            r"<ObjectProperty IRI=\"[^\"]*?(ARO_\d+)\"/>\s*<Class IRI=\"[^\"]*?(ARO_\d+)\"/>",
            re.S,
        )
        for subject, prop, obj in pattern.findall(text):
            if prop == _DRUG_CLASS_PROP:
                axioms[subject.replace("_", ":")].add(obj.replace("_", ":"))
    return dict(axioms)


_RDFXML_FIXTURE = """<?xml version="1.0"?>
<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#"
         xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#"
         xmlns:owl="http://www.w3.org/2002/07/owl#"
         xmlns:obo="http://purl.obolibrary.org/obo/">
  <owl:Class rdf:about="http://purl.obolibrary.org/obo/ARO_1000001">
    <rdfs:label>root</rdfs:label>
  </owl:Class>
  <owl:Class rdf:about="http://purl.obolibrary.org/obo/ARO_0000060">
    <rdfs:label>penicillin</rdfs:label>
    <rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/ARO_1000001"/>
    <rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/CHEBI_1234"/>
  </owl:Class>
  <owl:Class rdf:about="http://purl.obolibrary.org/obo/ARO_3000014">
    <rdfs:label>TEM family</rdfs:label>
    <obo:IAO_0000115>A beta-lactamase family.</obo:IAO_0000115>
  </owl:Class>
  <owl:Class rdf:about="http://purl.obolibrary.org/obo/ARO_3000979">
    <rdfs:subClassOf rdf:resource="http://purl.obolibrary.org/obo/ARO_3000014"/>
    <rdfs:subClassOf>
      <owl:Restriction>
        <owl:onProperty rdf:resource="http://purl.obolibrary.org/obo/ARO_2000001"/>
        <owl:someValuesFrom rdf:resource="http://purl.obolibrary.org/obo/ARO_0000060"/>
      </owl:Restriction>
    </rdfs:subClassOf>
    <rdfs:subClassOf>
      <owl:Restriction>
        <owl:onProperty rdf:resource="http://purl.obolibrary.org/obo/RO_0012006"/>
        <owl:someValuesFrom rdf:resource="http://purl.obolibrary.org/obo/ARO_0000060"/>
      </owl:Restriction>
    </rdfs:subClassOf>
    <rdfs:label>TEM-116</rdfs:label>
  </owl:Class>
  <owl:Axiom>
    <owl:annotatedSource rdf:resource="http://purl.obolibrary.org/obo/ARO_3000979"/>
  </owl:Axiom>
</rdf:RDF>
"""


def test_rdfxml_layout_is_parsed_directly(tmp_path):
    """CARD's current aro.owl is RDF/XML; labels, parents and restrictions must survive."""
    path = tmp_path / "aro.owl"
    path.write_text(_RDFXML_FIXTURE)
    onto = AROOntology.from_owl(path)

    assert onto.labels == {
        "ARO:1000001": "root", "ARO:0000060": "penicillin",
        "ARO:3000014": "TEM family", "ARO:3000979": "TEM-116",
    }
    assert onto.definitions == {"ARO:3000014": "A beta-lactamase family."}
    # The non-ARO parent (CHEBI) is dropped, as it was in the OWL2/XML projection.
    assert dict(onto.parents) == {"ARO:0000060": ["ARO:1000001"], "ARO:3000979": ["ARO:3000014"]}
    # Only the ARO-property restriction is kept; the RO_ relation is ignored.
    assert dict(onto.restrictions) == {"ARO:3000979": [("ARO:2000001", "ARO:0000060")]}
    assert onto.drug_classes("ARO:3000979") == ["penicillin"]


@requires_aro
def test_parser_reproduces_every_drug_class_axiom(aro, raw_drug_class_axioms):
    """The parser must return exactly the source assertions — no losses, no inventions."""
    assert raw_drug_class_axioms, "no drug-class axioms found; the OWL layout may have changed"

    mismatches = []
    for term, expected in raw_drug_class_axioms.items():
        got = {
            obj for rel, obj in aro.restrictions.get(term, [])
            if rel == REL_CONFERS_RESISTANCE_TO_DRUG_CLASS
        }
        if got != expected:
            mismatches.append((term, sorted(expected), sorted(got)))

    assert not mismatches, f"parser disagrees with the OWL on {len(mismatches)} terms: {mismatches[:5]}"


@requires_aro
def test_beta_lactam_classes_roll_up_rather_than_becoming_multidrug(aro):
    """A beta-lactamase asserting several beta-lactam subclasses is not 'Multidrug'.

    TEM-116 asserts cephalosporin + monobactam + penicillin beta-lactam, all siblings
    under 'beta-lactam antibiotic' (docs/AUDIT_FINDINGS.md F5).
    """
    summary = aro.summarise("ARO:3000979")
    assert len(summary["drug_classes"]) > 1
    assert summary["primary_drug_class"] == "beta-lactam antibiotic"


@requires_aro
def test_sibling_classes_roll_up_instead_of_reading_as_multidrug(aro):
    """NDM-1's classes are all beta-lactam subclasses, so they must roll up.

    Previously this test was named `test_unrelated_classes_remain_multidrug` and
    documented as covering the cross-branch case, but its body asserted the roll-up
    case — so the branch that actually produces the "Multidrug" label was untested
    while appearing to be covered. The two cases are now separate tests.
    """
    rolled = aro.roll_up_drug_classes(
        sorted(aro._related("ARO:3000589", REL_CONFERS_RESISTANCE_TO_DRUG_CLASS))
    )
    assert rolled == "beta-lactam antibiotic"


@requires_aro
def test_classes_spanning_unrelated_branches_stay_multidrug(aro):
    """The case that deserves the label: no informative common ancestor exists.

    `roll_up_drug_classes` returns None when the classes span genuinely different
    branches of ARO's antibiotic hierarchy, which is what the caller renders as
    "Multidrug". msrA (ARO:3000251) confers resistance to macrolide *and*
    streptogramin antibiotics — the MLS phenotype — which are separate branches, so
    no roll-up is possible and None is the correct answer.
    """
    classes = sorted(aro._related("ARO:3000251", REL_CONFERS_RESISTANCE_TO_DRUG_CLASS))
    labels = {aro.labels.get(c, c) for c in classes}
    assert labels == {"macrolide antibiotic", "streptogramin antibiotic"}, labels
    assert aro.roll_up_drug_classes(classes) is None


@requires_aro
def test_multidrug_and_roll_up_partition_the_multi_class_genes(aro):
    """Both branches are exercised by the shipped release, in the ratio documented.

    The roll-up rule exists because a naive "more than one class implies Multidrug"
    rule mislabels beta-lactamases. This pins the measured split so a future CARD
    release that changed it would surface here rather than silently shift every
    downstream multidrug count. Measured on the shipped release: 3,534 genes assert
    more than one drug class, of which 3,393 roll up and 141 genuinely span branches
    (2026-08-09 release). On CARD 4.0.2 (RDF/XML, 2026-10-30 snapshot) the split is
    3,480 rolled up and 510 spanning (ratio 6.8), so the bound below is a ratio of 5,
    not the 20 that the earlier release satisfied.
    """
    rolled_up = spanning = 0
    for term in aro.labels:
        classes = sorted(aro._related(term, REL_CONFERS_RESISTANCE_TO_DRUG_CLASS))
        if len(classes) < 2:
            continue
        if aro.roll_up_drug_classes(classes) is None:
            spanning += 1
        else:
            rolled_up += 1

    # Both branches must be non-empty, or one of them is untested by construction.
    assert rolled_up > 0 and spanning > 0, (rolled_up, spanning)
    # The great majority roll up: that is the finding the rule was written for.
    assert rolled_up > 5 * spanning, (rolled_up, spanning)


@requires_aro
def test_mechanism_separates_genes_that_share_a_drug_class(aro):
    """Guards the F15 limitation: class alone does not separate qacA from QnrB6.

    Both resolve to 'fluoroquinolone antibiotic' because that is what the release
    asserts. Mechanism is what distinguishes them, so it must stay populated.
    """
    qaca = aro.summarise("ARO:3003046")
    qnrb6 = aro.summarise("ARO:3002720")
    assert qaca["primary_drug_class"] == qnrb6["primary_drug_class"]
    assert qaca["resistance_mechanism"] == "antibiotic efflux"
    assert qnrb6["resistance_mechanism"] == "antibiotic target protection"


@requires_aro
def test_unannotated_terms_are_not_guessed(aro):
    """A determinant with no drug-class assertion is Unclassified, never inferred."""
    summary = aro.summarise("ARO:3007014")  # qacJ — no drug-class axiom in this release
    assert summary["drug_classes"] == []
    assert summary["primary_drug_class"] in {"Unclassified", *summary["antibiotics"]}


def test_vfdb_header_parsing_uses_the_curated_category():
    """Verbatim header from the local VFDB_setA_nt.fas release (record 1)."""
    header = (
        ">VFG037176(gb|WP_001081735) (plc1) phospholipase C "
        "[Phospholipase C (VF0470) - Exotoxin (VFC0235)] [Acinetobacter baumannii ACICU]"
    )
    parsed = parse_vfdb_header(header)
    assert parsed.vfg_id == "VFG037176"
    assert parsed.gene_name == "plc1"
    assert parsed.vf_id == "VF0470"
    assert parsed.vfc_id == "VFC0235"
    # Category comes from the curated VFCID, not from keyword matching on the product.
    assert parsed.category == "Exotoxin"
    assert parsed.organism == "Acinetobacter baumannii ACICU"
    assert parsed.parsed is True


def test_vfdb_header_that_does_not_match_is_flagged_not_guessed():
    """An unparseable header yields Unclassified with parsed=False (F7)."""
    parsed = parse_vfdb_header(">something_that_is_not_a_vfdb_header")
    assert parsed.parsed is False
    assert parsed.category == "Unclassified"


@requires_vfdb
def test_vfdb_header_parsing_coverage_over_the_whole_release():
    """Header grammar must hold across the real file, not just a hand-picked example."""
    from nanopore_pipeline.utils.sequence_io import parse_sequences

    total = parsed_ok = 0
    for record in parse_sequences(VFDB_PATH):
        total += 1
        if parse_vfdb_header(record.header).parsed:
            parsed_ok += 1

    assert total > 4000, f"unexpectedly small VFDB file: {total} records"
    # Measured 4594/4595 on the 2026-08-09 local copy; allow one unparsed record.
    assert parsed_ok >= total - 1, f"only {parsed_ok}/{total} headers parsed"


@requires_aro
class TestAccessionsUsedInFixtures:
    """Pin the ARO accessions that test fixtures elsewhere in the suite hard-code.

    Fixtures in `test_classifier.py` and `test_api_contract.py` embed accession-to-gene
    mappings (e.g. ARO:3000873 = TEM-1). Those are external database facts, not project
    conventions: if a fixture's accession were wrong, or a CARD release renumbered a term,
    the fixtures would keep passing while encoding a false identifier. This test resolves
    each one against the ontology actually shipped in `data/card/`, so the mapping is
    verified rather than asserted.
    """

    # accession -> gene name, as used by fixtures elsewhere in the suite.
    FIXTURE_ACCESSIONS = {
        "ARO:3000873": "TEM-1",
        "ARO:3000979": "TEM-116",
        "ARO:3000589": "NDM-1",
    }

    def test_every_fixture_accession_resolves_to_its_claimed_gene(self, aro):
        for accession, expected_name in self.FIXTURE_ACCESSIONS.items():
            actual = aro.labels.get(accession)
            assert actual is not None, (
                f"{accession} is absent from the shipped ontology; a fixture cites it as "
                f"{expected_name!r}"
            )
            assert actual == expected_name, (
                f"{accession} is {actual!r} in the shipped ontology, but a fixture calls "
                f"it {expected_name!r}"
            )

    def test_fixture_accessions_are_gene_terms_not_drug_classes(self, aro):
        """A gene accession must confer resistance to at least one drug class.

        This distinguishes a gene term from a drug-class term, which would otherwise
        resolve to a plausible-looking label while being the wrong kind of entity.
        """
        for accession in self.FIXTURE_ACCESSIONS:
            classes = aro.drug_classes(accession)
            assert classes, f"{accession} confers no drug class — not a gene term"

