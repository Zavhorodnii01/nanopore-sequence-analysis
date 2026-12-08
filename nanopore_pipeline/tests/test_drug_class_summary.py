"""Drug-class annotation stored for each CARD gene (``AROOntology.summarise``).

``summarise`` is what the database seeding stores for every CARD entry: the list of drug
classes, the antibiotics and the primary drug class used for tabulation and for the
resistance part of the score. ``test_reference_parsers.py`` checks ``drug_classes`` and the
roll-up on the shipped ontology, and is skipped where that file is absent. These tests use
a small ontology written here, so they run everywhere, and they check the summary itself:

* drug classes come from ``confers_resistance_to_drug_class`` (ARO:2000001), never from
  ``confers_resistance_to_antibiotic`` (ARO:2000000);
* a class asserted on a gene family is inherited by its members;
* sibling classes roll up to their common class; unrelated classes are "Multidrug".
"""

from __future__ import annotations

import pytest

from nanopore_pipeline.db.reference_parsers import AROOntology

OBO = "http://purl.obolibrary.org/obo/"


def _cls(aro: str, label: str, parents=(), classes=(), antibiotics=()) -> str:
    body = [f"    <rdfs:label>{label}</rdfs:label>"]
    body += [f'    <rdfs:subClassOf rdf:resource="{OBO}{p}"/>' for p in parents]
    for prop, targets in (("ARO_2000001", classes), ("ARO_2000000", antibiotics)):
        for t in targets:
            body.append(
                "    <rdfs:subClassOf><owl:Restriction>"
                f'<owl:onProperty rdf:resource="{OBO}{prop}"/>'
                f'<owl:someValuesFrom rdf:resource="{OBO}{t}"/>'
                "</owl:Restriction></rdfs:subClassOf>")
    return f'  <owl:Class rdf:about="{OBO}{aro}">\n' + "\n".join(body) + "\n  </owl:Class>"


ONTOLOGY = "\n".join([
    '<?xml version="1.0"?>',
    '<rdf:RDF xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#" '
    'xmlns:rdfs="http://www.w3.org/2000/01/rdf-schema#" '
    'xmlns:owl="http://www.w3.org/2002/07/owl#" xmlns:obo="http://purl.obolibrary.org/obo/">',
    _cls("ARO_1000003", "antibiotic molecule"),
    _cls("ARO_0000044", "beta-lactam antibiotic", parents=["ARO_1000003"]),
    _cls("ARO_3000007", "penicillin beta-lactam", parents=["ARO_0000044"]),
    _cls("ARO_0000032", "cephalosporin", parents=["ARO_0000044"]),
    _cls("ARO_0000051", "tetracycline antibiotic", parents=["ARO_1000003"]),
    _cls("ARO_0000064", "ampicillin", parents=["ARO_3000007"]),
    _cls("ARO_3999001", "geneA", classes=["ARO_3000007"], antibiotics=["ARO_0000064"]),
    _cls("ARO_3999002", "geneB", classes=["ARO_3000007", "ARO_0000032"]),
    _cls("ARO_3999003", "geneC", classes=["ARO_3000007", "ARO_0000051"]),
    _cls("ARO_3999010", "family F", classes=["ARO_0000051"]),
    _cls("ARO_3999004", "geneD", parents=["ARO_3999010"]),
    "</rdf:RDF>",
])


@pytest.fixture(scope="module")
def onto(tmp_path_factory) -> AROOntology:
    path = tmp_path_factory.mktemp("aro") / "aro.owl"
    path.write_text(ONTOLOGY)
    return AROOntology.from_owl(path)


def test_drug_classes_come_from_the_drug_class_relation(onto):
    s = onto.summarise("ARO:3999001")
    assert s["drug_classes"] == ["penicillin beta-lactam"]
    assert s["antibiotics"] == ["ampicillin"]
    assert s["primary_drug_class"] == "penicillin beta-lactam"


def test_a_class_asserted_on_the_family_is_inherited(onto):
    s = onto.summarise("ARO:3999004")
    assert s["drug_classes"] == ["tetracycline antibiotic"]
    assert s["primary_drug_class"] == "tetracycline antibiotic"


def test_sibling_classes_roll_up_to_their_common_class(onto):
    s = onto.summarise("ARO:3999002")
    assert s["drug_classes"] == ["cephalosporin", "penicillin beta-lactam"]
    assert s["primary_drug_class"] == "beta-lactam antibiotic"


def test_classes_from_unrelated_branches_are_multidrug(onto):
    s = onto.summarise("ARO:3999003")
    assert s["drug_classes"] == ["penicillin beta-lactam", "tetracycline antibiotic"]
    assert s["primary_drug_class"] == "Multidrug"
