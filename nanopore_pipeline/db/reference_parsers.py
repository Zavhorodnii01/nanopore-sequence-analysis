"""
Structured parsing and ontology-backed annotation of the reference databases.

Why this module exists
----------------------
The original pipeline assigned functional categories by searching for substrings
("ant", "aac", "van", "tem", ...) anywhere in the raw FASTA header. Measured on the
shipped database this placed 95.7% of CARD entries in "Other" and mis-assigned the
remainder: the fluoroquinolone-resistance gene *QnrB6* (ARO:3002720), the
beta-lactamase *TEM-116* (ARO:3000979) and the disinfectant efflux pump *qacA*
(ARO:3003046) were all filed as "Aminoglycoside Resistance", because "ant" and
"aac" occur as substrings of unrelated words.

Both source databases already publish curated, structured annotation in their
headers, and CARD publishes a full ontology. This module uses them:

* **VFDB** header grammar (Chen et al. 2005, 2016; Liu et al. 2019, 2022)::

      >VFG000123(gb|NP_123456) (geneName) product description
       [VF name (VF0123) - Category (VFC0001)] [Organism strain]

  The bracketed ``VFCxxxx`` identifier *is* VFDB's own curated category. There
  are 14 of them; using them removes the need to invent a category scheme.

* **CARD** header grammar (Alcock et al. 2023, NAR 51:D690-D699)::

      >gb|ACCESSION|strand|start-end|ARO:3000123|geneName [Organism]

  The ``ARO:`` accession is the primary key of the Antibiotic Resistance
  Ontology. Drug class is obtained by following the ``confers_resistance_to_drug_class``
  (ARO:2000001) and ``confers_resistance_to_antibiotic`` (ARO:2000000) relations
  through the ontology's ``subClassOf`` hierarchy, which is curated by the CARD
  team rather than guessed here.

Coverage measured on the frozen local copies (2026-08-09):

* VFDB: 4,594/4,595 records (100.0% to one decimal) parse and resolve to one of
  the 14 curated VFC categories; 1 record does not match the grammar and is
  labelled ``Unclassified`` rather than being guessed at. The ``(gb|ACC)`` field
  is absent in 119 records, so the regex treats it as optional — a strict regex
  requiring it parses only 4,476 (97.4%).
* CARD: 6,052/6,052 records parse and carry an ARO accession, of which 5,718
  (94.5%) resolve to a drug class and 5,905 (97.6%) to a drug class or specific
  antibiotic through the ontology; 6,042 (99.8%) resolve to a resistance
  mechanism.
"""

from __future__ import annotations

import logging
import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from dataclasses import dataclass, field
from functools import lru_cache
from pathlib import Path

logger = logging.getLogger(__name__)

# ─────────────────────────────────────────────────────────────────────────────
# VFDB
# ─────────────────────────────────────────────────────────────────────────────

# >VFG037573 (csuA) Csu pilus subunit CsuA [Csu fimbriae (VF0461) - Biofilm (VFC0271)] [Acinetobacter baumannii ACICU]
# >VFG000073(gb|NP_310741) (espF) ... [T3SS effectors (VF0592) - Effector delivery system (VFC0086)] [Escherichia coli O157:H7 Sakai]
_VFDB_HEADER = re.compile(
    r"^(?P<vfg>VFG\d+)"
    r"(?:\((?P<accession>[^)]*)\))?"          # the (gb|ACC) field is absent in 119/4595 records
    r"\s+\((?P<gene>[^)]*)\)"
    r"\s+(?P<product>.*?)"
    r"\s+\[(?P<vf_name>.*?)\s+\((?P<vf_id>VF\d+)\)"
    r"\s+-\s+(?P<category>.*?)\s+\((?P<vfc_id>VFC\d+)\)\]"
    r"\s+\[(?P<organism>.*)\]\s*$"
)

# VFDB's 14 curated categories, keyed by their stable VFCID.
VFDB_CATEGORIES: dict[str, str] = {
    "VFC0001": "Adherence",
    "VFC0083": "Invasion",
    "VFC0086": "Effector delivery system",
    "VFC0204": "Motility",
    "VFC0235": "Exotoxin",
    "VFC0251": "Exoenzyme",
    "VFC0258": "Immune modulation",
    "VFC0271": "Biofilm",
    "VFC0272": "Nutritional/Metabolic factor",
    "VFC0282": "Stress survival",
    "VFC0301": "Regulation",
    "VFC0315": "Post-translational modification",
    "VFC0325": "Antimicrobial activity/Competitive advantage",
    "VFC0346": "Others",
}


@dataclass(frozen=True)
class VFDBAnnotation:
    """Structured VFDB record annotation."""

    vfg_id: str
    gene_name: str
    product: str
    organism: str
    vf_id: str | None
    vf_name: str | None
    vfc_id: str | None
    category: str
    accession: str | None
    parsed: bool


def parse_vfdb_header(header: str) -> VFDBAnnotation:
    """Parse a VFDB ``setA`` nucleotide header into its curated fields.

    Falls back to a clearly-marked ``Unclassified`` annotation rather than
    guessing a category when the grammar does not match.
    """
    header = header.lstrip(">").strip()
    m = _VFDB_HEADER.match(header)
    if not m:
        vfg = header.split("(")[0].split()[0] if header else "unknown"
        logger.debug("VFDB header did not match grammar: %s", header[:120])
        return VFDBAnnotation(
            vfg_id=vfg, gene_name=vfg, product=header, organism="Unknown",
            vf_id=None, vf_name=None, vfc_id=None, category="Unclassified",
            accession=None, parsed=False,
        )
    vfc = m.group("vfc_id")
    return VFDBAnnotation(
        vfg_id=m.group("vfg"),
        gene_name=m.group("gene").strip(),
        product=m.group("product").strip(),
        organism=m.group("organism").strip(),
        vf_id=m.group("vf_id"),
        vf_name=m.group("vf_name").strip(),
        vfc_id=vfc,
        # Prefer the canonical label for the VFCID; fall back to the literal text.
        category=VFDB_CATEGORIES.get(vfc, m.group("category").strip()),
        accession=(m.group("accession") or None),
        parsed=True,
    )


# ─────────────────────────────────────────────────────────────────────────────
# CARD
# ─────────────────────────────────────────────────────────────────────────────

# >gb|AY047358.1|+|1710-2352|ARO:3003552|fusB [Staphylococcus aureus]
# >gb|AF062386.1|+|31-862|ARO:3000928|TEM-59 [Klebsiella oxytoca] Partial
_CARD_HEADER = re.compile(
    r"^(?P<source>[^|]+)\|(?P<accession>[^|]+)\|(?P<strand>[+-])\|"
    r"(?P<start>\d+)-(?P<end>\d+)\|(?P<aro>ARO:\d+)\|(?P<gene>[^\[]+?)"
    r"\s*\[(?P<organism>[^\]]*)\]\s*(?P<qualifier>.*)$"
)


@dataclass(frozen=True)
class CARDAnnotation:
    """Structured CARD record annotation, before ontology enrichment."""

    card_header: str
    aro_accession: str | None
    gene_name: str
    genbank_accession: str | None
    strand: str | None
    start: int | None
    end: int | None
    organism: str
    qualifier: str
    parsed: bool

    @property
    def coordinates_are_zero_based(self) -> bool:
        """CARD nucleotide FASTA coordinates are 0-based half-open.

        Records beginning at 0 occur in the file (e.g. ``|0-783|``), which is only
        possible under 0-based indexing; GFF3 and BLAST report 1-based inclusive
        coordinates. Any comparison between the two must add 1 to CARD starts.
        """
        return True


def parse_card_header(header: str) -> CARDAnnotation:
    """Parse a CARD protein-homolog-model nucleotide header."""
    header = header.lstrip(">").strip()
    m = _CARD_HEADER.match(header)
    if not m:
        aro = re.search(r"(ARO:\d+)", header)
        logger.debug("CARD header did not match grammar: %s", header[:120])
        return CARDAnnotation(
            card_header=header, aro_accession=aro.group(1) if aro else None,
            gene_name=header.split("|")[-1].strip() if "|" in header else header,
            genbank_accession=None, strand=None, start=None, end=None,
            organism="Unknown", qualifier="", parsed=False,
        )
    return CARDAnnotation(
        card_header=header,
        aro_accession=m.group("aro"),
        gene_name=m.group("gene").strip(),
        genbank_accession=m.group("accession"),
        strand=m.group("strand"),
        start=int(m.group("start")),
        end=int(m.group("end")),
        organism=m.group("organism").strip() or "Unknown",
        qualifier=m.group("qualifier").strip(),
        parsed=True,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Antibiotic Resistance Ontology
# ─────────────────────────────────────────────────────────────────────────────

_OWL_NS = "{http://www.w3.org/2002/07/owl#}"
_RDF_NS = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
_RDFS_NS = "{http://www.w3.org/2000/01/rdf-schema#}"
_OBO_NS = "{http://purl.obolibrary.org/obo/}"
_ARO_IRI = re.compile(r"(ARO_\d+)")

# Object properties used for drug-class inference.
REL_CONFERS_RESISTANCE_TO_ANTIBIOTIC = "ARO:2000000"
REL_CONFERS_RESISTANCE_TO_DRUG_CLASS = "ARO:2000001"
# Root of the 'antibiotic molecule' branch; used to recognise drug-class terms.
ARO_ANTIBIOTIC_MOLECULE = "ARO:1000003"

# Terms too general to serve as a rolled-up drug class. Reaching only these means
# the input classes share no informative ancestor and the gene is genuinely
# multidrug. Labels verified against the local ARO release on 2026-08-09.
_DRUG_CLASS_ROOTS = {
    ARO_ANTIBIOTIC_MOLECULE,          # antibiotic molecule
    "ARO:1000001",                    # process or component of antibiotic biology or chemistry
    "ARO:3000000",                    # determinant of antibiotic resistance
    "ARO:1000002",                    # mechanism of antibiotic resistance
}

# Direct children of 'determinant of antibiotic resistance' (ARO:3000000), mapped
# to the corresponding term under 'mechanism of antibiotic resistance' (ARO:1000002).
# Both sides are ARO's own vocabulary; this table only states the correspondence
# that the OWL release leaves implicit. Determinant classes whose mechanism is not
# one of ARO's five top-level mechanisms are mapped to their own descriptive label.
DETERMINANT_TO_MECHANISM: dict[str, str] = {
    "ARO:3000159": "antibiotic efflux",                    # efflux pump complex or subunit
    "ARO:3000451": "antibiotic efflux",                    # two-component system modulating efflux
    "ARO:3000557": "antibiotic inactivation",              # antibiotic inactivation enzyme
    "ARO:3000185": "antibiotic target protection",         # target protection protein
    "ARO:3000381": "antibiotic target replacement",        # target replacement protein
    "ARO:3000519": "antibiotic target alteration",         # target modifying enzyme
    "ARO:3003040": "antibiotic target alteration",         # beta-lactam resistant PBPs
    "ARO:3003580": "antibiotic target alteration",         # gene altering cell wall charge
    "ARO:3000012": "antibiotic target replacement",        # molecular bypass
    "ARO:3000270": "reduced permeability to antibiotic",   # permeability-modulating protein
    "ARO:3003768": "resistance by absence",                # resistance via absence
    "ARO:3001207": "antibiotic sequestration",             # antibiotic sequestration
}


def _iri_to_aro(iri: str | None) -> str | None:
    if not iri:
        return None
    m = _ARO_IRI.search(iri)
    return m.group(1).replace("_", ":") if m else None


@dataclass
class AROOntology:
    """In-memory view of the Antibiotic Resistance Ontology (OWL2/XML or RDF/XML)."""

    labels: dict[str, str] = field(default_factory=dict)
    definitions: dict[str, str] = field(default_factory=dict)
    parents: dict[str, list[str]] = field(default_factory=lambda: defaultdict(list))
    restrictions: dict[str, list[tuple[str, str]]] = field(default_factory=lambda: defaultdict(list))
    source_path: Path | None = None

    # ── construction ────────────────────────────────────────────────────────
    @classmethod
    def from_owl(cls, path: Path | str) -> "AROOntology":
        """Parse an ARO OWL release, in either serialisation.

        * OWL2/XML (``<Ontology>`` root with ``AnnotationAssertion`` / ``SubClassOf``
          axioms), as published at github.com/arpcard/aro.
        * RDF/XML (``<rdf:RDF>`` root), the form of the ``aro.owl`` that ships inside
          the CARD download (4.0.2 and later). Labels, definitions, named
          ``subClassOf`` parents and ``owl:Restriction`` relations are read directly.
        """
        path = Path(path)
        onto = cls(source_path=path)
        root = ET.parse(path).getroot()

        if root.tag == f"{_RDF_NS}RDF":
            onto._load_rdfxml(root)
        else:
            onto._load_owl2xml(root)

        logger.info(
            "Loaded ARO from %s: %d labelled terms, %d subClassOf edges, %d relations",
            path.name, len(onto.labels), sum(len(v) for v in onto.parents.values()),
            sum(len(v) for v in onto.restrictions.values()),
        )
        return onto

    def _load_rdfxml(self, root: ET.Element) -> None:
        """Read ARO labels, definitions, parents and restrictions from RDF/XML.

        Counting rules match the earlier RDF/XML to OWL2/XML projection used for the
        2026-10-30 seed (9,030 labels, 9,146 parents, 5,752 restrictions on CARD
        4.0.2): only ARO subjects are kept, parents and restriction fillers that are
        not ARO terms (BFO, RO, ...) are dropped, and a restriction needs an ARO
        property and an ARO filler.
        """
        about = f"{_RDF_NS}about"
        resource = f"{_RDF_NS}resource"
        label_tag = f"{_RDFS_NS}label"
        definition_tag = f"{_OBO_NS}IAO_0000115"
        subclass_tag = f"{_RDFS_NS}subClassOf"
        for node in root:
            term = _iri_to_aro(node.get(about))
            if not term:
                continue
            for lab in node.findall(label_tag):
                if lab.text is not None:
                    self.labels[term] = lab.text
            for definition in node.findall(definition_tag):
                if definition.text is not None:
                    self.definitions[term] = definition.text
            if node.tag != f"{_OWL_NS}Class":
                continue
            for sub in node.findall(subclass_tag):
                parent_iri = sub.get(resource)
                if parent_iri:
                    parent = _iri_to_aro(parent_iri)
                    if parent:
                        self.parents[term].append(parent)
                    continue
                rest = sub.find(f"{_OWL_NS}Restriction")
                if rest is None:
                    continue
                prop = rest.find(f"{_OWL_NS}onProperty")
                filler = rest.find(f"{_OWL_NS}someValuesFrom")
                if filler is None:
                    filler = rest.find(f"{_OWL_NS}allValuesFrom")
                if prop is None or filler is None:
                    continue
                prop_term = _iri_to_aro(prop.get(resource))
                filler_term = _iri_to_aro(filler.get(resource))
                if prop_term and filler_term:
                    self.restrictions[term].append((prop_term, filler_term))

    def _load_owl2xml(self, root: ET.Element) -> None:
        """Read ARO from the OWL2/XML serialisation."""
        onto = self

        for ann in root.iter(f"{_OWL_NS}AnnotationAssertion"):
            prop = subject = literal = None
            for child in ann:
                tag = child.tag
                if tag == f"{_OWL_NS}AnnotationProperty":
                    prop = child.get("IRI") or child.get("abbreviatedIRI") or ""
                elif tag == f"{_OWL_NS}IRI":
                    subject = child.text
                elif tag == f"{_OWL_NS}Literal":
                    literal = child.text
            term = _iri_to_aro(subject)
            if not term or literal is None or prop is None:
                continue
            if prop.endswith("rdf-schema#label") or prop == "rdfs:label":
                onto.labels[term] = literal
            elif "IAO_0000115" in prop:          # OBO 'definition' annotation property
                onto.definitions[term] = literal

        for axiom in root.iter(f"{_OWL_NS}SubClassOf"):
            children = list(axiom)
            if len(children) < 2 or children[0].tag != f"{_OWL_NS}Class":
                continue
            child_term = _iri_to_aro(children[0].get("IRI"))
            if not child_term:
                continue
            target = children[1]
            if target.tag == f"{_OWL_NS}Class":
                parent = _iri_to_aro(target.get("IRI"))
                if parent:
                    onto.parents[child_term].append(parent)
            elif target.tag in (f"{_OWL_NS}ObjectSomeValuesFrom", f"{_OWL_NS}ObjectAllValuesFrom"):
                sub = list(target)
                if len(sub) >= 2 and sub[1].tag == f"{_OWL_NS}Class":
                    prop_term = _iri_to_aro(sub[0].get("IRI"))
                    filler = _iri_to_aro(sub[1].get("IRI"))
                    if prop_term and filler:
                        onto.restrictions[child_term].append((prop_term, filler))

    # ── queries ─────────────────────────────────────────────────────────────
    def label(self, term: str) -> str | None:
        return self.labels.get(term)

    def ancestors(self, term: str) -> set[str]:
        """All transitive ``subClassOf`` ancestors of a term."""
        seen: set[str] = set()
        stack = list(self.parents.get(term, []))
        while stack:
            node = stack.pop()
            if node in seen:
                continue
            seen.add(node)
            stack.extend(self.parents.get(node, []))
        return seen

    def _related(self, term: str, relation: str) -> set[str]:
        """Targets of ``relation``, inherited down the subClassOf hierarchy.

        Inheritance is required because CARD asserts the relation on the gene
        *family* (e.g. "TEM beta-lactamase") rather than on each allele.
        """
        out: set[str] = set()
        for node in (term, *self.ancestors(term)):
            for prop, filler in self.restrictions.get(node, []):
                if prop == relation:
                    out.add(filler)
        return out

    def drug_classes(self, aro_term: str) -> list[str]:
        """Labels of drug classes the gene confers resistance to."""
        terms = self._related(aro_term, REL_CONFERS_RESISTANCE_TO_DRUG_CLASS)
        return sorted({self.labels.get(t, t) for t in terms})

    def antibiotics(self, aro_term: str) -> list[str]:
        """Labels of specific antibiotics the gene confers resistance to."""
        terms = self._related(aro_term, REL_CONFERS_RESISTANCE_TO_ANTIBIOTIC)
        return sorted({self.labels.get(t, t) for t in terms})

    def resistance_mechanism(self, aro_term: str) -> str | None:
        """Resistance mechanism, derived from the ARO determinant hierarchy.

        ARO keeps 'mechanism of antibiotic resistance' (ARO:1000002) as a separate
        branch that the OWL release does not link to individual determinants by an
        object property — verified on the 2026-08-09 release, whose only object
        properties are ``confers_resistance_to_antibiotic``,
        ``confers_resistance_to_drug_class``, ``targeted_by``, ``targeted_by_antibiotic``
        and three efflux-complex membership relations.

        The mechanism is instead implicit in which child of 'determinant of
        antibiotic resistance' (ARO:3000000) a gene descends from: for example
        qacA descends from 'major facilitator superfamily (MFS) antibiotic efflux
        pump' → 'efflux pump complex or subunit conferring antibiotic resistance'.
        The mapping below is between ARO's own curated determinant classes and
        ARO's own mechanism terms; it introduces no new vocabulary.
        """
        for node in self.ancestors(aro_term):
            mechanism = DETERMINANT_TO_MECHANISM.get(node)
            if mechanism:
                return mechanism
        return None

    def roll_up_drug_classes(self, class_terms: list[str]) -> str | None:
        """Lowest common ancestor of several drug-class terms, if one exists.

        A gene asserted against ``cephalosporin``, ``monobactam`` and
        ``penicillin beta-lactam`` is a beta-lactamase, not a multidrug-resistance
        determinant: those three are sibling subclasses of ``beta-lactam
        antibiotic`` in ARO's own antibiotic-molecule hierarchy. Labelling it
        "Multidrug" both misdescribes the gene and inflates any downstream
        multidrug count — in this CARD release 3,177 of 3,276 entries that a naive
        "more than one class" rule calls Multidrug resist only beta-lactam
        subclasses (measured 2026-08-09).

        This walks up ARO's ``subClassOf`` graph and returns the most specific
        term that is an ancestor of every input class, stopping short of the
        branch roots (``antibiotic molecule`` and above), which are too general to
        be informative. Returns ``None`` when the classes span genuinely different
        branches — that is the case that deserves the "Multidrug" label.
        """
        if not class_terms:
            return None
        if len(class_terms) == 1:
            return self.labels.get(class_terms[0], class_terms[0])

        # Ancestor sets include the term itself so that e.g. {penicillin, oxacillin}
        # rolls up to penicillin rather than to beta-lactam.
        common: set[str] | None = None
        for term in class_terms:
            anc = set(self.ancestors(term)) | {term}
            common = anc if common is None else (common & anc)
        if not common:
            return None

        common -= _DRUG_CLASS_ROOTS
        if not common:
            return None

        # Most specific = greatest depth from the antibiotic-molecule root.
        def depth(term: str) -> int:
            return len(self.ancestors(term))

        best = max(common, key=depth)
        return self.labels.get(best, best)

    def summarise(self, aro_term: str) -> dict:
        """All ontology-derived annotation for one ARO accession."""
        class_terms = self._related(aro_term, REL_CONFERS_RESISTANCE_TO_DRUG_CLASS)
        classes = sorted({self.labels.get(t, t) for t in class_terms})
        antibiotics = self.antibiotics(aro_term)

        # Primary class for tabulation. Multiple asserted classes are rolled up to
        # their lowest common ancestor when they share one (a beta-lactamase is
        # reported as "beta-lactam antibiotic", not "Multidrug"); "Multidrug" is
        # reserved for genes whose classes span unrelated branches of the ontology.
        if len(classes) == 1:
            primary = classes[0]
        elif len(classes) > 1:
            primary = self.roll_up_drug_classes(sorted(class_terms)) or "Multidrug"
        elif antibiotics:
            primary = antibiotics[0]
        else:
            primary = "Unclassified"

        return {
            "aro_accession": aro_term,
            "aro_name": self.labels.get(aro_term),
            "aro_definition": self.definitions.get(aro_term),
            "drug_classes": classes,
            "antibiotics": antibiotics,
            "resistance_mechanism": self.resistance_mechanism(aro_term),
            "primary_drug_class": primary,
        }


@lru_cache(maxsize=4)
def load_aro(path: str) -> AROOntology:
    """Load and cache an ARO OWL file (parsing takes ~1 s and ~400 MB peak)."""
    return AROOntology.from_owl(Path(path))
