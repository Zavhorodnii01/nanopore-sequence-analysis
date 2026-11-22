"""
Risk scoring for a sequenced isolate or metagenomic sample.

Scope and limitations — read before interpreting any output
-----------------------------------------------------------
This module produces a **heuristic triage index**, not a clinical or regulatory
determination. It summarises *which categories of virulence and resistance
determinants were detected by sequence homology*. It does not measure gene
expression, does not establish that a detected gene is functional, intact or
carried on a mobile element, and does not predict a clinical phenotype. A gene
detected by homology may be truncated, silenced, or a non-functional pseudogene;
conversely, resistance can arise from mutations this pipeline does not model
(the CARD protein-homolog model deliberately excludes resistance-conferring point
mutations, which live in the protein-variant model). Antimicrobial therapy must
be guided by phenotypic susceptibility testing.

Why the previous scoring was replaced
-------------------------------------
The original rule tested membership in the sets
``{"Exotoxin", "Secretion System", "Beta-Lactam Resistance"}`` and
``{"Adherence", "Invasion", "Endotoxin", "Iron Uptake", "Aminoglycoside Resistance",
"Fluoroquinolone Resistance"}``. Those strings belonged to the *keyword classifier's
own invented vocabulary*, not to either source database, and two problems followed.

First, the tiers were driven by assignments that the audit measured as close to
random (docs/AUDIT_FINDINGS.md F5): in the shipped database 5,791 of 6,052 CARD
entries were filed as "Other" and only 2 as "Beta-Lactam Resistance", while
*QnrB6* (a fluoroquinolone-resistance gene), *TEM-116* (a beta-lactamase) and
*qacA* (a disinfectant efflux pump) were all filed as "Aminoglycoside Resistance".
A "Critical" verdict therefore turned on labels that did not describe the genes.

Second, once annotation is taken from the source databases themselves (F6-F8) the
vocabulary changes: VFDB's category is "Effector delivery system", not "Secretion
System", and ARO drug classes are terms such as "penicillin beta-lactam", not
"Beta-Lactam Resistance". Under the corrected annotation the old sets would match
almost nothing and every category would fall through to the hit-count ``else``
branch. Both the inputs and the key space had to change together.

Design of the replacement
-------------------------
Scoring is additive over independent lines of evidence, with each contribution
traceable to a stated rationale, and is expressed on a 0-100 scale:

============================================  ======  ===================================
Evidence                                      Points  Rationale
============================================  ======  ===================================
Exotoxin genes detected                        25     Direct host-damaging effectors;
                                                      the most immediate virulence class.
Effector delivery system (T3SS/T4SS/T6SS)      20     Required to deliver effectors into
                                                      host cells; potentiates other VFs.
Invasion genes detected                        15     Intracellular lifestyle, systemic
                                                      spread.
Adherence genes detected                       10     Colonisation is necessary but not
                                                      sufficient for disease.
Immune modulation / Stress survival            10     Persistence and immune evasion.
Any other virulence category detected           5     Contributory.
--------------------------------------------  ------  -----------------------------------
AMR: >=1 drug class                            10     Treatment options reduced.
AMR: >=3 distinct drug classes                +10     Multidrug-resistant pattern.
AMR: carbapenem or glycopeptide resistance    +15     Last-line agents compromised;
                                                      WHO priority-pathogen criterion.
============================================  ======  ===================================

Bands: ``Critical`` >= 70, ``High`` >= 50, ``Medium`` >= 25, ``Low`` < 25.

The weights encode the ordering of published virulence-mechanism severity — toxin
> delivery system > invasion > adherence — and the WHO priority-pathogen emphasis
on carbapenem and glycopeptide resistance. They are expert-assigned and have not
been fitted to, or validated against, labelled clinical outcome data; no such
dataset ships with this project. Every score therefore carries its own rationale
strings so a reader can see exactly which evidence produced it, and any two
samples are comparable only insofar as they were sequenced and processed alike.

References
----------
Liu B et al. (2022) VFDB 2022. Nucleic Acids Res 50:D912-D917.
Alcock BP et al. (2023) CARD 2023. Nucleic Acids Res 51:D690-D699.
WHO (2024) Bacterial Priority Pathogens List.
Galán JE, Waterman SR (2021) Bacterial type III secretion systems. Microbiol Spectr.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field

logger = logging.getLogger(__name__)

# ── Virulence category weights, keyed by VFDB's own category labels ──────────
VIRULENCE_WEIGHTS: dict[str, int] = {
    "Exotoxin": 25,
    "Effector delivery system": 20,
    "Invasion": 15,
    "Adherence": 10,
    "Immune modulation": 10,
    "Stress survival": 10,
    "Exoenzyme": 5,
    "Motility": 5,
    "Biofilm": 5,
    "Nutritional/Metabolic factor": 5,
    "Antimicrobial activity/Competitive advantage": 5,
    "Regulation": 5,
    "Post-translational modification": 5,
    "Others": 5,
}

# Drug classes whose loss represents a last-line therapeutic failure.
# Matched case-insensitively as substrings of ARO drug-class labels.
LAST_LINE_DRUG_CLASSES: tuple[str, ...] = (
    "carbapenem", "glycopeptide", "oxazolidinone", "polymyxin", "lipopeptide",
)

RISK_BANDS: tuple[tuple[int, str], ...] = (
    (70, "Critical"),
    (50, "High"),
    (25, "Medium"),
    (0, "Low"),
)

# A single alignment is weak evidence for gene presence in a noisy Nanopore
# sample. A category must be supported by at least this many distinct genes
# before it contributes to the score; the count is reported either way.
MIN_GENES_PER_CATEGORY = 1


@dataclass
class RiskAssessment:
    """Sample-level risk with a full audit trail of its contributions."""

    risk_score: float
    risk_level: str
    # The additive score BEFORE the 0-100 clamp. The scale's maximum attainable
    # sum is 165 (130 virulence + 35 AMR), so any sample detecting the
    # high-weight categories saturates at 100 and becomes indistinguishable from
    # every other saturated sample. Retaining the unclamped value makes that
    # ceiling auditable instead of silent, and is what a reader needs in order to
    # know that two "Critical / 100" samples were not scored equally (F34).
    raw_score: float = 0.0
    rationale: list[str] = field(default_factory=list)
    virulence_categories: dict[str, int] = field(default_factory=dict)
    drug_classes: dict[str, int] = field(default_factory=dict)
    last_line_classes: list[str] = field(default_factory=list)
    caveats: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {
            "risk_score": round(self.risk_score, 1),
            "risk_score_unclamped": round(self.raw_score, 1),
            "risk_score_saturated": self.raw_score > 100.0,
            "risk_level": self.risk_level,
            "risk_rationale": self.rationale,
            "virulence_categories": self.virulence_categories,
            "drug_classes": self.drug_classes,
            "last_line_drug_classes": self.last_line_classes,
            "caveats": self.caveats,
        }


def band_for_score(score: float) -> str:
    """Map a 0-100 score onto its named band."""
    for threshold, label in RISK_BANDS:
        if score >= threshold:
            return label
    return "Low"


def assess_risk(
    virulence_genes_by_category: dict[str, int],
    amr_genes_by_drug_class: dict[str, int],
    total_reads: int = 0,
    all_drug_class_labels: list[str] | None = None,
    input_kind: str = "unknown",
) -> RiskAssessment:
    """Score a sample from its detected virulence and resistance determinants.

    Parameters
    ----------
    virulence_genes_by_category
        ``{VFDB category label: number of distinct genes detected}``.
    amr_genes_by_drug_class
        ``{ARO drug-class label: number of distinct genes detected}``. The label
        ``"Multidrug"`` is counted as a single class here; genes conferring
        resistance to several classes are already collapsed upstream.
    total_reads
        Sample read count, used only to attach a low-depth caveat.
    all_drug_class_labels
        Every drug-class label carried by the detected genes, including secondary
        labels. Used for last-line-agent detection, which primary labels alone miss.
    input_kind
        ``"reads"``, ``"assembly"`` or ``"unknown"`` (see ``utils.input_kind``).
        Affects the caveats only, never the score. For an assembly the low-depth
        caveat is wrong twice over -- an assembly is not shallow sequencing, and its
        read count is not a depth measurement -- so it is replaced by caveats stating
        that detection is presence/absence and that absence is weak evidence.
        ``"unknown"`` keeps the read-oriented wording, so existing callers that pass
        no ``input_kind`` are unaffected.

    Returns
    -------
    RiskAssessment
        Score, band, and the rationale strings that produced them.
    """
    score = 0.0
    rationale: list[str] = []
    caveats: list[str] = []

    # ── Virulence ────────────────────────────────────────────────────────────
    counted = {c: n for c, n in virulence_genes_by_category.items()
               if n >= MIN_GENES_PER_CATEGORY and c != "Unclassified"}
    for category, n_genes in sorted(counted.items(), key=lambda kv: -VIRULENCE_WEIGHTS.get(kv[0], 5)):
        weight = VIRULENCE_WEIGHTS.get(category, 5)
        score += weight
        rationale.append(f"{category}: {n_genes} gene(s) detected (+{weight})")
    if not counted:
        rationale.append("No virulence categories detected (+0)")

    # ── Antimicrobial resistance ─────────────────────────────────────────────
    amr_classes = {c: n for c, n in amr_genes_by_drug_class.items() if c != "Unclassified"}
    n_classes = len(amr_classes)
    if n_classes >= 1:
        score += 10
        rationale.append(f"Resistance determinants for {n_classes} drug class(es) (+10)")
    if n_classes >= 3:
        score += 10
        rationale.append(f"Multidrug pattern: {n_classes} distinct drug classes (+10)")

    # Last-line detection must run over EVERY asserted drug class, not the rolled-up
    # primary label. A carbapenemase such as NDM-1 asserts {carbapenem, cephalosporin,
    # penicillin beta-lactam}, whose lowest common ancestor is "beta-lactam
    # antibiotic" — so testing the primary label alone would miss exactly the genes
    # this term exists to catch.
    searchable = list(all_drug_class_labels) if all_drug_class_labels else list(amr_classes)
    last_line = sorted({
        cls for cls in searchable
        if any(k in cls.lower() for k in LAST_LINE_DRUG_CLASSES)
    })
    if last_line:
        score += 15
        rationale.append(
            f"Last-line agent resistance detected ({', '.join(last_line)}) (+15)"
        )

    raw_score = score
    score = min(100.0, score)
    level = band_for_score(score)
    if raw_score > 100.0:
        rationale.append(
            f"Score saturated: contributions summed to {raw_score:.0f} and were "
            f"clamped to 100. Samples above the ceiling are not distinguishable "
            f"from one another by this score."
        )
        caveats.append(
            f"This sample saturates the risk scale (unclamped sum {raw_score:.0f} "
            f"of a possible 165). The banded verdict is therefore a floor, not a "
            f"ranking: a more heavily armed isolate would receive the same 100."
        )

    # ── Caveats that qualify the number ──────────────────────────────────────
    caveats.append(
        "Homology-based detection: presence of a gene sequence does not establish "
        "that it is expressed, intact, or clinically active."
    )
    caveats.append(
        "The CARD protein-homolog model does not include resistance-conferring point "
        "mutations, so mutational resistance is not assessed."
    )
    if input_kind == "assembly":
        # An assembly is not shallow sequencing, and saying "1 read" would be
        # misleading. What it genuinely cannot support is abundance: each gene is hit
        # once per contig regardless of its copy number in the original sample.
        caveats.append(
            "Input is assembled sequence, not reads. Detection is presence/absence "
            "only: abundance figures (rpk, rpkm, reads per kb per Gb) are not "
            "interpretable, because a contig aligns once per reference gene "
            "irrespective of that gene's copy number or coverage depth."
        )
        caveats.append(
            "Genes absent from the assembly may still be present in the sample: "
            "low-coverage and plasmid-borne loci are frequently lost during assembly."
        )
    elif total_reads and total_reads < 10_000:
        caveats.append(
            f"Low sequencing depth ({total_reads} reads): absence of a category is weak "
            "evidence of absence, and the score should be treated as a lower bound."
        )
    if any(n == 1 for n in counted.values()):
        caveats.append(
            "One or more categories are supported by a single gene; single-gene "
            "categories are the least robust contributions to the score."
        )

    logger.info("Risk assessment: score=%.1f level=%s (%d VF categories, %d drug classes)",
                score, level, len(counted), n_classes)

    return RiskAssessment(
        risk_score=score,
        risk_level=level,
        raw_score=raw_score,
        rationale=rationale,
        virulence_categories=dict(sorted(counted.items(), key=lambda kv: -kv[1])),
        drug_classes=dict(sorted(amr_classes.items(), key=lambda kv: -kv[1])),
        last_line_classes=last_line,
        caveats=caveats,
    )
