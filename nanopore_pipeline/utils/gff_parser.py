"""
GFF3 Ground Truth Parser
=========================
Parses a GFF3 annotation file (from NCBI RefSeq) to extract annotated gene names
and match them, by exact name agreement, against the gene names VFDB and CARD
actually publish.

Used on the reference-genome samples to build a ground-truth gene set so the
pipeline can report "found X / Y annotated genes" per category.

The expected set this builds is the denominator of every recall figure the project
reports, so it is deliberately conservative: only genes the annotation names, and
only exact matches after normalisation. See `match_to_categories` and F30 for the
measurement behind that choice — the previous substring rule made 93% of the
expected set noise.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Optional

from nanopore_pipeline.classifier.ground_truth_evaluator import normalise_gene_name
from nanopore_pipeline.utils.logging_config import setup_logging

logger = setup_logging("utils.gff_parser")


class GFFGroundTruth:
    """
    Parses GFF3 annotation and matches genes to pathogenicity categories.

    Usage:
        gt = GFFGroundTruth()
        ground_truth = gt.build(gff_path, vf_categories, amr_categories)
        # ground_truth = {
        #   "Exotoxin": ["hla", "lukF", ...],
        #   "Beta-Lactam Resistance": ["mecA", "blaZ", ...],
        #   ...
        # }
    """

    # GFF9 attribute keys that may contain a gene name / product description
    _NAME_KEYS = ("gene", "Name", "product", "gene_synonym", "locus_tag", "note")

    def build(
        self,
        gff_path: Path,
        vf_categories: dict[str, list[str]],
        amr_categories: dict[str, list[str]],
    ) -> dict[str, list[str]]:
        """
        Parse the GFF3 file and return a dict mapping category → list of gene
        names found in the annotation that match that category.
        """
        genes = self.parse_gff(gff_path)
        logger.info("GFF parsed: %d gene/product entries found in %s", len(genes), gff_path.name)

        all_categories: dict[str, list[str]] = {}
        all_categories.update(self.match_to_categories(genes, vf_categories))
        all_categories.update(self.match_to_categories(genes, amr_categories))

        total = sum(len(v) for v in all_categories.values())
        logger.info("Ground truth: %d genes mapped across %d categories", total, len(all_categories))
        return all_categories

    def parse_gff(self, gff_path: Path) -> list[dict]:
        """
        Read a GFF3 file and extract gene-related records.
        Returns a list of dicts with keys: seqid, type, start, end, attributes_raw,
        gene_name, product.
        """
        genes: list[dict] = []
        path = Path(gff_path)
        if not path.exists():
            logger.warning("GFF file not found: %s", path)
            return genes

        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue

                feature_type = parts[2].lower()
                # Focus on gene / CDS / mRNA records (skip region/repeat etc.)
                if feature_type not in ("gene", "cds", "mrna", "rna"):
                    continue

                attrs = self._parse_attributes(parts[8])
                gene_name = attrs.get("gene") or attrs.get("Name") or attrs.get("locus_tag", "")
                product = attrs.get("product", "")

                if not gene_name and not product:
                    continue

                genes.append({
                    "seqid": parts[0],
                    "type": feature_type,
                    "start": int(parts[3]),
                    "end": int(parts[4]),
                    "gene_name": gene_name.lower(),
                    "product": product.lower(),
                    "attrs": attrs,
                })

        return genes

    def match_to_categories(
        self,
        genes: list[dict],
        categories: dict[str, list[str]],
    ) -> dict[str, list[str]]:
        """Map annotated genes to categories by exact name agreement.

        Returns ``{category: [annotation gene names]}`` — the *denominator* of any
        recall figure, so a name admitted here that is not really the category's gene
        inflates the expected set and depresses recall for a reason that has nothing
        to do with the pipeline's sensitivity.

        Matching is exact on the annotation's own ``gene_name``, after the same
        normalisation the evaluator applies to the detected side, so both sides of the
        comparison are normalised identically. Two rules follow from that:

        * **Product free-text is not searched.** It is prose, not nomenclature.
        * **No substring matching.** This is F30, the ground-truth-side twin of F27.
          The previous implementation tested ``keyword in gene_name + " " + product``,
          which admitted a reference gene name wherever it appeared as a substring of
          any annotation word. Measured on ``mrsa_reference.gff`` (5,580 records,
          4,567 named genes) against the loaded VFDB/CARD names: 202 exact matches
          versus 2,533 substring-only matches, so **93% of the expected set was
          noise** — the adhesin ``ace`` matched every ``n-acetyltransferase``, ``tox``
          matched ``antitoxin`` (opposite meaning), ``slo`` matched
          ``na-translocating``. That claimed 36% of the entire S. aureus genome as
          expected virulence factors, which is not biologically possible, and pushed
          measured recall from 53.4% to 2.4% (measured 2026-08-18).

        A gene the annotation records only as free text, with no ``gene``/``Name``/
        ``locus_tag``, cannot be matched by name and is therefore absent from the
        expected set rather than counted as a miss: an unnamed feature is not
        evidence that a determinant is present.
        """
        by_name: dict[str, str] = {}
        for gene in genes:
            name = gene["gene_name"]
            if name:
                by_name.setdefault(normalise_gene_name(name), name)

        result: dict[str, list[str]] = {}
        for category, keywords in categories.items():
            matched: list[str] = []
            seen: set[str] = set()
            for kw in keywords:
                annotated = by_name.get(normalise_gene_name(kw))
                if annotated and annotated not in seen:
                    matched.append(annotated)
                    seen.add(annotated)
            if matched:
                result[category] = matched
        return result

    @staticmethod
    def _parse_attributes(attr_string: str) -> dict[str, str]:
        """Parse GFF3 column 9 attributes into a key→value dict."""
        result: dict[str, str] = {}
        for part in attr_string.split(";"):
            part = part.strip()
            if "=" in part:
                key, _, value = part.partition("=")
                result[key.strip()] = value.strip().replace("%2C", ",").replace("%3B", ";")
        return result
