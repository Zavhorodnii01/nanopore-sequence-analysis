"""Every VFDB category id maps to its own category, and the score weights use those names.

The virulence part of the composite score is weighted by VFDB category (Exotoxin,
Effector delivery system, Invasion, Adherence, ...). A category is read from the curated
VFDB category id (VFCxxxx) through ``VFDB_CATEGORIES``. ``test_reference_parsers.py`` checks
one category (Exotoxin). Two swapped entries elsewhere in the table would move genes into
another category, and so change their weight, without any test failing. These tests check
all 14 ids against VFDB's own category names.
"""

from __future__ import annotations

import pytest

from nanopore_pipeline.classifier.risk_model import VIRULENCE_WEIGHTS
from nanopore_pipeline.db.reference_parsers import VFDB_CATEGORIES, parse_vfdb_header

# VFDB's 14 curated categories (VFDB 2022+ classification scheme), id -> name.
VFDB_SCHEME = [
    ("VFC0001", "Adherence"),
    ("VFC0083", "Invasion"),
    ("VFC0086", "Effector delivery system"),
    ("VFC0204", "Motility"),
    ("VFC0235", "Exotoxin"),
    ("VFC0251", "Exoenzyme"),
    ("VFC0258", "Immune modulation"),
    ("VFC0271", "Biofilm"),
    ("VFC0272", "Nutritional/Metabolic factor"),
    ("VFC0282", "Stress survival"),
    ("VFC0301", "Regulation"),
    ("VFC0315", "Post-translational modification"),
    ("VFC0325", "Antimicrobial activity/Competitive advantage"),
    ("VFC0346", "Others"),
]


@pytest.mark.parametrize("vfc_id, name", VFDB_SCHEME, ids=[v for v, _ in VFDB_SCHEME])
def test_header_is_assigned_the_category_of_its_id(vfc_id, name):
    header = (f">VFG000001(gb|WP_000000001) (geneX) example product "
              f"[Example factor (VF0001) - {name} ({vfc_id})] [Escherichia coli O157:H7 str. Sakai]")
    parsed = parse_vfdb_header(header)
    assert parsed.parsed
    assert parsed.vfc_id == vfc_id
    assert parsed.category == name


def test_the_table_holds_exactly_the_14_vfdb_categories():
    assert VFDB_CATEGORIES == dict(VFDB_SCHEME)


def test_every_weighted_category_is_a_vfdb_category():
    """A weight keyed by a name the parser never produces would silently never apply."""
    assert set(VIRULENCE_WEIGHTS) <= set(VFDB_CATEGORIES.values())
