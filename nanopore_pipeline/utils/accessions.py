"""Normalisation of reference-database sequence identifiers.

BLAST reports the subject as the full FASTA sequence id, which in both reference
databases used here is a composite string rather than a bare accession:

    VFDB   VFG002420(gb|WP_000645781)
    CARD   gb|K02551.1|+|240-1002|ARO:3002623|ANT(4')-Ia

The reference tables are keyed on the bare accession (``VFG002420``, ``ARO:3002623``).
Comparing the two directly therefore fails for every record whose id carries a suffix,
which is the overwhelming majority. Because the failure produced a NULL foreign key
rather than an error, hits were stored unlinked and silently vanished from every
downstream count — see docs/AUDIT_FINDINGS.md F18.

These functions extract the stable accession from either form, so that the same value
is used on both sides of the join regardless of how the header was written.
"""

from __future__ import annotations

import re

# VFDB gene accession: VFG followed by digits, anywhere in the id.
_VFG_RE = re.compile(r"(VFG\d+)")

# CARD ontology accession. The FASTA headers write it as "ARO:3002623"; the ontology
# and some exports use "ARO_3002623". Both are accepted and normalised to the colon
# form, which is what the reference table stores.
_ARO_RE = re.compile(r"ARO[:_](\d+)")


def vfdb_accession(sequence_id: str | None) -> str | None:
    """Return the bare VFDB gene accession (``VFG\\d+``), or None if absent."""
    if not sequence_id:
        return None
    m = _VFG_RE.search(sequence_id)
    return m.group(1) if m else None


def aro_accession(sequence_id: str | None) -> str | None:
    """Return the bare ARO accession in colon form (``ARO:\\d+``), or None."""
    if not sequence_id:
        return None
    m = _ARO_RE.search(sequence_id)
    return f"ARO:{m.group(1)}" if m else None


def accession_for(sequence_id: str | None, hit_type: str) -> str | None:
    """Dispatch to the right extractor for a ``VF`` or ``AMR`` hit."""
    if hit_type == "VF":
        return vfdb_accession(sequence_id)
    if hit_type == "AMR":
        return aro_accession(sequence_id)
    raise ValueError(f"Unknown hit_type {hit_type!r}; expected 'VF' or 'AMR'")
