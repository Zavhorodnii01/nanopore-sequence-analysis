"""
Seed the local VFDB and CARD reference tables from the frozen FASTA releases.

Replaces the previous seeder, which assigned functional categories by substring
matching on the raw header. Categories and drug classes now come from the source
databases' own curated annotation: VFDB's bracketed ``VFCxxxx`` category field and
CARD's ``ARO:`` accession resolved through the Antibiotic Resistance Ontology.

Run as a module::

    python -m nanopore_pipeline.db.seed_references --reset

Idempotent: re-running replaces the reference tables and leaves sample, hit and
classification tables untouched.
"""

from __future__ import annotations

import argparse
import logging
from datetime import datetime, timezone
from pathlib import Path

from config import settings
from nanopore_pipeline.db.reference_parsers import (
    AROOntology, parse_card_header, parse_vfdb_header,
)
from nanopore_pipeline.db.session import Database
from nanopore_pipeline.models.database import AMREntry, VirulenceFactorEntry
from nanopore_pipeline.utils.sequence_io import parse_fasta

logger = logging.getLogger(__name__)

BATCH_SIZE = 1000


def seed_vfdb(db: Database, fasta_path: Path) -> dict:
    """Load VFDB setA nucleotide sequences with their curated VFC categories."""
    logger.info("Seeding VFDB from %s", fasta_path)
    stats = {"total": 0, "parsed": 0, "unclassified": 0, "categories": {}}
    batch: list[VirulenceFactorEntry] = []

    with db.session() as session:
        session.query(VirulenceFactorEntry).delete()
        session.commit()

        for record in parse_fasta(fasta_path):
            ann = parse_vfdb_header(record.header)
            stats["total"] += 1
            stats["parsed"] += int(ann.parsed)
            if ann.category == "Unclassified":
                stats["unclassified"] += 1
            stats["categories"][ann.category] = stats["categories"].get(ann.category, 0) + 1

            batch.append(VirulenceFactorEntry(
                vfdb_id=ann.vfg_id,
                # record.id is the sequence id exactly as BLAST will report it.
                sequence_id=record.id,
                gene_name=ann.gene_name,
                product=ann.product,
                organism=ann.organism,
                category=ann.category,
                vfc_id=ann.vfc_id,
                vf_id=ann.vf_id,
                vf_name=ann.vf_name,
                header_parsed=ann.parsed,
                sequence=record.sequence,
                seq_length=len(record.sequence),
            ))
            if len(batch) >= BATCH_SIZE:
                session.bulk_save_objects(batch)
                session.commit()
                batch.clear()

        if batch:
            session.bulk_save_objects(batch)
            session.commit()

    logger.info("VFDB seeded: %(total)d records, %(parsed)d parsed, "
                "%(unclassified)d unclassified", stats)
    return stats


def seed_card(db: Database, fasta_path: Path, aro_path: Path) -> dict:
    """Load CARD protein-homolog-model sequences, annotated through the ARO."""
    logger.info("Seeding CARD from %s (ontology: %s)", fasta_path, aro_path)
    aro = AROOntology.from_owl(aro_path)

    stats = {"total": 0, "parsed": 0, "with_aro": 0, "with_drug_class": 0,
             "with_mechanism": 0, "drug_classes": {}}
    batch: list[AMREntry] = []
    seen: set[str] = set()

    with db.session() as session:
        session.query(AMREntry).delete()
        session.commit()

        for record in parse_fasta(fasta_path):
            ann = parse_card_header(record.header)
            stats["total"] += 1
            stats["parsed"] += int(ann.parsed)

            summary = aro.summarise(ann.aro_accession) if ann.aro_accession else {}
            if ann.aro_accession:
                stats["with_aro"] += 1
            drug_class = summary.get("primary_drug_class", "Unclassified")
            if drug_class != "Unclassified":
                stats["with_drug_class"] += 1
            if summary.get("resistance_mechanism"):
                stats["with_mechanism"] += 1
            stats["drug_classes"][drug_class] = stats["drug_classes"].get(drug_class, 0) + 1

            # card_id must be unique; CARD ships multiple alleles per ARO term, so
            # the FASTA header (accession + coordinates + ARO) is the natural key.
            card_id = ann.card_header[:64]
            if card_id in seen:
                continue
            seen.add(card_id)

            batch.append(AMREntry(
                card_id=card_id,
                sequence_id=record.id,
                gene_name=ann.gene_name,
                aro_accession=ann.aro_accession,
                aro_name=summary.get("aro_name"),
                drug_class=drug_class,
                drug_classes=summary.get("drug_classes") or [],
                antibiotics=summary.get("antibiotics") or [],
                resistance_mechanism=summary.get("resistance_mechanism"),
                genbank_accession=ann.genbank_accession,
                organism=ann.organism,
                sequence=record.sequence,
                seq_length=len(record.sequence),
            ))
            if len(batch) >= BATCH_SIZE:
                session.bulk_save_objects(batch)
                session.commit()
                batch.clear()

        if batch:
            session.bulk_save_objects(batch)
            session.commit()

    logger.info("CARD seeded: %(total)d records, %(with_aro)d with ARO accession, "
                "%(with_drug_class)d with drug class, %(with_mechanism)d with mechanism", stats)
    return stats


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--vfdb", type=Path, default=settings.VFDB_FASTA)
    ap.add_argument("--card", type=Path, default=settings.CARD_FASTA)
    ap.add_argument("--aro", type=Path, default=settings.CARD_ARO_OWL)
    ap.add_argument("--reset", action="store_true",
                    help="ignored; retained for backwards compatibility with existing "
                         "scripts. The schema is always created if absent, and the "
                         "reference tables are always replaced.")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
    # Database() creates any missing tables in its constructor.
    db = Database.resolve(settings.DATABASE_URL)

    vf = seed_vfdb(db, args.vfdb)
    card = seed_card(db, args.card, args.aro)

    print(f"\nSeeded {datetime.now(timezone.utc).isoformat(timespec='seconds')}")
    print(f"  VFDB : {vf['total']} records, {vf['unclassified']} unclassified")
    print(f"  CARD : {card['total']} records, {card['with_drug_class']} with drug class, "
          f"{card['with_mechanism']} with mechanism")


if __name__ == "__main__":
    main()
