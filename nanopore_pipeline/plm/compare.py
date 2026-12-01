"""
Compare pLM virulence scores with the BLAST/VFDB result on the same genome.

A predicted gene counts as a BLAST virulence gene when a VFDB hit on the same contig covers
at least half of the shorter of the two intervals (gene or hit). Two controls go with the
comparison:

- leakage: a protein that is (nearly) identical to a pLM4VF training protein was seen by the
  classifier, so agreeing on it is partly memorisation, not prediction;
- housekeeping proteins (ribosomal proteins, tRNA synthetases, RNA polymerase and ATP synthase
  subunits) are not virulence factors, so a high score on them is a clear false positive.
  Moonlighting proteins that some VF databases do list (EF-Tu, GroEL, enolase) are left out
  of this check on purpose.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path

# Matches both RefSeq (MRSA) and the older DDBJ Sakai wording ("30S ribosomal subunit
# protein S19", "F0F1 ATP synthase subunit gamma"). Anchored so that, e.g., "methyltransferase
# for 50S ribosomal subunit protein L11", sigma factors and the flagellar ATPase FliI
# ("flagellum-specific ATP synthase", a virulence factor) do not match.
HOUSEKEEPING = re.compile(
    r"^(30S|50S) ribosomal (subunit )?protein|"
    r"tRNA synthetase$|tRNA ligase|"
    r"^DNA-directed RNA polymerase subunit|^RNA polymerase (alpha|beta|beta prime|omega) subunit|"
    r"^(F0F1 )?ATP synthase (subunit|F0|F1)",
    re.IGNORECASE,
)

SEEN_MIN_IDENTITY = 90.0
SEEN_MIN_COVERAGE = 0.8


@dataclass(frozen=True)
class Interval:
    contig: str
    start: int
    end: int
    label: str = ""

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def overlap_fraction(a: Interval, b: Interval) -> float:
    """Overlap as a fraction of the shorter interval; 0 on different contigs."""
    if a.contig != b.contig:
        return 0.0
    overlap = min(a.end, b.end) - max(a.start, b.start) + 1
    return max(overlap, 0) / min(a.length, b.length)


def best_overlap(gene: Interval, others: list[Interval], min_fraction: float) -> Interval | None:
    best, best_frac = None, min_fraction
    for other in others:
        frac = overlap_fraction(gene, other)
        if frac >= best_frac:
            best, best_frac = other, frac
    return best


def read_gene_coords(faa: Path) -> dict[str, Interval]:
    """Gene coordinates from the headers written by gene_calling.write_proteins."""
    genes = {}
    pattern = re.compile(r"^>(\S+) (\S+):(\d+)-(\d+)\(([+-])\)")
    with open(faa) as fh:
        for line in fh:
            m = pattern.match(line)
            if m:
                gene_id, contig, start, end, _ = m.groups()
                genes[gene_id] = Interval(contig, int(start), int(end))
    return genes


def read_gff_products(path: Path) -> list[Interval]:
    out = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) == 9 and parts[2] == "CDS":
                product = re.search(r"product=([^;]+)", parts[8])
                out.append(Interval(parts[0], int(parts[3]), int(parts[4]),
                                    product.group(1) if product else ""))
    return out


def read_feature_table_products(path: Path) -> list[Interval]:
    """CDS products from an NCBI feature table (efetch rettype=ft)."""
    out, contig = [], ""
    key, coords, product = None, [], ""

    def flush():
        if key == "CDS" and coords:
            out.append(Interval(contig, min(coords), max(coords), product))

    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">Feature"):
                contig = line.split("|")[1]
                continue
            parts = line.split("\t")
            if parts[0]:  # a location line: start, end[, feature key]
                if len(parts) >= 3 and parts[2]:
                    flush()
                    key, coords, product = parts[2], [], ""
                coords += [int(p.strip("<>")) for p in parts[:2]]
            elif len(parts) >= 5 and parts[3] == "product":
                product = parts[4]
    flush()
    return out


def read_leakage(diamond_tsv: Path, label_of) -> dict[str, str]:
    """
    gene_id -> "seen_vf" / "seen_nonvf" for proteins nearly identical to a training protein
    (DIAMOND blastp outfmt: qseqid sseqid pident length qlen slen evalue bitscore).
    """
    best: dict[str, tuple[float, str, float, float]] = {}
    with open(diamond_tsv) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            q, s, pident, length, qlen = row[0], row[1], float(row[2]), int(row[3]), int(row[4])
            bitscore = float(row[7])
            if q not in best or bitscore > best[q][0]:
                best[q] = (bitscore, s, pident, length / qlen)
    out = {}
    for q, (_, s, pident, cov) in best.items():
        if pident >= SEEN_MIN_IDENTITY and cov >= SEEN_MIN_COVERAGE:
            out[q] = "seen_vf" if label_of(s) == 1 else "seen_nonvf"
    return out


def summarise(rows: list[dict], score_col: str, threshold: float) -> dict:
    """2x2 BLAST vs pLM at ``threshold``, split by leakage, plus the housekeeping check."""
    pos = [r for r in rows if r[score_col] >= threshold]
    blast = [r for r in rows if r["blast_vf"]]
    both = [r for r in pos if r["blast_vf"]]
    hk = [r for r in rows if r["housekeeping"]]
    unseen_blast = [r for r in blast if r["leakage"] == "unseen"]
    return {
        "genes": len(rows),
        "blast_vf": len(blast),
        "plm_positive": len(pos),
        "both": len(both),
        "blast_only": len(blast) - len(both),
        "plm_only": len(pos) - len(both),
        "plm_recall_of_blast": round(len(both) / len(blast), 3) if blast else None,
        "plm_recall_of_blast_unseen": (round(sum(r[score_col] >= threshold for r in unseen_blast)
                                             / len(unseen_blast), 3) if unseen_blast else None),
        "blast_vf_unseen": len(unseen_blast),
        "plm_positive_by_leakage": {k: sum(r["leakage"] == k for r in pos)
                                    for k in ("seen_vf", "seen_nonvf", "unseen")},
        "housekeeping_genes": len(hk),
        "housekeeping_flagged": sum(r[score_col] >= threshold for r in hk),
    }
