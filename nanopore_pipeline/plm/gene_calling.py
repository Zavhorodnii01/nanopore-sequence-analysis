"""
Gene calling with Pyrodigal (Python bindings of Prodigal).

Turns contigs into predicted proteins, which the protein language model needs as input.
Use it on assemblies or reference genomes only: on raw Nanopore reads (~5-10 % errors,
mostly indels) Prodigal predicts frame-shifted fragments, so the proteins are not real.

Single (non-meta) mode trains Prodigal on the input itself, which needs enough sequence
(Prodigal's own guideline: 100 kb or more). Below that the meta mode is used.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from nanopore_pipeline.utils.sequence_io import parse_sequences

# Prodigal cannot train on less than this; use its pre-trained meta models instead.
MIN_TRAINING_BP = 100_000


@dataclass(frozen=True)
class PredictedGene:
    gene_id: str     # "<contig>_<n>", unique within one input file
    contig: str
    start: int       # 1-based, inclusive, on the forward strand
    end: int
    strand: int      # +1 or -1
    protein: str     # amino acids, without the trailing stop "*"

    @property
    def length_aa(self) -> int:
        return len(self.protein)


def call_genes(fasta_path: Path, meta: bool | None = None,
               min_protein_length: int = 30) -> list[PredictedGene]:
    """
    Predict protein-coding genes in ``fasta_path``.

    ``meta=None`` picks the mode from the total input length (see MIN_TRAINING_BP).
    Proteins shorter than ``min_protein_length`` amino acids are dropped.
    """
    import pyrodigal

    contigs = [(rec.id, rec.sequence) for rec in parse_sequences(fasta_path)]
    total_bp = sum(len(seq) for _, seq in contigs)
    if meta is None:
        meta = total_bp < MIN_TRAINING_BP

    finder = pyrodigal.GeneFinder(meta=meta)
    if not meta:
        finder.train(*(seq.encode() for _, seq in contigs))

    genes: list[PredictedGene] = []
    for contig_id, seq in contigs:
        for n, gene in enumerate(finder.find_genes(seq.encode()), start=1):
            protein = gene.translate().rstrip("*")
            if len(protein) < min_protein_length:
                continue
            genes.append(PredictedGene(
                gene_id=f"{contig_id}_{n}", contig=contig_id,
                start=gene.begin, end=gene.end, strand=gene.strand, protein=protein,
            ))
    return genes


_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_CODON_TABLE = {a + b + c: _AMINO[16 * i + 4 * j + k]
                for i, a in enumerate(_BASES) for j, b in enumerate(_BASES)
                for k, c in enumerate(_BASES)}
# Bacterial code (NCBI table 11): same codons as the standard code, plus these starts.
_START_CODONS = {"ATG", "GTG", "TTG", "CTG", "ATT", "ATC", "ATA"}


def translate_cds(dna: str) -> str:
    """
    Translate a coding sequence with NCBI table 11 (an alternative start codon gives M).
    Codons with ambiguous bases give X; a trailing stop is removed, internal stops are kept
    as "*" so the caller can reject the sequence.
    """
    dna = dna.upper()
    codons = [dna[i:i + 3] for i in range(0, len(dna) - len(dna) % 3, 3)]
    protein = "".join(_CODON_TABLE.get(c, "X") for c in codons)
    if codons and codons[0] in _START_CODONS:
        protein = "M" + protein[1:]
    return protein[:-1] if protein.endswith("*") else protein


def write_proteins(genes: list[PredictedGene], out_path: Path) -> Path:
    """Write the predicted proteins as a protein FASTA (for DIAMOND or later reuse)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as fh:
        for g in genes:
            fh.write(f">{g.gene_id} {g.contig}:{g.start}-{g.end}({'+' if g.strand > 0 else '-'})\n")
            fh.write(f"{g.protein}\n")
    return out_path
