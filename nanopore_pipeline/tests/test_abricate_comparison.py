"""Identifier mapping of the pipeline vs ABRicate comparison (`run_abricate_check.py`).

The two tools name a VFDB gene differently, so each side is mapped to a shared key: the
protein accession inside "(gb|...)" or, for the Set A entries whose header has no such
field, the VFG id. The ABRicate database is built from the same FASTA with exactly this
rule. Before the correction the pipeline side had no key for those entries and dropped
them, so genes found by both tools were counted as found by ABRicate only.
"""
from __future__ import annotations

import re

import pytest

import run_abricate_check as check
from config import settings

HEADERS = [
    ">VFG000073(gb|NP_310741) (espF) EspF [T3SS effectors (VF0592) - Effector delivery system (VFC0086)] [Escherichia coli O157:H7 str. Sakai]",
    ">VFG000845(gb|WP_001358886) (toxB) cytotoxin [Toxin (VF0001) - Exotoxin (VFC0235)] [Escherichia coli O157:H7 str. Sakai]",
    ">VFG034739 (tccP2) Tir-cytoskeleton coupling protein [T3SS (VF0003) - Effector delivery system (VFC0086)] [Escherichia coli O157:H7 str. Sakai]",
    ">VFG049900 (tssM) type VI secretion protein [T6SS (VF0004) - Effector delivery system (VFC0086)] [Escherichia coli O157:H7 str. Sakai]",
    ">VFG001297 (capA) capsule biosynthesis [Capsule (VF0005) - Immune modulation (VFC0258)] [Staphylococcus aureus subsp. aureus MRSA252]",
]
WITH_GB = ["VFG000073", "VFG000845"]
WITHOUT_GB = ["VFG034739", "VFG049900", "VFG001297"]


@pytest.fixture
def vf_map(tmp_path, monkeypatch):
    fasta = tmp_path / "vfdb.fas"
    # one latin-1 byte in a description: the map must still be built
    fasta.write_bytes("".join(h + "\nACGT\n" for h in HEADERS).encode("utf-8") + b">VFG000001 (x) caf\xe9 [a (VF1) - b (VFC1)] [c]\nACGT\n")
    monkeypatch.setattr(settings, "VFDB_FASTA", fasta)
    return check.vfdb_accession_map()


def abricate_row(accession: str, gene: str = "g") -> dict:
    return {"ACCESSION": accession, "GENE": gene, "SEQUENCE": "chr", "START": "1", "END": "100"}


def test_map_covers_every_entry_and_falls_back_to_the_vfg_id(vf_map):
    assert vf_map["VFG000073"] == "NP_310741"
    assert vf_map["VFG000845"] == "WP_001358886"
    for vfg in WITHOUT_GB:
        assert vf_map[vfg] == vfg
    assert vf_map["VFG000001"] == "VFG000001"          # the latin-1 header is not lost
    assert len(vf_map) == len(HEADERS) + 1


@pytest.mark.parametrize("vfg", WITH_GB + WITHOUT_GB)
def test_both_sides_give_the_same_key(vf_map, vfg):
    """The key of the pipeline gene equals the ABRicate ACCESSION written by the database builder."""
    # the rule of the builder in kaggle/phase2/run_phase2.py, applied to the entry id
    header = next(h for h in HEADERS if h[1:].startswith(vfg))
    entry_id = header[1:].split()[0]
    match = re.search(r"\(gb\|([^)]+)\)", entry_id)
    abricate_accession = match.group(1) if match else vfg
    assert check.shared_key("VFDB", vfg, vf_map) == abricate_accession


def test_shared_key_falls_back_to_the_vfg_id_even_without_a_map_entry():
    assert check.shared_key("VFDB", "VFG034739", {}) == "VFG034739"
    assert check.shared_key("VFDB", "not_a_vfg_id", {}) is None
    assert check.shared_key("VFDB", "", {}) is None


def test_card_key_is_accession_with_sorted_range():
    assert check.shared_key("CARD", "gb|AE015929.1|-|1128933-1129419|ARO:3004572|x [Staph]", {}) == "AE015929.1:1128933-1129419"
    assert check.norm_range("AE015929.1:1129419-1128933") == "AE015929.1:1128933-1129419"


def test_comparison_keeps_every_pipeline_vfdb_gene(vf_map):
    """Genes without "(gb|...)" are neither dropped nor reported as ABRicate-only."""
    pipeline_vfdb = WITH_GB + WITHOUT_GB
    ours = {"genes": [("VFDB", g) for g in pipeline_vfdb] + [("CARD", "gb|X1.1|+|10-200|ARO:1|a [b]")],
            "positions": {}}
    ab_rows = {"vfdb": [abricate_row("NP_310741"), abricate_row("WP_001358886")]
                       + [abricate_row(v) for v in WITHOUT_GB],
               "card": [abricate_row("X1.1:10-200")]}
    out = check.compare(ours, vf_map, ab_rows)["VFDB"]
    assert out["pipeline_genes"] == len(set(pipeline_vfdb))        # the pipeline's own distinct VFDB genes
    assert out["pipeline_genes_without_key"] == []
    assert out["both"] == 5 and out["only_pipeline"] == 0 and out["only_abricate"] == 0
    assert out["only_abricate_list"] == []
    assert check.compare(ours, vf_map, ab_rows)["CARD"]["both"] == 1


def test_comparison_counts_real_differences_separately(vf_map):
    ours = {"genes": [("VFDB", "VFG000073"), ("VFDB", "VFG034739")], "positions": {}}
    ab_rows = {"vfdb": [abricate_row("VFG034739"), abricate_row("VFG049900")], "card": []}
    out = check.compare(ours, vf_map, ab_rows)["VFDB"]
    assert (out["pipeline_genes"], out["abricate_genes"], out["both"]) == (2, 2, 1)
    assert out["only_pipeline_list"] == ["NP_310741"] and out["only_abricate_list"] == ["VFG049900"]


def test_unkeyable_gene_is_reported_not_dropped_silently(vf_map):
    ours = {"genes": [("VFDB", "weird_id")], "positions": {}}
    out = check.compare(ours, vf_map, {"vfdb": [], "card": []})["VFDB"]
    assert out["pipeline_genes"] == 0 and out["pipeline_genes_without_key"] == ["weird_id"]


@pytest.mark.skipif(not settings.VFDB_FASTA.exists(), reason="local VFDB FASTA not present")
def test_real_vfdb_fasta_every_entry_has_a_key():
    mapping = check.vfdb_accession_map()
    n_entries = sum(1 for line in open(settings.VFDB_FASTA, encoding="utf-8", errors="replace") if line.startswith(">"))
    assert len(mapping) == n_entries
    assert all(mapping.values())
