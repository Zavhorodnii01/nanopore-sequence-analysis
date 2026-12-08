#!/usr/bin/env python
"""Independent check of the gene-detection core: our pipeline vs ABRicate on the references.

For each reference genome (T1 E. coli Sakai, T4 MRSA252) the genes found by the pipeline
(no assembly, same settings as run_gene_recovery.py) are compared with the genes ABRicate
reports from its own CARD and VFDB copies. ABRicate runs twice: with the pipeline's cut-offs
(70 % identity, 60 % gene coverage) and with its defaults (80 / 80).

Gene identifiers differ between the two tools, so they are mapped to a shared key:
  CARD   "<GenBank accession>:<start>-<end>"   (pipeline header gb|ACC|+|start-end|ARO:..|name,
                                                 ABRicate ACCESSION column)
  VFDB   protein accession "WP_..."            (pipeline VFG id -> accession through our FASTA
                                                 header ">VFGxxxxx(gb|WP_...)", ABRicate ACCESSION)
         or the VFG id itself                  (the 120 Set A entries whose header has no "(gb|...)"
                                                 field: the ABRicate database built from the same FASTA
                                                 uses the VFG id as ACCESSION for them)
Genes found only by the pipeline are also checked by position: do they sit at a locus that
ABRicate reported with another database entry (same place, different entry)?

Runs on a fresh COPY of the project database. Needs ABRicate on PATH (separate environment):
    python run_abricate_check.py --abricate-bin /path/to/abricateenv/bin
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import os
import re
import shutil
import subprocess
import time
from pathlib import Path

from config import settings
from nanopore_pipeline.models.database import AlignmentHit
from nanopore_pipeline.pipeline.config import PipelineConfig, Stage
from nanopore_pipeline.pipeline_runner import PipelineRunner

OUT_DIR = settings.DATA_DIR / "abricate_check"
SOURCE_DB = settings.DATA_DIR / "nanopore_pipeline.db"
SAMPLES = settings.DATA_DIR / "samples"
REFERENCES = {"T1_ecoli_sakai": "ecoli_O157H7_reference.fasta",
              "T4_mrsa252": "mrsa_reference.fasta"}
ABRICATE_SETTINGS = {"pipeline_cutoffs_70_60": (70, 60), "abricate_default_80_80": (80, 80)}
CARD_RE = re.compile(r"^gb\|([^|]+)\|[+-]\|(\d+-\d+)\|")
VFG_ID_RE = re.compile(r"VFG\d+")
VFDB_GB_RE = re.compile(r"\(gb\|([^)]+)\)")


def vfdb_accession(entry_id: str) -> str | None:
    """Comparison key of one VFDB entry, from the first token of its FASTA header.

    The protein accession inside "(gb|...)" when the header has one, otherwise the VFG id.
    This is the rule the ABRicate database builder applies (kaggle/phase2/run_phase2.py),
    so both tools get the same key for every entry.
    """
    vfg = VFG_ID_RE.match(entry_id)
    if not vfg:
        return None
    gb = VFDB_GB_RE.search(entry_id)
    return gb.group(1) if gb else vfg.group(0)


def vfdb_accession_map() -> dict[str, str]:
    """VFG id -> comparison key for every entry of the VFDB FASTA (no entry is left out)."""
    mapping = {}
    # errors="replace": the FASTA can carry latin-1 bytes in descriptions (sequence_io does the same)
    with open(settings.VFDB_FASTA, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(">"):
                continue
            tokens = line[1:].split(None, 1)
            key = vfdb_accession(tokens[0]) if tokens else None
            if key:
                mapping[VFG_ID_RE.match(tokens[0]).group(0)] = key
    return mapping


def norm_range(key: str) -> str:
    """ABRicate writes minus-strand ranges reversed (1129419-1128933); sort the two numbers."""
    acc, _, rng = key.partition(":")
    if not rng:
        return key
    a, b = (int(x) for x in rng.split("-"))
    return f"{acc}:{min(a, b)}-{max(a, b)}"


def shared_key(source: str, gene_id: str, vf_map: dict[str, str]) -> str | None:
    if source == "CARD":
        m = CARD_RE.match(gene_id)
        return norm_range(f"{m.group(1)}:{m.group(2)}") if m else None
    key = vf_map.get(gene_id)
    if key is None and VFG_ID_RE.fullmatch(gene_id):
        key = gene_id  # entry without "(gb|...)": the VFG id is the key, as in the ABRicate database
    return key


def run_pipeline(runner: PipelineRunner, name: str, fasta: Path, word_size: int,
                 vf_map: dict[str, str]) -> dict:
    cfg = PipelineConfig(sample_name=name, fasta_path=fasta, assembler="none",
                         stop_after=Stage.CLASSIFY, word_size=word_size)
    result = runner.run(cfg)
    genes = runner.classifier.classify_sample(result.sample_id).genes
    session = runner.classifier._session()
    try:
        hits = session.query(AlignmentHit).filter_by(sample_id=result.sample_id).all()
        positions: dict[tuple[str, str], list[tuple[str, int, int]]] = {}
        for h in hits:
            source = "CARD" if h.hit_type == "AMR" else "VFDB"
            vfg = re.match(r"VFG\d+", h.subject_id)
            key = shared_key(source, h.subject_id if source == "CARD" else (vfg.group(0) if vfg else ""), vf_map)
            if key:
                positions.setdefault((source, key), []).append(
                    (h.query_id, min(h.query_start, h.query_end), max(h.query_start, h.query_end)))
    finally:
        session.close()
    return {"genes": sorted({(g.source, g.gene_id) for g in genes}),
            "names": {f"{g.source}|{g.gene_id}": g.gene_name for g in genes},
            "positions": positions}


def run_abricate(abricate_bin: Path, db: str, fasta: Path, minid: int, mincov: int,
                 threads: int) -> list[dict]:
    env = {**os.environ, "PATH": f"{abricate_bin}{os.pathsep}{os.environ['PATH']}"}
    proc = subprocess.run(
        [str(abricate_bin / "abricate"), "--db", db, "--minid", str(minid),
         "--mincov", str(mincov), "--threads", str(threads), "--nopath", str(fasta)],
        capture_output=True, text=True, env=env, check=True)
    return list(csv.DictReader(io.StringIO(proc.stdout), delimiter="\t"))


def overlap_fraction(a: tuple[int, int], b: tuple[int, int]) -> float:
    ov = min(a[1], b[1]) - max(a[0], b[0]) + 1
    return max(0, ov) / max(1, min(a[1] - a[0] + 1, b[1] - b[0] + 1))


def abricate_version(abricate_bin: Path) -> dict:
    env = {**os.environ, "PATH": f"{abricate_bin}{os.pathsep}{os.environ['PATH']}"}
    ver = subprocess.run([str(abricate_bin / "abricate"), "--version"],
                         capture_output=True, text=True, env=env).stdout.strip()
    dbs = subprocess.run([str(abricate_bin / "abricate"), "--list"],
                         capture_output=True, text=True, env=env).stdout
    return {"version": ver, "databases": [l for l in dbs.splitlines() if l.split("\t")[0] in ("card", "vfdb")]}


def compare(ours: dict, vf_map: dict, ab_rows: dict[str, list[dict]]) -> dict:
    out = {}
    for source, db in (("CARD", "card"), ("VFDB", "vfdb")):
        our_keys: dict[str, str] = {}
        unkeyed = []
        for src, gid in ours["genes"]:
            if src == source:
                key = shared_key(src, gid, vf_map)
                if key:
                    our_keys[key] = gid
                else:
                    unkeyed.append(gid)  # would be dropped from the comparison: reported, never silent
        rows = ab_rows[db]
        ab_key_of = {r["ACCESSION"] if source == "VFDB" else norm_range(r["ACCESSION"]): r for r in rows}
        ab_keys = set(ab_key_of)
        both, only_ours, only_ab = our_keys.keys() & ab_keys, our_keys.keys() - ab_keys, ab_keys - our_keys.keys()
        # position check for pipeline-only genes
        ab_loci = [(r["SEQUENCE"], int(r["START"]), int(r["END"])) for r in rows]
        same_locus = []
        for key in sorted(only_ours):
            for q, s, e in ours["positions"].get((source, key), []):
                if any(q == aq and overlap_fraction((s, e), (as_, ae)) >= 0.5 for aq, as_, ae in ab_loci):
                    same_locus.append(key)
                    break
        # reverse check: ABRicate-only calls whose place already holds another pipeline gene
        our_loci = [(q, s_, e_) for (src, _k), lst in ours["positions"].items() if src == source
                    for q, s_, e_ in lst]
        ab_same_place = []
        for k in sorted(only_ab):
            r = ab_key_of[k]
            if any(r["SEQUENCE"] == q and overlap_fraction((int(r["START"]), int(r["END"])), (s_, e_)) >= 0.5
                   for q, s_, e_ in our_loci):
                ab_same_place.append(k)
        out[source] = {
            "only_abricate_but_same_locus_as_a_pipeline_gene": len(ab_same_place),
            "pipeline_genes": len(our_keys), "pipeline_genes_without_key": sorted(unkeyed),
            "abricate_genes": len(ab_keys), "both": len(both),
            "only_pipeline": len(only_ours), "only_abricate": len(only_ab),
            "only_pipeline_but_same_locus_as_an_abricate_call": len(same_locus),
            "jaccard": round(len(both) / len(our_keys.keys() | ab_keys), 4) if (our_keys or ab_keys) else None,
            "share_of_abricate_found_by_pipeline": round(len(both) / len(ab_keys), 4) if ab_keys else None,
            "share_of_pipeline_found_by_abricate": round(len(both) / len(our_keys), 4) if our_keys else None,
            "only_pipeline_list": sorted(only_ours), "only_abricate_list": sorted(only_ab),
            "abricate_gene_names_only_abricate": sorted({r["GENE"] for k, r in ab_key_of.items() if k in only_ab}),
        }
    return out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--abricate-bin", type=Path, required=True,
                    help="bin directory of the environment that has abricate and blastn")
    ap.add_argument("--word-size", type=int, default=11, help="same as run_gene_recovery.py")
    ap.add_argument("--threads", type=int, default=os.cpu_count() or 4)
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    work_db = OUT_DIR / "abricate_check.db"
    shutil.copyfile(SOURCE_DB, work_db)
    runner = PipelineRunner(db=f"sqlite:///{work_db}")
    vf_map = vfdb_accession_map()
    meta = abricate_version(args.abricate_bin)
    print(f"ABRicate: {meta}", flush=True)

    results = {"abricate": meta, "pipeline_word_size": args.word_size,
               "date": time.strftime("%Y-%m-%d %H:%M"), "references": {}}
    for key, fname in REFERENCES.items():
        fasta = SAMPLES / fname
        print(f"[{time.strftime('%H:%M:%S')}] pipeline on {fname}", flush=True)
        ours = run_pipeline(runner, f"ab_{key}", fasta, args.word_size, vf_map)
        print(f"    pipeline genes: {len(ours['genes'])}", flush=True)
        results["references"][key] = {"file": fname, "pipeline_genes_total": len(ours["genes"]),
                                      "settings": {}}
        for label, (minid, mincov) in ABRICATE_SETTINGS.items():
            print(f"[{time.strftime('%H:%M:%S')}] ABRicate {label}", flush=True)
            rows = {db: run_abricate(args.abricate_bin, db, fasta, minid, mincov, args.threads)
                    for db in ("card", "vfdb")}
            cmp_ = compare(ours, vf_map, rows)
            results["references"][key]["settings"][label] = cmp_
            for src, c in cmp_.items():
                print(f"    {src}: pipeline={c['pipeline_genes']} abricate={c['abricate_genes']} "
                      f"both={c['both']} only_pipeline={c['only_pipeline']} "
                      f"(same locus: {c['only_pipeline_but_same_locus_as_an_abricate_call']}) "
                      f"only_abricate={c['only_abricate']}", flush=True)
        (OUT_DIR / "results.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
