#!/usr/bin/env python
"""Recompute the pipeline vs ABRicate agreement table from the SAVED phase-two outputs.

Why: run_abricate_check.py dropped every pipeline VFDB gene whose Set A header has no
"(gb|...)" accession (120 of 4,891 entries) because it had no comparison key for it, while the
ABRicate database built from the same FASTA keys those entries by their VFG id. Genes found by
both tools were therefore counted as found by ABRicate only. The key logic is fixed in
run_abricate_check.py (shared_key / vfdb_accession_map). This script applies the fixed logic to
the saved outputs of the phase-two run. Neither ABRicate nor BLAST is run again.

What is saved and what is not
  * pipeline genes: abricate_check.db (alignment_hits of the two reference samples), cross-checked
    against the classifier gene lists in baseline.json;
  * ABRicate calls: NOT saved (the run kept only results.json with counts and the "only" lists).
    They are reconstructed exactly from results.json as
        ABRicate keys = (pipeline keys under the ORIGINAL key logic - only_pipeline_list)
                        + only_abricate_list
    The reconstruction is proven before it is used: with the original key logic it must give back
    every saved count (pipeline, ABRicate, shared, only-pipeline, only-ABRicate) of every
    reference, setting and database, otherwise the script stops.
  * The two "same locus" fields need ABRicate START/END coordinates, which were not saved. They
    cannot be recomputed and are written as null.

Run from the repository root with the project interpreter (inputs are read only):
    python scripts/thesis/recompute_abricate_agreement.py --phase2 <phase2 folder> \
        --out recomputed_agreement.json [--setting pipeline_cutoffs_70_60]
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sqlite3
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import run_abricate_check as check  # noqa: E402  (the fixed key logic is the single source of truth)
from config import settings  # noqa: E402

BASELINE_SAMPLE = {"T1_ecoli_sakai": "test1_perfect_reference", "T4_mrsa252": "test4_mrsa_reference"}
# Numbers announced for the thesis table (pipeline, ABRicate, shared, only pipeline, only ABRicate)
EXPECTED = {"pipeline_cutoffs_70_60": {
    ("T1_ecoli_sakai", "VFDB"): (244, 247, 240, 4, 7), ("T4_mrsa252", "VFDB"): (91, 90, 90, 1, 0),
    ("T1_ecoli_sakai", "CARD"): (53, 53, 53, 0, 0), ("T4_mrsa252", "CARD"): (21, 21, 21, 0, 0)}}
COUNT_FIELDS = ("pipeline_genes", "abricate_genes", "both", "only_pipeline", "only_abricate")
LOCUS_NOTE = ("not recomputable: needs ABRicate START/END coordinates, which the run did not save")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def legacy_vfdb_map(fasta: Path) -> dict[str, str]:
    """The ORIGINAL vf_map: only headers of the form >VFGxxxxx(gb|ACC). Used to prove the reconstruction."""
    rx = re.compile(r"^>(VFG\d+)\(gb\|([^)]+)\)")
    mapping = {}
    with open(fasta, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            m = rx.match(line)
            if m:
                mapping[m.group(1)] = m.group(2)
    return mapping


def legacy_key(source: str, gene_id: str, legacy_map: dict[str, str]) -> str | None:
    """The ORIGINAL shared_key: no fallback to the VFG id."""
    if source == "CARD":
        return check.shared_key("CARD", gene_id, {})
    return legacy_map.get(gene_id)


def pipeline_genes_from_db(db_path: Path, sample_name: str) -> set[tuple[str, str]]:
    """Distinct (source, gene id) of the pipeline run, as run_pipeline() builds them from the hits."""
    con = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        rows = con.execute(
            "SELECT h.hit_type, h.subject_id FROM alignment_hits h JOIN samples s ON s.id = h.sample_id "
            "WHERE s.sample_name = ?", (sample_name,)).fetchall()
    finally:
        con.close()
    genes = set()
    for hit_type, subject in rows:
        if hit_type == "AMR":
            genes.add(("CARD", subject))
        else:
            genes.add(("VFDB", re.match(r"VFG\d+", subject).group(0)))
    return genes


def baseline_genes(baseline: list[dict], sample: str) -> dict[tuple[str, str], str]:
    entry = next(e for e in baseline if e["sample"] == sample)
    return {(g["source"], g["gene_id"]): g["gene_name"] for g in entry["classification"]["genes"]}


def stats(pipe: set[str], ab: set[str]) -> dict:
    both = pipe & ab
    return {"pipeline_genes": len(pipe), "abricate_genes": len(ab), "both": len(both),
            "only_pipeline": len(pipe - ab), "only_abricate": len(ab - pipe),
            "jaccard": round(len(both) / len(pipe | ab), 4) if (pipe or ab) else None,
            "share_of_abricate_found_by_pipeline": round(len(both) / len(ab), 4) if ab else None,
            "share_of_pipeline_found_by_abricate": round(len(both) / len(pipe), 4) if pipe else None,
            "only_pipeline_list": sorted(pipe - ab), "only_abricate_list": sorted(ab - pipe)}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--phase2", type=Path, required=True,
                    help="phase-two folder (read only), the one that holds remote/, review/ and reference_snapshot/")
    ap.add_argument("--setting", default="pipeline_cutoffs_70_60", help="the setting of the thesis table")
    ap.add_argument("--out", type=Path, required=True, help="output JSON file")
    args = ap.parse_args()
    if args.out.resolve().is_relative_to(args.phase2.resolve()):
        ap.error("refusing to write inside the phase-two folder")

    res_json = args.phase2 / "remote/results/data/abricate_check_phase2/results.json"
    db_path = args.phase2 / "remote/results/data/abricate_check_phase2/abricate_check.db"
    base_json = args.phase2 / "review/phase2/evidence/baseline.json"
    fasta = args.phase2 / "reference_snapshot/vfdb/VFDB_setA_nt.fas"
    ab_db = args.phase2 / "remote/results/evidence/abricate_databases/vfdb/sequences"
    saved = json.loads(res_json.read_text(encoding="utf-8"))
    baseline = json.loads(base_json.read_text(encoding="utf-8"))

    # ---- key logic: fixed (imported) and original (kept here only to prove the reconstruction)
    settings.VFDB_FASTA = fasta
    fixed_map = check.vfdb_accession_map()
    old_map = legacy_vfdb_map(fasta)
    n_entries = len(fixed_map)
    no_gb = sorted(k for k in fixed_map if k not in old_map)
    # the FASTA and the custom ABRicate database must carry the same accession for every entry
    ab_acc = [line[1:].split("~~~")[2].split()[0] for line in open(ab_db, encoding="utf-8", errors="replace")
              if line.startswith(">")]
    if list(fixed_map.values()) != ab_acc:
        sys.exit("FASTA keys differ from the ACCESSION column of the saved ABRicate database")

    out = {"method": {
        "summary": "Agreement table recomputed from saved outputs with the corrected VFDB key. "
                   "ABRicate and BLAST were not run again.",
        "abricate_calls_saved": False,
        "abricate_calls_source": "reconstructed from results.json: (pipeline keys under the original key logic "
                                 "- only_pipeline_list) + only_abricate_list; reconstruction verified against "
                                 "every saved count before the fix is applied",
        "fix": "VFDB entry without (gb|...) accession is keyed by its VFG id, as in the ABRicate database",
        "vfdb_entries": n_entries, "vfdb_entries_without_gb_accession": len(no_gb),
        "fasta_keys_equal_saved_abricate_database_accessions": True,
        "inputs_sha256": {p.name: sha256(p) for p in (res_json, db_path, base_json, fasta, ab_db)},
        "note_fasta_sha": "VFDB_setA_nt.fas in reference_snapshot is the raw latin-1 file; the kernel converted "
                          "headers to utf-8 at runtime (hash in abricate_snapshot_identity.json differs). "
                          "Identity is shown by the header-for-header match with the saved ABRicate database.",
        "same_locus_fields": LOCUS_NOTE,
    }, "references": {}}
    failures = []

    for ref, ref_saved in saved["references"].items():
        sample = BASELINE_SAMPLE[ref]
        genes = pipeline_genes_from_db(db_path, f"ab_{ref}")
        base = baseline_genes(baseline, sample)
        names = {f"{s}|{g}": n for (s, g), n in base.items()}
        # the hits of the abricate-check run and the classifier genes of the baseline run must agree
        vf_db = {g for s, g in genes if s == "VFDB"}
        vf_base = {g for s, g in base if s == "VFDB"}
        card_db = {check.shared_key("CARD", g, {}) for s, g in genes if s == "CARD"}
        card_base = {check.shared_key("CARD", g, {}) for s, g in base if s == "CARD"}
        if vf_db != vf_base or card_db != card_base:
            sys.exit(f"{ref}: pipeline genes in abricate_check.db and baseline.json differ")
        out["references"][ref] = {"pipeline_genes_total": len(genes), "settings": {}}
        if len(genes) != ref_saved["pipeline_genes_total"]:
            sys.exit(f"{ref}: gene total {len(genes)} != saved {ref_saved['pipeline_genes_total']}")

        for label, per_source in ref_saved["settings"].items():
            entry = {}
            for source, old in per_source.items():
                gids = sorted(g for s, g in genes if s == source)
                p_old = {k for g in gids if (k := legacy_key(source, g, old_map))}
                p_new_keys = {g: check.shared_key(source, g, fixed_map) for g in gids}
                unkeyed = sorted(g for g, k in p_new_keys.items() if not k)
                p_new = {k for k in p_new_keys.values() if k}
                # reconstruct ABRicate's keys and prove it against every saved count
                ab = (p_old - set(old["only_pipeline_list"])) | set(old["only_abricate_list"])
                rebuilt = stats(p_old, ab)
                bad = [f for f in COUNT_FIELDS if rebuilt[f] != old[f]]
                if bad:
                    failures.append(f"{ref} {label} {source}: reconstruction differs from saved on {bad}")
                new = stats(p_new, ab)
                moved = sorted((p_new & ab) - (p_old & ab))
                entry[source] = {
                    "before_saved": {f: old[f] for f in COUNT_FIELDS} | {"jaccard": old["jaccard"]},
                    "after_fix": {f: new[f] for f in COUNT_FIELDS}
                                 | {k: new[k] for k in ("jaccard", "share_of_abricate_found_by_pipeline",
                                                         "share_of_pipeline_found_by_abricate",
                                                         "only_pipeline_list", "only_abricate_list")}
                                 | {"pipeline_genes_without_key": unkeyed,
                                    "only_abricate_but_same_locus_as_a_pipeline_gene": None,
                                    "only_pipeline_but_same_locus_as_an_abricate_call": None},
                    "reconstruction_reproduces_saved_counts": not bad,
                    "moved_from_abricate_only_to_shared": [
                        {"key": k, "pipeline_gene_name": names.get(f"{source}|{next(g for g, kk in p_new_keys.items() if kk == k)}")}
                        for k in moved],
                    "distinct_pipeline_genes": len(gids),
                    "pipeline_count_equals_distinct_genes": len(p_new) == len(gids),
                }
            out["references"][ref]["settings"][label] = entry

    if failures:
        sys.exit("STOP, reconstruction does not reproduce the saved run:\n  " + "\n  ".join(failures))

    # ---- compare the thesis setting with the announced numbers
    exp_ok = {}
    for (ref, source), exp in EXPECTED.get(args.setting, {}).items():
        got = tuple(out["references"][ref]["settings"][args.setting][source]["after_fix"][f] for f in COUNT_FIELDS)
        exp_ok[f"{ref} {source}"] = {"expected": list(exp), "recomputed": list(got), "match": got == exp}
    out["thesis_setting"] = args.setting
    out["check_against_announced_numbers"] = exp_ok

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    for ref, r in out["references"].items():
        for label, per_source in r["settings"].items():
            for source, e in per_source.items():
                b, a = e["before_saved"], e["after_fix"]
                fmt = lambda d: "/".join(str(d[f]) for f in COUNT_FIELDS)  # noqa: E731
                print(f"{ref:15s} {label:24s} {source:5s} before {fmt(b):22s} after {fmt(a)}")
    print("pipeline / ABRicate / shared / only-pipeline / only-ABRicate")
    for k, v in exp_ok.items():
        print(f"{args.setting} {k}: {'OK' if v['match'] else 'DIFFERS'} expected {v['expected']} got {v['recomputed']}")
    print(f"written {args.out}")
    if not all(v["match"] for v in exp_ok.values()):
        sys.exit(1)


if __name__ == "__main__":
    main()
