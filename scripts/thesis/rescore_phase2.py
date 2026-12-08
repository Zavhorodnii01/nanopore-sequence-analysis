"""Recompute the composite score of saved classifications on the 100-point scale.

The frozen phase-2 run files hold the earlier scores: weights summing to 165, capped at
100, bands 70 / 50 / 25. This script reads those files (read-only) and recomputes the
score and band with the current ``risk_model`` from the detected categories and drug
classes each file saved. It writes a new JSON file and never writes next to its inputs.

Two independent computations are made for every sample and must agree:

1. ``assess_risk`` is called on the saved ``virulence_categories`` and ``drug_classes``.
2. The saved ``risk_rationale`` lines (each ends in its old points) are re-read and the
   points of the new scale are looked up for the category or resistance term named.

Usage (inputs are read only; the output must not be in an input folder)::

    python scripts/thesis/rescore_phase2.py --out rescored.json \
        --evidence <phase2>/review/phase2/evidence/baseline.json \
        --extra <t5t6-check>/out/t6_flye_meta_classification.json ...

    python scripts/thesis/rescore_phase2.py --out rescored.json \
        --extra <phase2>/remote/results/data/results/*_classification.json
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))

from nanopore_pipeline.classifier.risk_model import (  # noqa: E402
    AMR_ANY_CLASS_POINTS,
    AMR_LAST_LINE_POINTS,
    AMR_MULTIDRUG_POINTS,
    DEFAULT_VIRULENCE_WEIGHT,
    MAX_SCORE,
    RISK_BANDS,
    VIRULENCE_WEIGHTS,
    assess_risk,
    band_for_score,
)

OLD_BANDS = ((70, "Critical"), (50, "High"), (25, "Medium"), (0, "Low"))


def old_band(score: float) -> str:
    return next(label for threshold, label in OLD_BANDS if score >= threshold)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rescore_from_profile(c: dict) -> tuple[float, str, list[str]]:
    """New score and band from the saved categories and drug classes."""
    last_line = list(c.get("last_line_drug_classes") or [])
    risk = assess_risk(
        virulence_genes_by_category=c["virulence_categories"],
        amr_genes_by_drug_class=c["drug_classes"],
        all_drug_class_labels=sorted(set(c["drug_classes"]) | set(last_line)),
        input_kind=c.get("input_kind", "unknown"),
    )
    return risk.risk_score, risk.risk_level, risk.rationale


def rescore_from_rationale(c: dict) -> float:
    """New score by re-reading the saved rationale lines (cross-check)."""
    total = 0
    for line in c["risk_rationale"]:
        m = re.match(r"(.+?): \d+ gene\(s\) detected \(\+\d+\)", line)
        if m:
            total += VIRULENCE_WEIGHTS.get(m.group(1), DEFAULT_VIRULENCE_WEIGHT)
        elif line.startswith("Resistance determinants"):
            total += AMR_ANY_CLASS_POINTS
        elif line.startswith("Multidrug pattern"):
            total += AMR_MULTIDRUG_POINTS
        elif line.startswith("Last-line"):
            total += AMR_LAST_LINE_POINTS
    return total


def row_for(sample: str, label: str, c: dict) -> dict:
    new_score, new_band, new_rationale = rescore_from_profile(c)
    cross = rescore_from_rationale(c)
    old_uncapped = c.get("risk_score_unclamped", c["risk_score"])
    # The earlier rule is applied again here only as a check on the saved values.
    assert old_band(min(100.0, old_uncapped)) == c["risk_level"], (sample, "saved band is inconsistent")
    return {
        "sample": sample,
        "label": label,
        "old_score_capped": c["risk_score"],
        "old_score_uncapped": old_uncapped,
        "old_band": c["risk_level"],
        "new_score": new_score,
        "new_band": new_band,
        "band_changed": new_band != c["risk_level"],
        "cross_check_from_rationale": cross,
        "cross_check_agrees": cross == new_score,
        "new_rationale": new_rationale,
        "virulence_categories": c["virulence_categories"],
        "drug_classes": c["drug_classes"],
        "last_line_drug_classes": c.get("last_line_drug_classes", []),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--evidence", type=Path, default=None,
                    help="phase-2 baseline.json (read-only); its completed samples are rescored")
    ap.add_argument("--extra", type=Path, nargs="*", default=[],
                    help="further saved classification JSON files (read-only); the sample name is the file stem")
    ap.add_argument("--out", type=Path, required=True, help="output JSON file")
    args = ap.parse_args(argv)

    inputs = ([args.evidence] if args.evidence else []) + list(args.extra)
    if not inputs:
        ap.error("give --evidence and/or --extra")
    out_dir = args.out.resolve().parent
    if any(out_dir.is_relative_to(p.resolve().parent) for p in inputs):
        ap.error("refusing to write into a folder that holds an input")

    inputs = [args.evidence] if args.evidence else []
    rows = []
    if args.evidence:
        for entry in json.loads(args.evidence.read_text()):
            if entry.get("status") == "completed" and entry.get("classification"):
                rows.append(row_for(entry["sample"], entry["label"], entry["classification"]))

    extras = [(p.stem.removesuffix("_classification"), p) for p in args.extra]
    for name, path in extras:
        c = json.loads(path.read_text())
        rows.append(row_for(name, c.get("label", name), c))
        inputs.append(path)

    result = {
        "scale": {"maximum": MAX_SCORE, "bands": [list(b) for b in RISK_BANDS]},
        "inputs": [{"path": str(p), "sha256": sha256(p)} for p in inputs],
        "samples": rows,
        "band_changes": [r["sample"] for r in rows if r["band_changed"]],
        "cross_check_disagreements": [r["sample"] for r in rows if not r["cross_check_agrees"]],
        "max_new_score": max(r["new_score"] for r in rows),
    }
    assert all(band_for_score(r["new_score"]) == r["new_band"] for r in rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, indent=2) + "\n")

    print(f"{'sample':34s} {'old(capped/uncapped)':>22s} {'old band':>9s} {'new':>4s} {'new band':>9s}")
    for r in rows:
        print(f"{r['sample']:34s} {r['old_score_capped']:>10g}/{r['old_score_uncapped']:<10g} "
              f"{r['old_band']:>9s} {r['new_score']:>4g} {r['new_band']:>9s}")
    print("band changes:", result["band_changes"] or "none")
    print("cross-check disagreements:", result["cross_check_disagreements"] or "none")
    print("wrote", args.out)
    return 1 if result["band_changes"] or result["cross_check_disagreements"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
