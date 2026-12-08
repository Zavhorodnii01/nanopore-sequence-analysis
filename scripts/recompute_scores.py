"""Check or refresh the stored composite-score band of existing samples.

How the score is stored
-----------------------
The numeric score is never stored. ``GET /api/samples/{id}/classification`` computes it on
every request from the sample's alignment hits (``classify_sample(persist=False)``), so
existing samples show the 100-point score as soon as the new code runs. Only the band is
stored: ``ClassificationResult.risk_level``, copied onto every category row of the sample
when a classification was last persisted.

Because the 100-point weights and bands give every profile the band it had under the
earlier rule, the stored bands should already be correct. This script proves it for a
given database: for each sample it recomputes the score and band from the alignment hits
and compares the band with the stored one.

The default is a dry run that changes nothing. With ``--apply`` it updates only the
``risk_level`` column of rows whose stored band differs from the recomputed one (normally
none). It never deletes or re-creates classification rows.

Static files in the results folder are written once and served by
``GET /api/samples/{id}/report`` (and the "Previously saved report" button), so they keep
showing the earlier score until they are regenerated: ``*_risk_dashboard.html`` carries
the old gauge ("capped") and ``*_classification.json`` may carry the removed
``risk_score_unclamped`` and ``risk_score_saturated`` fields and the old score. They are
listed, not changed. Regenerate them by re-running the sample.

Usage::

    python scripts/recompute_scores.py [--db sqlite:///path/to/db.sqlite] [--apply]
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

from config import settings  # noqa: E402
from nanopore_pipeline.classifier.pathogenicity import PathogenicityClassifier  # noqa: E402
from nanopore_pipeline.db.session import Database  # noqa: E402
from nanopore_pipeline.models.database import AlignmentHit, ClassificationResult, Sample  # noqa: E402


def recompute(database: Database, *, apply: bool = False) -> list[dict]:
    """One row per sample with hits: stored band, recomputed score and band."""
    classifier = PathogenicityClassifier(database)
    session = database.session()
    try:
        samples = session.query(Sample).order_by(Sample.id).all()
        report = []
        for sample in samples:
            has_hits = session.query(AlignmentHit).filter_by(sample_id=sample.id).first() is not None
            if not has_hits:
                report.append({"sample_id": sample.id, "sample_name": sample.sample_name,
                               "status": "no alignment hits, skipped"})
                continue
            try:
                risk = classifier.classify_sample(sample.id, persist=False).risk
            except ValueError as exc:   # e.g. read statistics absent
                report.append({"sample_id": sample.id, "sample_name": sample.sample_name,
                               "status": f"not recomputable: {exc}"})
                continue
            rows = session.query(ClassificationResult).filter_by(sample_id=sample.id).all()
            stored = sorted({r.risk_level for r in rows if r.risk_level})
            stale = [r for r in rows if r.risk_level != risk.risk_level]
            if apply:
                for row in stale:
                    row.risk_level = risk.risk_level
            report.append({
                "sample_id": sample.id, "sample_name": sample.sample_name,
                "stored_bands": stored, "new_score": risk.risk_score, "new_band": risk.risk_level,
                "rows": len(rows), "rows_to_update": len(stale),
                "status": "updated" if apply and stale else ("stale" if stale else "ok"),
            })
        if apply:
            session.commit()
        return report
    finally:
        session.close()


def stale_files(results_dir: Path) -> list[Path]:
    """Saved report files written by the earlier scoring code (read-only check)."""
    if not results_dir.is_dir():
        return []
    stale = []
    for path in sorted(results_dir.glob("*_risk_dashboard.html")):
        stale.append(path)   # the dashboard always embeds the gauge and the score
    for path in sorted(results_dir.glob("*_classification.json")):
        if "risk_score_unclamped" in path.read_text(encoding="utf-8", errors="replace"):
            stale.append(path)
    return stale


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--db", default=settings.DATABASE_URL, help="database URL (default: the configured one)")
    ap.add_argument("--apply", action="store_true", help="update stale risk_level values (default: dry run)")
    ap.add_argument("--results-dir", type=Path, default=Path(settings.RESULTS_DIR))
    args = ap.parse_args(argv)

    report = recompute(Database(args.db, create_schema=False), apply=args.apply)
    for row in report:
        print(row)
    n_rows = sum(r.get("rows_to_update", 0) for r in report)
    print(f"{len(report)} samples, {n_rows} stored rows {'updated' if args.apply else 'differ from the recomputed band'}")
    stale = stale_files(args.results_dir)
    if stale:
        print(f"{len(stale)} saved report file(s) may come from the earlier scoring code and are not changed:")
        for path in stale:
            print("  ", path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
