"""scripts/recompute_scores.py: checks stored bands against the recomputed ones."""

import importlib.util
from pathlib import Path

from nanopore_pipeline.db.session import Database
from nanopore_pipeline.models.database import ClassificationResult
from nanopore_pipeline.tests.test_classifier import db_url, populated_db  # noqa: F401

_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "recompute_scores.py"
_spec = importlib.util.spec_from_file_location("recompute_scores", _SCRIPT)
recompute_scores = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(recompute_scores)


def _stored(database, sample_id):
    session = database.session()
    try:
        return [r.risk_level for r in session.query(ClassificationResult).filter_by(sample_id=sample_id)]
    finally:
        session.close()


def test_dry_run_reports_a_stale_band_and_changes_nothing(populated_db):  # noqa: F811
    from nanopore_pipeline.classifier.pathogenicity import PathogenicityClassifier

    url, sample_id = populated_db
    database = Database(url)
    PathogenicityClassifier(database).classify_sample(sample_id)   # persists the bands
    expected = PathogenicityClassifier(database).classify_sample(sample_id, persist=False).risk
    session = database.session()
    session.query(ClassificationResult).update({"risk_level": "Low" if expected.risk_level != "Low" else "High"})
    session.commit()
    session.close()
    before = _stored(database, sample_id)

    report = recompute_scores.recompute(database, apply=False)
    row = next(r for r in report if r["sample_id"] == sample_id)
    assert row["status"] == "stale" and row["rows_to_update"] == len(before)
    assert row["new_band"] == expected.risk_level and row["new_score"] == expected.risk_score
    assert _stored(database, sample_id) == before


def test_apply_updates_only_the_band_column(populated_db):  # noqa: F811
    from nanopore_pipeline.classifier.pathogenicity import PathogenicityClassifier

    url, sample_id = populated_db
    database = Database(url)
    expected = PathogenicityClassifier(database).classify_sample(sample_id).risk
    session = database.session()
    ids_before = sorted(r.id for r in session.query(ClassificationResult).filter_by(sample_id=sample_id))
    session.query(ClassificationResult).update({"risk_level": "Low" if expected.risk_level != "Low" else "High"})
    session.commit()
    session.close()

    recompute_scores.recompute(database, apply=True)
    assert set(_stored(database, sample_id)) == {expected.risk_level}
    session = database.session()
    assert sorted(r.id for r in session.query(ClassificationResult).filter_by(sample_id=sample_id)) == ids_before
    session.close()
    assert recompute_scores.recompute(database)[0]["status"] == "ok"
