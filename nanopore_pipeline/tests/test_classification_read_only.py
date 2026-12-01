import pytest

from nanopore_pipeline.models.database import ClassificationResult, Sample
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401


def test_viewing_classification_does_not_replace_stored_rows(client):
    from nanopore_pipeline.api.endpoints import _get_database

    sample_id = client.sample_ids[0]

    def stored_rows():
        session = _get_database().session()
        try:
            rows = session.query(ClassificationResult).filter_by(sample_id=sample_id).order_by(ClassificationResult.id).all()
            return [(row.id, row.category, row.risk_level) for row in rows]
        finally:
            session.close()

    before = stored_rows()
    assert before
    assert client.get(f'/api/samples/{sample_id}/classification').status_code == 200
    assert stored_rows() == before


def test_negative_classification_view_keeps_previous_records(client):
    from nanopore_pipeline.api.endpoints import _get_database

    sample_id = client.sample_ids[1]
    session = _get_database().session()
    try:
        row = ClassificationResult(sample_id=sample_id, category='Previous',
                                   gene_count=1, total_hits=1, risk_level='High')
        session.add(row)
        session.commit()
        previous_id = row.id
    finally:
        session.close()
    assert client.get(f'/api/samples/{sample_id}/classification').status_code == 200
    session = _get_database().session()
    try:
        assert session.get(ClassificationResult, previous_id) is not None
    finally:
        session.close()


@pytest.mark.parametrize('method,path', [
    ('post', '/classify/sample_a'),
    ('get', '/report/sample_a'),
    ('post', '/align?sample_name=sample_a'),
    ('get', '/compare?sample_a=sample_a&sample_b=sample_b'),
    ('get', '/report/compare/sample_a/sample_b'),
])
def test_legacy_routes_reject_staged_results(client, method, path):
    from nanopore_pipeline.api.endpoints import _get_database

    session = _get_database().session()
    try:
        sample = session.get(Sample, client.sample_ids[0])
        sample.provenance = {'staged_workflow': {'status': 'running'}}
        session.commit()
    finally:
        session.close()
    assert getattr(client, method)(path).status_code == 409
