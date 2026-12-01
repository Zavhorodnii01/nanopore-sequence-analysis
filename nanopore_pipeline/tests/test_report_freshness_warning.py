from config import settings
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401


def test_saved_report_discloses_unverified_run_and_legacy_risk(client, monkeypatch, tmp_path):
    monkeypatch.setattr(settings, "RESULTS_DIR", tmp_path)
    (tmp_path / "sample_a_risk_dashboard.html").write_text(
        "<html><body><p>saved report</p></body></html>"
    )
    response = client.get(f"/api/samples/{client.sample_ids[0]}/report")
    assert response.status_code == 200
    assert "run identity not verified" in response.text
    assert "incorrect risk score" in response.text
    assert "saved report" in response.text
