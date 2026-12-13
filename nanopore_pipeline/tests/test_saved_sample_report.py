"""The web interface's "Save report": the saved file matches the live results."""

from datetime import datetime

from config import settings
from nanopore_pipeline.reporter.sample_report import render_sample_report, saved_report_path
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401


def test_save_report_writes_the_live_classification_and_get_serves_it(client, monkeypatch, tmp_path):
    monkeypatch.setattr(settings, "RESULTS_DIR", tmp_path)
    # A legacy dashboard with a different score must no longer be what opens.
    (tmp_path / "sample_a_risk_dashboard.html").write_text("<html><body>LEGACY 100/100</body></html>")
    sample_id = client.sample_ids[0]
    live = client.get(f"/api/samples/{sample_id}/classification").json()

    saved = client.post(f"/api/samples/{sample_id}/report")
    assert saved.status_code == 200
    body = saved.json()
    assert body["url"] == f"/api/samples/{sample_id}/report?format=html"
    assert (tmp_path / "sample_a_saved_report.html").exists()

    page = client.get(body["url"])
    assert page.status_code == 200
    assert "LEGACY" not in page.text
    assert "run identity not verified" not in page.text
    assert f"Composite score: {live['risk_level'].lower()} <b>{live['risk_score']:.0f}</b>" in page.text
    assert "Saved " in page.text and "from the current results" in page.text
    for gene in live["genes"]:
        assert gene["gene_name"] in page.text


def test_save_report_refuses_a_sample_without_results(client, monkeypatch, tmp_path):
    monkeypatch.setattr(settings, "RESULTS_DIR", tmp_path)
    response = client.post(f"/api/samples/{client.sample_ids[1]}/report")
    assert response.status_code in (400, 409)
    assert not list(tmp_path.glob("*_saved_report.html"))


def test_save_report_404_for_unknown_sample(client):
    assert client.post("/api/samples/999999/report").status_code == 404


def test_report_escapes_values_and_path_is_safe(tmp_path):
    html = render_sample_report(
        {"id": 1, "sample_name": "<script>x</script>", "provenance": {"organism": "<b>o</b>"}},
        {"risk_level": "High", "risk_score": 33.0, "risk_rationale": ["<i>r</i>"],
         "caveats": [], "categories": [], "genes": [{"gene_name": "<img>", "aro_accession": None}]},
        datetime(2026, 12, 13, 14, 5),
    )
    assert "<script>x</script>" not in html and "&lt;script&gt;" in html
    assert "<img>" not in html and "<b>o</b>" not in html
    assert "13 Dec 2026, 14:05" in html
    path = saved_report_path(tmp_path, "../../etc/passwd")
    assert path.parent == tmp_path and "/" not in path.name
