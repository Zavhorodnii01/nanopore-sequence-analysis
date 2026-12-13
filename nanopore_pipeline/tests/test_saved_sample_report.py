"""The web interface's "Save report": a fresh report, downloaded to the user's computer."""

from datetime import datetime

from config import settings
from nanopore_pipeline.reporter.sample_report import render_sample_report, report_filename
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401


def test_report_is_rendered_from_the_live_classification_as_a_download(client, monkeypatch, tmp_path):
    results = tmp_path / "results"
    results.mkdir()
    monkeypatch.setattr(settings, "RESULTS_DIR", results)
    # A legacy dashboard from an earlier run (it could show another score) must never be served.
    (results / "sample_a_risk_dashboard.html").write_text("<html><body>LEGACY 100/100</body></html>")
    sample_id = client.sample_ids[0]
    live = client.get(f"/api/samples/{sample_id}/classification").json()

    response = client.get(f"/api/samples/{sample_id}/report?format=html")
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/html")
    disposition = response.headers["content-disposition"]
    assert disposition.startswith('attachment; filename="sample_a_report_') and disposition.endswith('.html"')
    assert response.headers["cache-control"] == "no-store"
    assert "LEGACY" not in response.text
    assert f"Composite score: {live['risk_level'].lower()} <b>{live['risk_score']:.0f}</b>" in response.text
    assert "from the current results" in response.text
    for gene in live["genes"]:
        assert gene["gene_name"] in response.text
    # Saved on the user's computer, not on the server.
    assert sorted(p.name for p in results.iterdir()) == ["sample_a_risk_dashboard.html"]


def test_report_refused_for_a_sample_without_results(client):
    assert client.get(f"/api/samples/{client.sample_ids[1]}/report?format=html").status_code in (400, 409)


def test_report_404_for_unknown_sample(client):
    assert client.get("/api/samples/999999/report?format=html").status_code == 404


def test_report_escapes_values_and_filename_is_safe():
    html = render_sample_report(
        {"id": 1, "sample_name": "<script>x</script>", "provenance": {"organism": "<b>o</b>"}},
        {"risk_level": "High", "risk_score": 33.0, "risk_rationale": ["<i>r</i>"],
         "caveats": [], "categories": [], "genes": [{"gene_name": "<img>", "aro_accession": None}]},
        datetime(2026, 12, 13, 14, 5),
    )
    assert "<script>x</script>" not in html and "&lt;script&gt;" in html
    assert "<img>" not in html and "<b>o</b>" not in html
    assert "13 Dec 2026, 14:05" in html
    name = report_filename('../../evil"; x=1', datetime(2026, 12, 13, 14, 5))
    assert name.endswith("_report_2026-12-13_1405.html")
    assert "/" not in name and '"' not in name and ";" not in name and not name.startswith(".")
