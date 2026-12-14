"""The four interactive report pages opened from the sample page."""

import pytest

from config import settings
from nanopore_pipeline.models.database import AlignmentHit, Sample
from nanopore_pipeline.tests.test_api_contract import client  # noqa: F401

THRESHOLDS = {"min_identity": 70.0, "min_gene_coverage": 60.0, "max_evalue": 1e-10}


def _set_provenance(sample_id, provenance):
    from nanopore_pipeline.api import routes
    session = routes._session()
    try:
        session.get(Sample, sample_id).provenance = provenance
        session.commit()
    finally:
        session.close()


def _page(client, page):  # noqa: F811
    return client.get(f"/api/samples/{client.sample_ids[0]}/report?page={page}")


def test_pages_open_in_the_browser_and_show_the_live_score(client, monkeypatch, tmp_path):  # noqa: F811
    from nanopore_pipeline.api import endpoints
    from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
    results = tmp_path / "results"
    monkeypatch.setattr(endpoints, "_reporter", PathogenicityReporter(results))
    (results / "sample_a_risk_dashboard.html").write_text("LEGACY 100/100")
    live = client.get(f"/api/samples/{client.sample_ids[0]}/classification").json()

    response = _page(client, "risk_dashboard")
    assert response.status_code == 200
    assert response.headers["content-type"].startswith("text/html")
    assert "content-disposition" not in response.headers
    assert response.headers["cache-control"] == "no-store"
    assert "<title>Composite score: sample_a</title>" in response.text
    assert "LEGACY" not in response.text
    assert f'"value":{live["risk_score"]}' in response.text.replace(" ", "")
    assert _page(client, "profile").status_code == 200
    assert _page(client, "amr_alignment_quality").status_code == 200
    # Nothing is written on the server.
    assert [p.name for p in results.iterdir()] == ["sample_a_risk_dashboard.html"]


def test_unrecorded_thresholds_are_disclosed_and_never_taken_from_settings(client):  # noqa: F811
    text = _page(client, "amr_alignment_quality").text
    assert "identity threshold not supplied" in text
    assert "E-value threshold not supplied" in text


@pytest.mark.parametrize("provenance, expected, missing", [
    ({"search_thresholds": {"AMR": THRESHOLDS}},
     ["identity \\u2265 70%", "reference-gene coverage \\u2265 60%", "E-value \\u2264 1e-10"], False),
    ({"staged_workflow": {"status": "complete", "run_virulence": True, "run_amr": True,
                          "effective_min_identity": 85, "effective_min_coverage": 65}},
     ["identity \\u2265 85%", "reference-gene coverage \\u2265 65%"], True),
])
def test_recorded_thresholds_are_shown(client, provenance, expected, missing):  # noqa: F811
    _set_provenance(client.sample_ids[0], provenance)
    text = _page(client, "amr_alignment_quality").text
    for phrase in expected:
        assert phrase in text or phrase.encode().decode("unicode_escape") in text
    assert ("E-value threshold not supplied" in text) is missing


def test_pages_refused_when_there_is_nothing_to_show(client):  # noqa: F811
    assert _page(client, "vf_alignment_quality").status_code == 404
    assert _page(client, "other").status_code == 422
    assert client.get("/api/samples/999999/report?page=profile").status_code == 404
    assert client.get(f"/api/samples/{client.sample_ids[1]}/report?page=profile").status_code in (400, 409)


def test_search_records_its_thresholds_and_replaces_the_previous_ones(client, monkeypatch, tmp_path):  # noqa: F811
    from nanopore_pipeline.api import endpoints, routes
    sample_id = client.sample_ids[0]
    _set_provenance(sample_id, {"accession": "X1",
                                "search_thresholds": {"VF": THRESHOLDS, "AMR": THRESHOLDS}})
    aligner = endpoints._get_aligner()
    monkeypatch.setattr(aligner, "ensure_blast_db", lambda *a, **k: None)
    monkeypatch.setattr(aligner, "run_blastn", lambda *a, **k: tmp_path / "none.tsv")
    monkeypatch.setattr(aligner, "parse_blast6", lambda *a, **k: [])
    fasta = tmp_path / "q.fasta"
    fasta.write_text(">r1\nACGT\n")
    aligner.align_sample(fasta, tmp_path / "db", sample_id, hit_type="AMR", min_identity=90)

    session = routes._session()
    try:
        provenance = session.get(Sample, sample_id).provenance
        assert session.query(AlignmentHit).filter_by(sample_id=sample_id, hit_type="AMR").count() == 0
    finally:
        session.close()
    assert provenance["accession"] == "X1"
    assert provenance["search_thresholds"]["VF"] == THRESHOLDS
    assert provenance["search_thresholds"]["AMR"] == {
        "min_identity": 90, "min_gene_coverage": settings.BLAST_MIN_GENE_COVERAGE,
        "max_evalue": settings.BLAST_EVALUE}


def test_imported_assembly_result_shows_no_abundance(client):  # noqa: F811
    """Its read statistics describe the reads, but the hits come from the contigs."""
    from nanopore_pipeline.api import routes
    sample_id = client.sample_ids[0]
    session = routes._session()
    try:
        sample = session.get(Sample, sample_id)
        sample.total_reads, sample.total_bases = 5000, 5_000_000
        sample.mean_read_length, sample.n50 = 1000, 1200
        session.commit()
        assert client.get(f"/api/samples/{sample_id}/classification").json()["abundance_interpretable"] is True
        sample.assembly_performed, sample.assembly_status = True, "flye_failed"
        session.commit()
        assert client.get(f"/api/samples/{sample_id}/classification").json()["abundance_interpretable"] is True
        sample.assembly_status, sample.assembly_contigs = "flye_success", 12
        session.commit()
    finally:
        session.close()
    result = client.get(f"/api/samples/{sample_id}/classification").json()
    assert (result["input_kind"], result["abundance_interpretable"]) == ("assembly", False)
    assert "Not interpretable" in _page(client, "risk_dashboard").text
    assert "Abundance (reads/kb" not in _page(client, "profile").text
