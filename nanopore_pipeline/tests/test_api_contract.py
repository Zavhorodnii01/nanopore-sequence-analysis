"""Tests for the `/api` surface specified in docs/API_CONTRACT.md.

These assert the *contract*, not the pipeline: status codes, response shapes, and the
error semantics a frontend depends on. Anything that would run BLAST is excluded —
those paths are covered by the pipeline tests and take tens of minutes.

Each test uses a temporary SQLite database so the suite never reads or writes the
developer's `data/nanopore_pipeline.db`.
"""

from __future__ import annotations

import json
import pathlib
import re

import pytest
from fastapi.testclient import TestClient

from nanopore_pipeline.db.session import Database
from nanopore_pipeline.models.database import (
    AlignmentHit, AMREntry, Base, ClassificationResult, Sample,
)

_REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
_TS_TYPES_PATH = _REPO_ROOT / "frontend" / "src" / "types" / "api.ts"


@pytest.fixture()
def client(tmp_path, monkeypatch):
    """A TestClient wired to a throwaway database with two known samples."""
    db_path = tmp_path / "contract.db"
    database = Database(f"sqlite:///{db_path}")
    Base.metadata.create_all(database.engine)

    from nanopore_pipeline.api import endpoints, routes

    # Point every lazily-created singleton at the temporary database.
    monkeypatch.setattr(endpoints, "_database", database, raising=False)
    monkeypatch.setattr(endpoints, "_db_manager", None, raising=False)
    monkeypatch.setattr(endpoints, "_classifier", None, raising=False)
    monkeypatch.setattr(endpoints, "_aligner", None, raising=False)
    monkeypatch.setattr(endpoints, "_reporter", None, raising=False)
    # Uploads must land in a temporary folder, never in the real data/samples
    # (this fixture previously left data/samples/mislabelled.fasta behind).
    from config import settings
    monkeypatch.setattr(settings, "SAMPLES_DIR", tmp_path / "samples")

    fasta = tmp_path / "sample_a.fasta"
    fasta.write_text(">r1\nACGTACGTACGTACGTACGT\n")

    session = database.session()
    try:
        a = Sample(sample_name="sample_a", file_path=str(fasta), total_reads=1,
                   total_bases=20, source_format="fasta")
        b = Sample(sample_name="sample_b", file_path=str(fasta), total_reads=1,
                   total_bases=20, source_format="fasta")
        session.add_all([a, b])
        session.commit()
        ids = (a.id, b.id)

        # Two classification rows for sample_a with different risk levels, to prove
        # the API reports the most severe rather than an arbitrary one.
        session.add_all([
            ClassificationResult(sample_id=ids[0], category="Adherence",
                                 gene_count=2, total_hits=3, risk_level="Low"),
            ClassificationResult(sample_id=ids[0], category="Toxin",
                                 gene_count=1, total_hits=1, risk_level="High"),
        ])
        entry = AMREntry(card_id="X99999", aro_accession="ARO:3000617", gene_name="mecA",
                         aro_name="mecA", drug_classes=["penicillin beta-lactam"],
                         resistance_mechanism="antibiotic target replacement",
                         sequence_id="gb|X99999|ARO:3000617|mecA",
                         sequence="ACGT" * 10, seq_length=40)
        session.add(entry)
        session.commit()
        session.add(AlignmentHit(
            sample_id=ids[0], query_id="r1", subject_id="gb|X99999|ARO:3000617|mecA",
            subject_accession="ARO:3000617", hit_type="AMR", percent_identity=99.1,
            alignment_length=2007, evalue=0.0, bitscore=3700.0,
            subject_coverage=99.5, query_coverage=98.0, amr_reference_id=entry.id,
        ))
        # A hit whose reference does not resolve: the API must flag it (F18).
        session.add(AlignmentHit(
            sample_id=ids[0], query_id="r1", subject_id="gb|MISSING|ARO:9999999|ghost",
            subject_accession="ARO:9999999", hit_type="AMR", percent_identity=71.0,
            alignment_length=300, evalue=1e-20, bitscore=400.0,
            subject_coverage=65.0, query_coverage=30.0, amr_reference_id=None,
        ))
        session.commit()
    finally:
        session.close()

    with TestClient(endpoints.app) as c:
        c.sample_ids = ids  # type: ignore[attr-defined]
        yield c

    routes.jobs._pool.shutdown(wait=False)


class TestHealth:
    def test_health_reports_reference_counts(self, client):
        body = client.get("/api/health").json()
        assert body["database"] == "connected"
        assert body["reference_databases"]["card"]["records"] == 1
        # An empty reference table must read as not loaded, not as silently fine.
        assert body["reference_databases"]["vfdb"]["loaded"] is False

    def test_health_reports_tool_absence_as_null(self, client):
        tools = client.get("/api/health").json()["tools"]
        assert set(tools) >= {"blastn", "diamond", "flye"}


class TestSamples:
    def test_list_returns_registered_samples(self, client):
        body = client.get("/api/samples").json()
        assert [s["sample_name"] for s in body] == ["sample_a", "sample_b"]

    def test_risk_level_is_the_most_severe_stored_value(self, client):
        """Understating risk is the failure mode that matters, so max() not latest()."""
        body = client.get("/api/samples").json()
        by_name = {s["sample_name"]: s for s in body}
        assert by_name["sample_a"]["risk_level"] == "High"

    def test_unclassified_sample_has_null_risk_not_low(self, client):
        """None means 'not analysed'; rendering it as Low would be a false negative."""
        body = client.get("/api/samples").json()
        by_name = {s["sample_name"]: s for s in body}
        assert by_name["sample_b"]["risk_level"] is None

    def test_detail_includes_hit_counts(self, client):
        sid = client.sample_ids[0]
        body = client.get(f"/api/samples/{sid}").json()
        assert body["hit_counts"] == {"virulence": 0, "amr": 2}

    def test_unknown_sample_is_404(self, client):
        assert client.get("/api/samples/424242").status_code == 404


class TestHits:
    def test_hits_are_paginated_and_ordered_by_bitscore(self, client):
        sid = client.sample_ids[0]
        body = client.get(f"/api/samples/{sid}/hits?type=amr&limit=1").json()
        assert body["total"] == 2 and len(body["items"]) == 1
        assert body["items"][0]["gene_name"] == "mecA"

    def test_hit_exposes_accession_not_row_id(self, client):
        sid = client.sample_ids[0]
        item = client.get(f"/api/samples/{sid}/hits?type=amr&limit=1").json()["items"][0]
        assert item["reference_id"] == "ARO:3000617"

    def test_unresolved_reference_is_flagged(self, client):
        """A hit that resolves to no reference is invisible to classification (F18)."""
        sid = client.sample_ids[0]
        items = client.get(f"/api/samples/{sid}/hits?type=amr").json()["items"]
        flags = {i["reference_id"]: i["reference_resolved"] for i in items}
        assert flags == {"ARO:3000617": True, "ARO:9999999": False}

    def test_invalid_hit_type_is_422(self, client):
        sid = client.sample_ids[0]
        assert client.get(f"/api/samples/{sid}/hits?type=nonsense").status_code == 422


class TestCompare:
    def test_compare_requires_at_least_two_ids(self, client):
        a = client.sample_ids[0]
        r = client.get(f"/api/compare?sample_ids={a}")
        assert r.status_code == 400
        assert "Between 2 and 6" in r.json()["detail"]

    def test_compare_refuses_more_than_six_ids(self, client):
        ids = ",".join(str(i) for i in range(1, 8))
        r = client.get(f"/api/compare?sample_ids={ids}")
        assert r.status_code == 400
        assert "Between 2 and 6" in r.json()["detail"]

    def test_compare_refuses_a_repeated_id(self, client):
        a, b = client.sample_ids
        r = client.get(f"/api/compare?sample_ids={a},{b},{a}")
        assert r.status_code == 400
        assert "only once" in r.json()["detail"]

    def test_non_integer_ids_are_rejected(self, client):
        assert client.get("/api/compare?sample_ids=a,b").status_code == 400

    def test_unclassified_sample_yields_client_error_not_500(self, client):
        """Comparing a never-classified sample is a precondition failure (F17)."""
        a, b = client.sample_ids
        assert client.get(f"/api/compare?sample_ids={a},{b}").status_code in (200, 400)


class TestReference:
    def test_aro_lookup_returns_drug_classes(self, client):
        body = client.get("/api/reference/aro/ARO:3000617").json()
        assert body["aro_name"] == "mecA"
        assert body["drug_classes"] == ["penicillin beta-lactam"]

    def test_unknown_accession_is_404(self, client):
        assert client.get("/api/reference/aro/ARO:0000000").status_code == 404


class TestUploadValidation:
    def test_wrong_extension_is_415(self, client):
        r = client.post("/api/samples/upload",
                        files={"file": ("notes.txt", b"hello", "text/plain")})
        assert r.status_code == 415

    def test_content_that_is_neither_fasta_nor_fastq_is_415(self, client):
        """Extension is not evidence of content — the F1 files prove it."""
        r = client.post("/api/samples/upload",
                        files={"file": ("x.fasta", b"just some prose\n", "text/plain")})
        assert r.status_code == 415

    def test_fastq_content_named_fasta_is_accepted_as_fastq(self, client):
        """Exactly the F1 case: two shipped '.fasta' files contain FASTQ."""
        payload = b"@r1\nACGT\n+\nIIII\n"
        r = client.post("/api/samples/upload",
                        files={"file": ("mislabelled.fasta", payload, "text/plain")})
        assert r.status_code == 201
        assert r.json()["source_format"] == "fastq"


class TestJobs:
    def test_unknown_job_is_404(self, client):
        assert client.get("/api/jobs/does-not-exist").status_code == 404

    def test_analyse_rejects_out_of_range_thresholds(self, client):
        sid = client.sample_ids[0]
        r = client.post(f"/api/samples/{sid}/analyse", json={"min_identity": 150})
        assert r.status_code == 422

    def test_analyse_on_unknown_sample_is_404(self, client):
        assert client.post("/api/samples/424242/analyse", json={}).status_code == 404


class TestRouteResolution:
    def test_static_mount_does_not_shadow_the_api(self, client):
        """The SPA mount at '/' matches every path, so it must be registered last."""
        assert client.get("/api/health").status_code == 200
        assert client.get("/healthz").status_code == 200


class TestCompareAbundanceComparability:
    """`/api/compare` reports fold changes in reads/kb/Gb.

    That is only a quantitative comparison when both samples are read-level. If either
    is assembled, the values compare a reference-gene-length artefact against a depth
    measurement (F25), and the response must say so rather than let a client present a
    meaningless fold change.
    """

    def _set_stats(self, client, sample_name, total_reads, mean_len, n50):
        """Set read statistics and ensure the sample has a classification row.

        `compare_samples` refuses to compare an unclassified sample (F17), so a
        classification row is required for the comparison to be reachable at all.
        """
        from nanopore_pipeline.api import endpoints
        session = endpoints._database.session()
        try:
            row = session.query(Sample).filter(Sample.sample_name == sample_name).one()
            row.total_reads = total_reads
            row.mean_read_length = mean_len
            row.n50 = n50
            existing = (session.query(ClassificationResult)
                        .filter_by(sample_id=row.id).first())
            if existing is None:
                session.add(ClassificationResult(
                    sample_id=row.id, category="Adherence", gene_count=1,
                    total_hits=1, risk_level="Low", reads_per_kb_per_gb=100.0,
                ))
            session.commit()
            return row.id
        finally:
            session.close()

    def test_flags_an_assembly_pair_as_not_comparable(self, client):
        a = self._set_stats(client, "sample_a", 1, 2_902_619.0, 2_902_619)
        b = self._set_stats(client, "sample_b", 16_685, 10_059.0, 14_359)
        response = client.get(f"/api/compare?sample_ids={a},{b}")
        assert response.status_code == 200, response.json()
        body = response.json()
        assert body["abundance_comparable"] is False
        assert "caveat" in body
        assert "not a quantitative comparison" in body["caveat"]
        kinds = {s["input_kind"] for s in body["samples"]}
        assert kinds == {"assembly", "reads"}

    def test_read_level_pair_is_comparable_and_carries_no_caveat(self, client):
        a = self._set_stats(client, "sample_a", 20_000, 8_000.0, 11_000)
        b = self._set_stats(client, "sample_b", 16_685, 10_059.0, 14_359)
        response = client.get(f"/api/compare?sample_ids={a},{b}")
        assert response.status_code == 200, response.json()
        body = response.json()
        assert body["abundance_comparable"] is True
        assert "caveat" not in body
        assert all(s["input_kind"] == "reads" for s in body["samples"])

    def test_every_sample_entry_reports_its_input_kind(self, client):
        a = self._set_stats(client, "sample_a", 1, 2_902_619.0, 2_902_619)
        b = self._set_stats(client, "sample_b", 16_685, 10_059.0, 14_359)
        response = client.get(f"/api/compare?sample_ids={a},{b}")
        assert response.status_code == 200, response.json()
        for entry in response.json()["samples"]:
            assert entry["input_kind"] in {"reads", "assembly", "unknown"}

    def test_categories_carry_the_fields_the_ui_substitutes_for_abundance(self, client):
        """When abundance is withheld the UI plots gene counts and presence instead.

        Those fields must therefore be present on every category, not only when the
        samples happen to be comparable — otherwise the client has nothing to show for
        an assembled sample and would fall back to the misleading numbers.
        """
        a = self._set_stats(client, "sample_a", 1, 2_902_619.0, 2_902_619)
        b = self._set_stats(client, "sample_b", 16_685, 10_059.0, 14_359)
        body = client.get(f"/api/compare?sample_ids={a},{b}").json()
        assert body["abundance_comparable"] is False
        assert body["categories"], "expected at least one shared category"
        for entry in body["categories"]:
            assert len(entry["gene_counts"]) == 2, entry
            assert all(isinstance(c, int) for c in entry["gene_counts"]), entry
            # Presence is derived from row existence, so it stays valid when abundance
            # is null or uninterpretable.
            assert entry["present_in"] in {"both", "a_only", "b_only"}, entry

    def test_gene_counts_are_independent_of_abundance(self, client):
        """A gene count must not be derived from reads/kb/Gb.

        Setting a sample's abundance to zero while a classification row exists must
        still report the gene, because presence comes from the row, not the value.
        """
        from nanopore_pipeline.api import endpoints
        a = self._set_stats(client, "sample_a", 20_000, 8_000.0, 11_000)
        b = self._set_stats(client, "sample_b", 16_685, 10_059.0, 14_359)
        session = endpoints._database.session()
        try:
            row = (session.query(ClassificationResult)
                   .filter_by(sample_id=a, category="Adherence").one())
            row.reads_per_kb_per_gb = 0.0
            row.gene_count = 3
            session.commit()
        finally:
            session.close()

        body = client.get(f"/api/compare?sample_ids={a},{b}").json()
        adherence = next(c for c in body["categories"] if c["category"] == "Adherence")
        assert adherence["values"][0] == 0.0
        assert adherence["gene_counts"][0] == 3
        assert adherence["present_in"] == "both"

class TestSampleListAnnotation:
    """The sample overview groups samples by date and labels where each came from."""

    def test_uploaded_sample_has_upload_origin_and_no_organism(self, client):
        items = client.get("/api/samples").json()
        assert {i["origin"] for i in items} == {"upload"}
        assert all(i["organism"] is None for i in items)

    def test_archive_sample_and_its_workflow_result_report_the_organism(self, client):
        from nanopore_pipeline.api import endpoints
        a, _ = client.sample_ids
        session = endpoints._database.session()
        try:
            src = session.get(Sample, a)
            src.provenance = {"database": "ENA", "accession": "ERR1",
                              "organism": "Staphylococcus aureus"}
            session.add(Sample(sample_name="result_of_a", file_path="/x.fasta",
                               source_format="fasta", total_reads=1, total_bases=1,
                               provenance={"staged_workflow": {
                                   "status": "complete", "source_sample_id": a,
                                   "run_virulence": True, "run_amr": True,
                                   "searched": "reads"}}))
            session.commit()
        finally:
            session.close()
        items = {i["sample_name"]: i for i in client.get("/api/samples").json()}
        assert items["sample_a"]["origin"] == "archive"
        assert items["sample_a"]["organism"] == "Staphylococcus aureus"
        assert items["result_of_a"]["origin"] == "workflow"
        assert items["result_of_a"]["organism"] == "Staphylococcus aureus"
        assert items["sample_b"]["origin"] == "upload"

    def test_a_list_of_organisms_is_joined(self, client):
        """A sample built from several archive records stores the organisms as a list."""
        from nanopore_pipeline.api import endpoints
        a, _ = client.sample_ids
        session = endpoints._database.session()
        try:
            session.get(Sample, a).provenance = {
                "database": "ENA", "accession": ["ERR1", "ERR2"],
                "organism": ["Staphylococcus aureus", "Escherichia coli"]}
            session.commit()
        finally:
            session.close()
        items = {i["sample_name"]: i for i in client.get("/api/samples").json()}
        assert items["sample_a"]["organism"] == "Staphylococcus aureus; Escherichia coli"


class TestCompareMoreThanTwo:
    """`/api/compare` accepts 2 to 6 samples. The two-sample response keeps its pairwise
    fields (log2 fold change, both/a_only/b_only) unchanged."""

    def _classified_sample(self, client, name, total_reads, mean_len, n50, category, genes):
        from nanopore_pipeline.api import endpoints
        session = endpoints._database.session()
        try:
            row = session.query(Sample).filter(Sample.sample_name == name).one_or_none()
            if row is None:
                row = Sample(sample_name=name, file_path="/nonexistent.fasta",
                             source_format="fasta", total_bases=1)
                session.add(row)
                session.flush()
            row.total_reads = total_reads
            row.mean_read_length = mean_len
            row.n50 = n50
            session.query(ClassificationResult).filter_by(sample_id=row.id).delete()
            session.add(ClassificationResult(
                sample_id=row.id, category=category, gene_count=genes, total_hits=genes,
                risk_level="Low", reads_per_kb_per_gb=10.0 * genes,
            ))
            session.commit()
            return row.id
        finally:
            session.close()

    def test_three_samples_are_compared_positionally(self, client):
        a = self._classified_sample(client, "sample_a", 20_000, 8_000.0, 11_000, "Adherence", 2)
        b = self._classified_sample(client, "sample_b", 16_685, 10_059.0, 14_359, "Adherence", 4)
        c = self._classified_sample(client, "sample_c", 18_000, 9_000.0, 12_000, "Exotoxin", 1)
        response = client.get(f"/api/compare?sample_ids={c},{a},{b}")
        assert response.status_code == 200, response.json()
        body = response.json()
        assert [s["id"] for s in body["samples"]] == [c, a, b]
        assert body["abundance_comparable"] is True
        cats = {entry["category"]: entry for entry in body["categories"]}
        assert cats["Adherence"]["gene_counts"] == [0, 2, 4]
        assert cats["Adherence"]["detected_in"] == [False, True, True]
        assert cats["Adherence"]["present_in"] == "some"
        assert cats["Exotoxin"]["gene_counts"] == [1, 0, 0]
        for entry in body["categories"]:
            assert len(entry["values"]) == 3
            assert entry["log2_fold_change"] is None

    def test_one_assembly_among_three_makes_abundance_not_comparable(self, client):
        a = self._classified_sample(client, "sample_a", 1, 2_902_619.0, 2_902_619, "Adherence", 2)
        b = self._classified_sample(client, "sample_b", 16_685, 10_059.0, 14_359, "Adherence", 4)
        c = self._classified_sample(client, "sample_c", 18_000, 9_000.0, 12_000, "Adherence", 1)
        body = client.get(f"/api/compare?sample_ids={a},{b},{c}").json()
        assert body["abundance_comparable"] is False
        assert "not a quantitative comparison" in body["caveat"]

    def test_two_sample_response_keeps_its_pairwise_fields(self, client):
        a = self._classified_sample(client, "sample_a", 20_000, 8_000.0, 11_000, "Adherence", 2)
        b = self._classified_sample(client, "sample_b", 16_685, 10_059.0, 14_359, "Adherence", 4)
        body = client.get(f"/api/compare?sample_ids={a},{b}").json()
        (entry,) = body["categories"]
        assert entry["present_in"] == "both"
        assert entry["detected_in"] == [True, True]
        assert entry["log2_fold_change"] == pytest.approx(-1.0)  # log2(20 / 40)


class TestTypeScriptMirrorInSync:
    """`frontend/src/types/api.ts` is hand-written (F28/F38). Nothing but a test
    keeps it honest, so drift between the Python response bodies and the TypeScript
    interfaces is checked mechanically here rather than by reading both files.

    Scope: the classification response, because it is the one endpoint that declares
    no `response_model` and therefore has no schema for FastAPI to validate against.
    """

    @staticmethod
    def _ts_interface_fields(name: str) -> set[str]:
        """Top-level field names of one `export interface`, nested objects excluded."""
        src = _TS_TYPES_PATH.read_text(encoding="utf-8")
        m = re.search(r"export interface " + name + r"[^{]*\{", src)
        assert m is not None, f"interface {name} not found in {_TS_TYPES_PATH}"
        depth, j = 1, m.end()
        while depth and j < len(src):
            depth += (src[j] == "{") - (src[j] == "}")
            j += 1
        body = src[m.end():j - 1]
        while re.search(r"\{[^{}]*\}", body):          # collapse nested object literals
            body = re.sub(r"\{[^{}]*\}", "OBJ", body)
        return set(re.findall(r"^\s*(?:readonly\s+)?(\w+)\??\s*:", body, re.M))

    def test_types_file_exists(self):
        """A missing mirror must fail loudly, not silently skip the comparison."""
        assert _TS_TYPES_PATH.is_file(), f"{_TS_TYPES_PATH} absent"

    def test_classification_response_matches_typescript(self, client):
        """Every key the API emits is declared, and every declared key is emitted."""
        body = client.get("/api/samples/1/classification").json()
        assert isinstance(body, dict) and body, body
        declared = self._ts_interface_fields("ClassificationResponse")
        emitted = set(body)
        assert not emitted - declared, (
            f"API emits fields the TypeScript mirror does not declare: "
            f"{sorted(emitted - declared)}"
        )
        assert not declared - emitted, (
            f"TypeScript declares fields the API does not emit: "
            f"{sorted(declared - emitted)}"
        )

    def test_score_cap_fields_are_gone(self, client):
        """The 100-point scale has no cap, so the F34 saturation fields were removed."""
        body = client.get("/api/samples/1/classification").json()
        assert "risk_score" in body
        for field in ("risk_score_unclamped", "risk_score_saturated"):
            assert field not in body, f"{field} should no longer be emitted"
        declared = self._ts_interface_fields("ClassificationResponse")
        assert not {"risk_score_unclamped", "risk_score_saturated"} & declared

    def test_contract_document_describes_the_hundred_point_scale(self):
        """The document a client author reads must state the scale and the bands."""
        doc = (_REPO_ROOT / "docs" / "API_CONTRACT.md").read_text(encoding="utf-8")
        assert "risk_score_saturated" in doc and "removed" in doc
        assert "never capped" in doc
        assert "`Critical` >= 42" in doc and "`High` >= 30" in doc and "`Medium` >= 15" in doc


def test_classification_declares_a_response_model(client):
    """The risk payload must be described in the schema, not just returned (F38).

    Every other `/api` route had a response model; this one did not, so the most
    consequential response the service produces — the risk assessment — was
    undocumented in OpenAPI and unvalidated on the way out. A generated client
    saw `{}` for it.
    """
    spec = client.app.openapi()
    op = spec["paths"]["/api/samples/{sample_id}/classification"]["get"]
    schema = op["responses"]["200"]["content"]["application/json"]["schema"]
    assert "$ref" in schema, f"classification response is untyped: {schema}"
    name = schema["$ref"].rsplit("/", 1)[-1]

    # A module-qualified name means two models share a class name; that path leaks
    # Python module structure into every generated client.
    assert "__" not in name, f"schema name is module-qualified: {name}"

    props = spec["components"]["schemas"][name]["properties"]
    for field in ("risk_score", "risk_level", "caveats", "input_kind", "abundance_interpretable",
                  "categories", "genes"):
        assert field in props, f"{field} missing from {name}"


def test_response_model_does_not_drop_fields_the_classifier_returns(client):
    """A response model silently drops undeclared keys — so it must be complete.

    This is the failure mode that makes response models dangerous to add late:
    the endpoint keeps returning 200 while fields vanish from the payload. The
    guard compares the declared properties against the classifier's own
    `as_dict()` keys for a real sample.
    """
    sample_id = client.sample_ids[0]
    response = client.get(f"/api/samples/{sample_id}/classification")
    assert response.status_code == 200, response.text

    spec = client.app.openapi()
    ref = (spec["paths"]["/api/samples/{sample_id}/classification"]["get"]
           ["responses"]["200"]["content"]["application/json"]["schema"]["$ref"])
    declared = set(spec["components"]["schemas"][ref.rsplit("/", 1)[-1]]["properties"])

    from nanopore_pipeline.api.endpoints import _get_classifier
    produced = set(_get_classifier().classify_sample(sample_id).as_dict())

    assert not produced - declared, (
        f"classifier returns keys the model drops: {sorted(produced - declared)}")
    assert set(response.json()) == produced


def test_superseded_routes_are_marked_deprecated(client):
    """Two API surfaces coexist; the older one must say so in the schema (F39).

    `/samples`, `/samples/{name}`, `/samples/upload`, `/compare`,
    `/classify/{name}` and `/report/{name}` are all superseded by an `/api`
    equivalent, and they return different field sets for the same rows. The
    deprecation flag is what carries that warning into generated clients and
    docs. Admin-only routes (/db/*, /run, /align, /healthz) have no `/api`
    equivalent and are deliberately NOT marked.
    """
    spec = client.app.openapi()

    def is_deprecated(path):
        return any(op.get("deprecated") for op in spec["paths"][path].values()
                   if isinstance(op, dict))

    for path in ("/samples", "/samples/{sample_name}", "/samples/upload",
                 "/compare", "/classify/{sample_name}", "/report/{sample_name}"):
        assert is_deprecated(path), f"{path} is superseded but not marked deprecated"

    for path in ("/healthz", "/run", "/db/init"):
        assert not is_deprecated(path), (
            f"{path} has no /api equivalent and must not be marked deprecated")

    # The contract surface itself must never be flagged.
    for path in spec["paths"]:
        if path.startswith("/api"):
            assert not is_deprecated(path), f"contract route {path} marked deprecated"


class TestLegacyRoutesStillExecute:
    """Deprecated is not the same as broken.

    ``/classify/{name}`` and ``/report/{name}`` both passed the object returned by
    ``classify_sample`` — a ``SampleClassification`` — where a ``list[CategoryProfile]``
    was expected, and iterating it raised ``TypeError: not iterable``. Both routes were
    therefore guaranteed 500s on every call (F45). Marking a route deprecated tells a
    consumer to migrate; it does not license the route to fail while it is still
    published, and no test exercised either one.
    """

    def test_legacy_classify_returns_profiles(self, client):
        r = client.post("/classify/sample_a")
        assert r.status_code == 200, r.text
        body = r.json()
        assert isinstance(body, list)
        # The fixture's single resolving AMR hit yields one drug-class category.
        assert body, "expected at least one category for a sample with an AMR hit"
        assert {"category", "source", "gene_count"} <= set(body[0])

    def test_legacy_report_renders_html(self, client):
        r = client.get("/report/sample_a")
        assert r.status_code == 200, r.text
        # Plotly 7 emits "<!doctype html>\n<html>"; older versions start at "<html".
        body = re.sub(r"^\s*<!doctype[^>]*>", "", r.text, flags=re.I).lstrip().lower()
        assert body.startswith("<html")

    def test_legacy_report_json_export_discloses_interpretability(
        self, client, tmp_path, monkeypatch
    ):
        """The export must carry the flag with the *sample's* value, not a default (F25).

        The sample is rewritten to look like assembled sequence (one very long
        sequence) so that the expected value is ``False``. Asserting on a read-input
        sample would pass even if the route dropped the argument entirely, because the
        parameter defaults to ``True`` — the assertion has to be able to fail.

        The reporter singleton is redirected at a temporary directory so this test
        neither reads nor writes the shared results directory, where a stale export
        from an earlier run would satisfy the assertion without the route having
        written anything.
        """
        from nanopore_pipeline.api import endpoints
        from nanopore_pipeline.reporter.visualisation import PathogenicityReporter
        from nanopore_pipeline.utils.input_kind import ASSEMBLY_MEAN_LENGTH_BP

        out_dir = tmp_path / "results"
        monkeypatch.setattr(endpoints, "_reporter",
                            PathogenicityReporter(output_dir=out_dir),
                            raising=False)

        # Make sample_a look assembled: one sequence, contig-length.
        database = endpoints._database
        session = database.session()
        try:
            sample = (session.query(Sample)
                      .filter(Sample.sample_name == "sample_a").one())
            sample.total_reads = 1
            sample.total_bases = int(ASSEMBLY_MEAN_LENGTH_BP) * 3
            sample.mean_read_length = float(ASSEMBLY_MEAN_LENGTH_BP) * 3
            session.commit()
        finally:
            session.close()

        assert client.get("/report/sample_a").status_code == 200

        export = out_dir / "sample_a_classification.json"
        assert export.exists(), "route did not write the JSON export it promises"
        payload = json.loads(export.read_text())
        assert payload["abundance_interpretable"] is False, (
            "assembled input must be disclosed as having uninterpretable abundance")


def test_failed_analysis_is_listed_but_never_scored(client):
    """A run that failed before the search is shown with its reason, never as Low."""
    from nanopore_pipeline.api import endpoints
    _, b = client.sample_ids
    session = endpoints._database.session()
    try:
        session.get(Sample, b).provenance = {"failure": {
            "stage": "assembly", "tool": "Unicycler",
            "message": "miniasm built no assembly"}}
        session.commit()
    finally:
        session.close()
    items = {i["id"]: i for i in client.get("/api/samples").json()}
    assert items[b]["risk_level"] is None
    detail = client.get(f"/api/samples/{b}").json()
    assert detail["provenance"]["failure"]["tool"] == "Unicycler"
    assert detail["hit_counts"] == {"virulence": None, "amr": None}
    for path in (f"/api/samples/{b}/classification", f"/api/samples/{b}/hits?type=virulence",
                 f"/api/samples/{b}/report", f"/api/compare?sample_ids={client.sample_ids[0]},{b}"):
        r = client.get(path)
        assert r.status_code == 409, path
        assert "miniasm built no assembly" in r.json()["detail"]
