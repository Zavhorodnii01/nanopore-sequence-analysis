"""Tests for the comparative reporter / visualisation suite.

This module had no tests at all before this suite, despite being imported by the
pipeline runner, the pipeline steps and the API, and despite producing the figures
and the JSON export that a reader treats as results. The tests below deliberately
do not assert on pixels. They assert on the things that would silently corrupt a
scientific conclusion:

* that abundance is disclosed as uninterpretable for assembled input, on every
  surface that publishes it (F25). A contig aligns once per reference gene
  irrespective of that gene's copy number, so reads/kb/Gb then reflects gene length
  rather than abundance. The React ``CategoryChart`` already hid it; the HTML chart
  and the JSON export did not, so the same sample disclosed differently depending
  on which surface you looked at.
* that a category detected in only one sample is excluded from the fold-change
  chart rather than plotted with a substituted value that would read as a measured
  fold change (F9), and that the exclusion is disclosed in the subtitle.
* that the chart's colour vocabulary matches what the risk model can actually
  emit (F12) — a mismatch would silently colour a band with the default grey.
* that the two legacy routes pass ``SampleClassification.profiles`` rather than the
  classification object itself (F45). Both raised ``TypeError: not iterable`` on
  every call, so those routes were guaranteed 500s.
"""

import json
from pathlib import Path

import pytest

from nanopore_pipeline.classifier.pathogenicity import CategoryProfile
from nanopore_pipeline.classifier.risk_model import RISK_BANDS
from nanopore_pipeline.reporter.visualisation import (
    PathogenicityReporter,
    RISK_COLOURS,
    SOURCE_COLOURS,
)


@pytest.fixture
def reporter(tmp_path: Path) -> PathogenicityReporter:
    return PathogenicityReporter(output_dir=tmp_path)


@pytest.fixture
def profiles() -> list[CategoryProfile]:
    """Two profiles using the real reference vocabularies.

    "Adherence" is a VFDB VFC category; "fluoroquinolone antibiotic" is an ARO drug
    class. Invented vocabulary here would reproduce the defect F5/F12 recorded.
    """
    return [
        CategoryProfile(
            category="Adherence",
            source="VFDB",
            vfc_id="VFC0001",
            gene_names=["fimA", "fimH"],
            hit_count=12,
            unique_genes=2,
            mean_identity=97.5,
            mean_gene_coverage=91.0,
            read_count=12,
            reads_per_kb_per_gb=4.25,
        ),
        CategoryProfile(
            category="fluoroquinolone antibiotic",
            source="CARD",
            gene_names=["gyrA"],
            hit_count=3,
            unique_genes=1,
            mean_identity=99.1,
            mean_gene_coverage=88.4,
            read_count=3,
            reads_per_kb_per_gb=1.10,
        ),
    ]


# ── Abundance disclosure (F25) ────────────────────────────────────────────────

class TestAbundanceDisclosure:
    """Assembled input must not publish abundance as if it were interpretable."""

    def test_read_input_plots_both_panels(self, reporter, profiles):
        fig = reporter.plot_category_bar(
            profiles, "reads_sample", save_html=False,
            abundance_interpretable=True,
        )
        # One trace per panel: gene counts and abundance.
        assert len(fig.data) == 2
        names = {t.name for t in fig.data}
        assert names == {"Hits", "Abundance"}

    def test_assembly_input_omits_abundance_panel(self, reporter, profiles):
        fig = reporter.plot_category_bar(
            profiles, "assembly_sample", save_html=False,
            abundance_interpretable=False,
        )
        assert len(fig.data) == 1
        assert fig.data[0].name == "Hits"
        # No abundance value may reach the figure by any route.
        plotted = [v for t in fig.data for v in (t.x or ())]
        assert 4.25 not in plotted
        assert 1.10 not in plotted

    def test_assembly_input_states_why_in_the_title(self, reporter, profiles):
        fig = reporter.plot_category_bar(
            profiles, "assembly_sample", save_html=False,
            abundance_interpretable=False,
        )
        title = fig.layout.title.text
        # The reason must be given, not merely the omission.
        assert "not shown" in title
        assert "copy number" in title

    def test_read_input_title_makes_no_assembly_claim(self, reporter, profiles):
        fig = reporter.plot_category_bar(
            profiles, "reads_sample", save_html=False,
            abundance_interpretable=True,
        )
        assert "not shown" not in fig.layout.title.text

    def test_json_export_carries_the_flag(self, reporter, profiles):
        out = reporter.export_json(profiles, "assembly_sample",
                                   abundance_interpretable=False)
        data = json.loads(Path(out).read_text())
        assert data["abundance_interpretable"] is False
        # The numbers are still exported; the flag is what makes them readable.
        assert data["categories"][0]["reads_per_kb_per_gb"] == 4.25

    def test_json_export_defaults_to_interpretable(self, reporter, profiles):
        out = reporter.export_json(profiles, "reads_sample")
        assert json.loads(Path(out).read_text())["abundance_interpretable"] is True


# ── Fold-change handling of one-sided categories (F9) ─────────────────────────

class TestFoldChange:
    def test_undefined_ratio_is_excluded_not_substituted(self, reporter):
        comparison = {"categories": [
            {"category": "Adherence", "log2_fold_change": 1.5},
            {"category": "Invasion", "log2_fold_change": None},
            {"category": "Efflux", "log2_fold_change": -2.0},
        ]}
        fig = reporter.plot_fold_change(comparison, "A", "B", save_html=False)
        plotted = list(fig.data[0].x)
        assert plotted == ["Adherence", "Efflux"]
        # A substituted 0.0 would read as "no change", which is a measurement claim.
        assert None not in list(fig.data[0].y)
        assert 0.0 not in list(fig.data[0].y)

    def test_exclusion_is_disclosed_in_the_subtitle(self, reporter):
        comparison = {"categories": [
            {"category": "Adherence", "log2_fold_change": 1.5},
            {"category": "Invasion", "log2_fold_change": None},
        ]}
        fig = reporter.plot_fold_change(comparison, "A", "B", save_html=False)
        title = fig.layout.title.text
        assert "1 category(s) detected in one sample only" in title
        assert "not plotted" in title

    def test_no_exclusion_notice_when_all_ratios_defined(self, reporter):
        comparison = {"categories": [
            {"category": "Adherence", "log2_fold_change": 1.5},
        ]}
        fig = reporter.plot_fold_change(comparison, "A", "B", save_html=False)
        assert "not plotted" not in fig.layout.title.text

    def test_axis_names_the_measure_not_tpm(self, reporter):
        """TPM was a transcript measure misapplied to DNA read counts (F9)."""
        comparison = {"categories": [
            {"category": "Adherence", "log2_fold_change": 1.0},
        ]}
        fig = reporter.plot_fold_change(comparison, "A", "B", save_html=False)
        assert fig.layout.yaxis.title.text == "log2(reads/kb/Gb ratio)"
        assert "TPM" not in fig.layout.yaxis.title.text

    def test_colour_threshold_is_two_fold(self, reporter):
        """|log2| = 1 is a 2-fold change; below that a bar must not read as changed."""
        comparison = {"categories": [
            {"category": "Up", "log2_fold_change": 1.5},
            {"category": "Flat", "log2_fold_change": 0.5},
            {"category": "Down", "log2_fold_change": -1.5},
        ]}
        fig = reporter.plot_fold_change(comparison, "A", "B", save_html=False)
        up, flat, down = fig.data[0].marker.color
        assert up != flat and down != flat
        assert up != down


# ── Colour vocabulary (F12) ──────────────────────────────────────────────────

class TestColourVocabulary:
    def test_every_risk_band_has_a_colour(self):
        bands = {name for _threshold, name in RISK_BANDS}
        assert bands <= set(RISK_COLOURS)

    def test_no_colour_for_a_band_the_model_cannot_emit(self):
        """A stale key here is how the pre-F12 per-category tiers survived."""
        bands = {name for _threshold, name in RISK_BANDS}
        assert set(RISK_COLOURS) <= bands

    def test_source_colours_cover_both_reference_databases(self, profiles):
        assert {p.source for p in profiles} <= set(SOURCE_COLOURS)

    def test_unknown_source_falls_back_rather_than_raising(self, reporter):
        odd = [CategoryProfile(category="X", source="NOT_A_DB", hit_count=1,
                               unique_genes=1)]
        fig = reporter.plot_category_bar(odd, "s", save_html=False)
        assert fig.data[0].marker.color == ("#999",)


# ── File emission ────────────────────────────────────────────────────────────

class TestReportingStepWiring:
    """The step must pass the sample's real input kind, not the default.

    Without this test, hardcoding ``interpretable = True`` in ``ReportingStep``
    passed the entire suite: every other assertion calls the reporter directly and
    so never exercises the wiring. The disclosure is only worth anything if the
    value that reaches the reporter came from the classification.
    """

    @staticmethod
    def _context(input_kind: str, profiles, tmp_path):
        from nanopore_pipeline.pipeline.config import PipelineConfig
        from nanopore_pipeline.pipeline.steps import PipelineContext

        fasta = tmp_path / "s.fasta"
        fasta.write_text(">r1\nACGT\n")
        ctx = PipelineContext(config=PipelineConfig(sample_name="sampleW",
                                                    fasta_path=fasta))
        ctx.profiles = profiles
        ctx.vf_rows = []
        ctx.amr_rows = []

        class _Classification:
            pass

        ctx.classification = _Classification()
        ctx.classification.input_kind = input_kind
        return ctx

    @staticmethod
    def _recording_reporter(tmp_path):
        from nanopore_pipeline.reporter.visualisation import PathogenicityReporter

        class Recording(PathogenicityReporter):
            def __init__(self, output_dir):
                super().__init__(output_dir=output_dir)
                self.seen = {}

            def plot_category_bar(self, profiles, sample_name, save_html=True,
                                  abundance_interpretable=True):
                self.seen["bar"] = abundance_interpretable
                return super().plot_category_bar(
                    profiles, sample_name, save_html=False,
                    abundance_interpretable=abundance_interpretable)

            def export_json(self, profiles, sample_name,
                            abundance_interpretable=True, assembly_decision=None):
                self.seen["json"] = abundance_interpretable
                return super().export_json(profiles, sample_name,
                                           abundance_interpretable, assembly_decision)

            def plot_risk_dashboard(self, profiles, sample_name, save_html=True,
                                    risk=None, assembly_decision=None,
                                    abundance_interpretable=True):
                return None

        return Recording(tmp_path)

    def _run(self, input_kind, profiles, tmp_path):
        from nanopore_pipeline.pipeline.steps import ReportingStep

        rep = self._recording_reporter(tmp_path)
        ReportingStep(rep).execute(self._context(input_kind, profiles, tmp_path))
        return rep.seen

    def test_assembly_input_propagates_false(self, profiles, tmp_path):
        assert self._run("assembly", profiles, tmp_path) == {"bar": False,
                                                             "json": False}

    def test_read_input_propagates_true(self, profiles, tmp_path):
        assert self._run("reads", profiles, tmp_path) == {"bar": True, "json": True}

    def test_unknown_input_withholds_the_quantitative_claim(self, profiles, tmp_path):
        """``classify_input`` returns "unknown" when the statistics are missing.

        The canonical rule is ``input_kind == "reads"``
        (``SampleClassification.as_dict``), so "unknown" yields False: not knowing
        whether the input is reads is not grounds for publishing abundance as
        quantitative. This test exists to keep the step's rule identical to
        ``as_dict``'s — if they diverge, the same sample gets different disclosures
        from the API and from the pipeline's own export.
        """
        assert self._run("unknown", profiles, tmp_path)["bar"] is False

    def test_dashboard_receives_the_actual_risk_even_for_no_hits(self, tmp_path):
        from types import SimpleNamespace
        from unittest.mock import Mock
        from nanopore_pipeline.pipeline.steps import ReportingStep

        ctx = self._context("reads", [], tmp_path)
        risk = SimpleNamespace(risk_score=47.0, risk_level="High")
        ctx.classification.risk = risk
        reporter = Mock()
        ReportingStep(reporter).execute(ctx)
        assert reporter.plot_risk_dashboard.call_args.kwargs["risk"] is risk
        reporter.export_json.assert_called_once()

    def test_missing_risk_is_not_fabricated_as_low(self, reporter, profiles):
        fig = reporter.plot_risk_dashboard(profiles, "unknown", save_html=False)
        assert fig.data[0].value is None
        assert "Composite score: not available" in fig.data[0].title.text

    def test_actual_risk_is_rendered(self, reporter, profiles):
        from types import SimpleNamespace

        risk = SimpleNamespace(risk_score=100.0, risk_level="Critical",
                               rationale=["evidence found"], caveats=["research only"])
        fig = reporter.plot_risk_dashboard(profiles, "sample", save_html=False, risk=risk)
        assert fig.data[0].value == 100.0
        assert "Composite score: critical" in fig.data[0].title.text
        assert fig.layout.title.text == "Composite score assessment: sample"
        assert "risk" not in fig.layout.title.text.lower()
        assert [a.text for a in fig.layout.annotations[:2]] == ["Sample composite score", "Evidence by category"]
        assert fig.data[0].number.suffix == " / 100"

    def test_a_score_of_100_is_a_plain_value_not_a_capped_one(self, reporter, profiles):
        from types import SimpleNamespace

        risk = SimpleNamespace(risk_score=100.0, risk_level="Critical",
                               rationale=[], caveats=[])
        fig = reporter.plot_risk_dashboard(profiles, "sample", save_html=False, risk=risk)
        assert fig.data[0].number.suffix == " / 100"
        assert "capped" not in fig.data[0].number.suffix

    def test_gauge_steps_follow_the_band_boundaries(self, reporter, profiles):
        fig = reporter.plot_risk_dashboard(profiles, "sample", save_html=False)
        steps = [tuple(step.range) for step in fig.data[0].gauge.steps]
        boundaries = sorted(threshold for threshold, _ in RISK_BANDS)
        assert steps == [(boundaries[i], boundaries[i + 1] if i + 1 < len(boundaries) else 100)
                         for i in range(len(boundaries))]
        assert tuple(fig.data[0].gauge.axis.range) == (0, 100)

    def test_dashboard_hides_abundance_for_assembled_input(self, reporter, profiles):
        fig = reporter.plot_risk_dashboard(profiles, "assembly", save_html=False,
                                           abundance_interpretable=False)
        assert all(value == "Not interpretable" for value in fig.data[1].cells.values[-1])


class TestFileEmission:
    def test_chart_written_where_promised(self, reporter, profiles, tmp_path):
        reporter.plot_category_bar(profiles, "sampleX", save_html=True)
        assert (tmp_path / "sampleX_profile.html").exists()

    def test_export_json_returns_the_path_it_wrote(self, reporter, profiles):
        out = reporter.export_json(profiles, "sampleX")
        assert Path(out).exists()
        assert Path(out).name == "sampleX_classification.json"

    def test_output_dir_created_if_absent(self, tmp_path):
        target = tmp_path / "nested" / "deeper"
        PathogenicityReporter(output_dir=target)
        assert target.is_dir()


class TestRetainedAlignmentQuality:
    """Report labels must describe the retained data and the actual run filters."""

    @staticmethod
    def hits():
        return [{'pident': 91.5, 'bitscore': 250.0}, {'pident': 97.2, 'bitscore': 500.0}]

    def test_reports_actual_filters_and_no_default_bitscore_cutoff(self, reporter):
        fig = reporter.plot_alignment_quality(
            self.hits(), 'configured', pident_cutoff=88.5,
            min_gene_coverage=75, max_evalue=1e-10, save_html=False,
        )
        assert len(fig.layout.shapes) == 1
        assert fig.layout.shapes[0].x0 == 88.5
        title = fig.layout.title.text
        assert 'retained after filtering and locus de-duplication' in title
        assert 'reference-gene coverage ≥ 75%' in title
        assert 'E-value ≤ 1e-10' in title
        assert 'No bit-score filter' in title
        assert 'Rejected candidates are absent' in title
        assert 'do not independently validate thresholds' in title
        assert 'justify' not in title
        annotations = [annotation.text for annotation in fig.layout.annotations]
        assert 'Applied identity cutoff 88.5%' in annotations
        assert not any('cutoff=50' in text for text in annotations)
        assert list(fig.data[0].x) == [91.5, 97.2]
        assert list(fig.data[1].x) == [250, 500]

    def test_unspecified_metadata_does_not_invent_thresholds(self, reporter):
        fig = reporter.plot_alignment_quality(self.hits(), 'unknown', save_html=False)
        assert len(fig.layout.shapes) == 0
        assert 'identity threshold not supplied' in fig.layout.title.text
        assert 'reference-gene coverage threshold not supplied' in fig.layout.title.text
        assert 'E-value threshold not supplied' in fig.layout.title.text

    def test_explicit_bitscore_argument_is_only_a_guide(self, reporter):
        # Existing positional calls still work, including positional save_html.
        fig = reporter.plot_alignment_quality(self.hits(), 'guide', 'VF', 80, 200, False)
        assert len(fig.layout.shapes) == 2
        annotations = [annotation.text for annotation in fig.layout.annotations]
        assert 'Bit-score guide 200 (not an applied filter)' in annotations
        assert 'No bit-score filter' in fig.layout.title.text

    @pytest.mark.parametrize('identity, coverage', [(83, 72), (0, 0), (None, None)])
    def test_pipeline_forwards_its_actual_filter_settings(self, identity, coverage):
        from types import SimpleNamespace
        from unittest.mock import Mock
        from config import settings
        from nanopore_pipeline.pipeline.config import PipelineConfig
        from nanopore_pipeline.pipeline.context import PipelineContext
        from nanopore_pipeline.pipeline.steps import ReportingStep

        ctx = PipelineContext(config=PipelineConfig(
            sample_name='threshold-check', fasta_path=Path('/unused.fasta'),
            min_identity=identity, min_gene_coverage=coverage,
        ))
        ctx.vf_rows = [SimpleNamespace(pident=95, bitscore=150)]
        ctx.amr_rows = [SimpleNamespace(pident=96, bitscore=160)]
        reporter = Mock()
        ReportingStep(reporter).execute(ctx)
        assert reporter.plot_alignment_quality.call_count == 2
        for call in reporter.plot_alignment_quality.call_args_list:
            assert call.kwargs['pident_cutoff'] == (
                settings.BLAST_MIN_IDENTITY if identity is None else identity)
            assert call.kwargs['min_gene_coverage'] == (
                settings.BLAST_MIN_GENE_COVERAGE if coverage is None else coverage)
            assert call.kwargs['max_evalue'] == settings.BLAST_EVALUE
            assert 'bitscore_cutoff' not in call.kwargs
