"""
Module 4 -- Comparative Reporter / Visualisation Suite
Generates publication-quality charts for pathogenicity profiles:
  - Category bar charts (VF / AMR distribution)
  - Comparative heatmaps (sample vs. sample)
  - Fold-change plots on ``reads_per_kb_per_gb``, the length- and depth-normalised
    measure that replaced TPM (docs/AUDIT_FINDINGS.md F9)
  - Composite-score summary dashboards
Uses Plotly for interactive charts and Matplotlib/Seaborn for static exports.
"""

from __future__ import annotations

import json
import textwrap
from pathlib import Path
from typing import Optional

import plotly.graph_objects as go
import plotly.express as px
from plotly.subplots import make_subplots

from config import settings
from nanopore_pipeline.classifier.pathogenicity import CategoryProfile
from nanopore_pipeline.utils.logging_config import setup_logging

# File written per sample by export_assembly_decision and read by the API.
ASSEMBLY_DECISION_SUFFIX = "_assembly_decision.json"

logger = setup_logging("reporter.visualisation")

# Sample-level risk bands, matching risk_model.band_for_score. The previous palette
# keyed on "Critical"/"High"/"Medium"/"Low" tiers that were assigned per category;
# risk is now scored once per sample (docs/AUDIT_FINDINGS.md F12).
RISK_COLOURS = {
    "Critical": "#d62728",
    "High": "#ff7f0e",
    "Medium": "#ffbb33",
    "Low": "#2ca02c",
}

# Categories are coloured by which reference database defined them, so that a reader
# can tell a VFDB virulence category from an ARO drug class at a glance.
SOURCE_COLOURS = {
    "VFDB": "#1f77b4",
    "CARD": "#ff7f0e",
}


def _wrap(text: str, width: int = 150) -> list[str]:
    """Break text into lines; Plotly annotations do not wrap."""
    return textwrap.wrap(text, width, break_long_words=False, break_on_hyphens=False) or [""]


class PathogenicityReporter:
    """Generates visual reports from classification profiles."""

    def __init__(self, output_dir: Path = settings.RESULTS_DIR):
        self.output_dir = output_dir
        self.output_dir.mkdir(parents=True, exist_ok=True)
        logger.info("PathogenicityReporter output_dir=%s", output_dir)

    # ── Single-sample bar chart ───────────────────────────────────────────

    def plot_category_bar(
        self,
        profiles: list[CategoryProfile],
        sample_name: str,
        save_html: bool = True,
        abundance_interpretable: bool = True,
    ) -> go.Figure:
        # Bars are coloured by source database, not by risk. Risk is assessed once for
        # the whole sample from all lines of evidence together; colouring each category
        # by a per-category tier (as this chart used to) implied that a category
        # carries a risk level of its own, which the risk model does not assert
        # (docs/AUDIT_FINDINGS.md F12).
        #
        # `abundance_interpretable` is False when the sample is assembled sequence
        # rather than reads (`SampleClassification.abundance_interpretable`, F25). The
        # abundance panel is then omitted rather than drawn: a contig aligns once per
        # reference gene irrespective of that gene's copy number, so reads/kb/Gb
        # becomes a function of gene length rather than of abundance. This mirrors what
        # the React CategoryChart does with the same flag, so the HTML export and the
        # web UI disclose the same limitation for the same sample.
        categories = [p.category for p in profiles]
        hit_counts = [p.hit_count for p in profiles]
        colours = [SOURCE_COLOURS.get(p.source, "#999") for p in profiles]
        abundances = [p.reads_per_kb_per_gb for p in profiles]

        titles = ["Genes detected by category"]
        if abundance_interpretable:
            titles.append("Abundance (reads/kb of gene/Gb sequenced)")

        fig = make_subplots(
            rows=1, cols=len(titles),
            subplot_titles=tuple(titles),
            shared_yaxes=True,
        )

        fig.add_trace(
            go.Bar(
                y=categories, x=hit_counts, orientation="h",
                marker_color=colours, name="Hits",
                text=[f"{c} hits / {g} genes"
                      for c, g in zip(hit_counts, [p.unique_genes for p in profiles])],
                textposition="auto",
            ),
            row=1, col=1,
        )

        if abundance_interpretable:
            fig.add_trace(
                go.Bar(
                    y=categories, x=abundances, orientation="h",
                    marker_color=colours, name="Abundance",
                    text=[f"{t:.2f}" for t in abundances],
                    textposition="auto",
                ),
                row=1, col=2,
            )

        subtitle = ("Categories are VFDB VFC classes (blue) and ARO drug classes "
                    "(orange)")
        if not abundance_interpretable:
            subtitle += ("<br>Assembled input: presence/absence and gene counts only. "
                         "Abundance is not shown because a contig aligns once per "
                         "reference gene regardless of copy number.")

        fig.update_layout(
            title=dict(text=(f"Detected virulence and resistance determinants: {sample_name}<br>"
                             f"<sub>{subtitle}</sub>"),
                       yref="container", y=1, yanchor="top", pad=dict(t=20)),
            height=max(400, len(categories) * 40 + 200),
            margin=dict(t=125),   # room for the subtitle above the panel titles
            showlegend=False,
        )

        if save_html:
            out = self.output_dir / f"{sample_name}_profile.html"
            fig.write_html(str(out))
            logger.info("Saved bar chart -> %s", out)

        return fig

    # ── Comparative heatmap ───────────────────────────────────────────────

    def plot_comparison_heatmap(
        self,
        comparison: dict,
        sample_a_name: str,
        sample_b_name: str,
        save_html: bool = True,
    ) -> go.Figure:
        # ``comparison`` is {"samples": [...], "categories": [ {...}, ... ]}. Values are
        # reads/kb/Gb, normalised once per sample and therefore comparable between
        # samples; the TPM this chart used to display was a transcript measure that
        # does not apply to DNA read counts (docs/AUDIT_FINDINGS.md F9).
        rows = comparison.get("categories", [])
        categories = [r["category"] for r in rows]
        values_a = [r["values"][0] for r in rows]
        values_b = [r["values"][1] for r in rows]

        fig = go.Figure()

        fig.add_trace(go.Heatmap(
            z=[values_a, values_b],
            x=categories,
            y=[sample_a_name, sample_b_name],
            colorscale="YlOrRd",
            text=[[f"{v:.2f}" for v in values_a], [f"{v:.2f}" for v in values_b]],
            texttemplate="%{text}",
            colorbar_title="reads/kb/Gb",
        ))

        fig.update_layout(
            title=(f"Detected determinants: {sample_a_name} vs {sample_b_name}<br>"
                   f"<sub>Abundance in reads per kb of reference gene per Gb sequenced"
                   f"</sub>"),
            xaxis_title="Category (VFDB VFC / ARO drug class)",
            height=400,
        )

        if save_html:
            out = self.output_dir / f"compare_{sample_a_name}_vs_{sample_b_name}_heatmap.html"
            fig.write_html(str(out))
            logger.info("Saved heatmap -> %s", out)

        return fig

    # ── Fold-change bar chart ─────────────────────────────────────────────

    def plot_fold_change(
        self,
        comparison: dict,
        sample_a_name: str,
        sample_b_name: str,
        save_html: bool = True,
    ) -> go.Figure:
        # Categories present in only one sample have an undefined ratio (division by
        # zero). They are excluded from the bar chart and listed in the subtitle
        # instead, rather than being plotted with a substituted value that would read
        # as a measured fold change.
        rows = comparison.get("categories", [])
        plotted = [r for r in rows if r.get("log2_fold_change") is not None]
        one_sided = [r["category"] for r in rows if r.get("log2_fold_change") is None]

        categories = [r["category"] for r in plotted]
        log2fc = [r["log2_fold_change"] for r in plotted]
        # A 2-fold change in either direction is |log2| = 1.
        colours = ["#d62728" if v > 1 else "#2ca02c" if v < -1 else "#1f77b4"
                   for v in log2fc]

        fig = go.Figure(go.Bar(
            x=categories,
            y=log2fc,
            marker_color=colours,
            text=[f"{v:+.2f}" for v in log2fc],
            textposition="auto",
        ))

        fig.add_hline(y=0.0, line_dash="dash", line_color="gray",
                      annotation_text="No change")

        subtitle = "Positive = higher in " + sample_a_name
        if one_sided:
            subtitle += (f"; {len(one_sided)} category(s) detected in one sample only "
                         f"(ratio undefined, not plotted)")

        fig.update_layout(
            title=(f"Abundance log<sub>2</sub> fold change: {sample_a_name} / "
                   f"{sample_b_name}<br><sub>{subtitle}</sub>"),
            xaxis_title="Category",
            yaxis_title="log2(reads/kb/Gb ratio)",
            height=500,
        )

        if save_html:
            out = self.output_dir / f"fold_change_{sample_a_name}_vs_{sample_b_name}.html"
            fig.write_html(str(out))
            logger.info("Saved fold-change chart -> %s", out)

        return fig

    # ── Risk summary dashboard ────────────────────────────────────────────

    def plot_risk_dashboard(
        self,
        profiles: list[CategoryProfile],
        sample_name: str,
        save_html: bool = True,
        risk=None,
        assembly_decision: Optional[dict] = None,
        abundance_interpretable: bool = True,
    ) -> go.Figure:
        """Sample-level risk gauge plus the evidence table behind it.

        ``assembly_decision`` (assembly.selector.decision_record) adds a line saying
        which assembler ran and why, so the report states what was searched.

        This replaces a pie chart of "how many categories fall in each risk tier",
        which was not a meaningful quantity: risk is assessed once per sample from
        all lines of evidence jointly, so counting categories per tier double-counted
        the same evidence and produced a chart that grew with database size rather
        than with the sample's actual risk (docs/AUDIT_FINDINGS.md F12).

        ``risk`` is a ``RiskAssessment``. It is optional so that existing callers
        that pass only profiles still render the evidence table.
        """
        fig = make_subplots(
            rows=1, cols=2,
            specs=[[{"type": "indicator"}, {"type": "table"}]],
            subplot_titles=("Sample composite score", "Evidence by category"),
            column_widths=[0.32, 0.68],
        )

        score = getattr(risk, "risk_score", None)
        band = getattr(risk, "risk_level", "Not available")
        # The band is written as in the thesis and the web interface ("Composite score:
        # critical"). The score is the plain sum of the weights on a 0-100 scale, so
        # nothing is capped. The grey steps of the gauge follow the band boundaries in
        # risk_model.RISK_BANDS (Low < 15, Medium < 30, High < 42, Critical >= 42).
        fig.add_trace(
            go.Indicator(
                mode="gauge+number",
                value=score,
                number={"suffix": " / 100"},
                title={"text": f"<b>Composite score: {band.lower()}</b>"},
                gauge={
                    "axis": {"range": [0, 100]},
                    "bar": {"color": RISK_COLOURS.get(band, "#999")},
                    "steps": [
                        {"range": [0, 15], "color": "#f2f2f2"},
                        {"range": [15, 30], "color": "#e4e4e4"},
                        {"range": [30, 42], "color": "#d6d6d6"},
                        {"range": [42, 100], "color": "#c8c8c8"},
                    ],
                },
            ),
            row=1, col=1,
        )

        fig.add_trace(
            go.Table(
                columnwidth=[2.4, 0.8, 0.7, 0.7, 1, 1.1, 1.3],
                header=dict(values=["Category", "Source", "Genes", "Hits",
                                    "Mean identity %", "Gene coverage %",
                                    "reads/kb/Gb"]),
                cells=dict(values=[
                    [p.category for p in profiles],
                    [p.source for p in profiles],
                    [p.unique_genes for p in profiles],
                    [p.hit_count for p in profiles],
                    [f"{p.mean_identity:.1f}" for p in profiles],
                    [f"{p.mean_gene_coverage:.1f}" for p in profiles],
                    [f"{p.reads_per_kb_per_gb:.2f}" if abundance_interpretable
                     else "Not interpretable" for p in profiles],
                ]),
            ),
            row=1, col=2,
        )

        # The rationale and caveats are part of the result, not decoration: a score
        # without the reasons behind it is not interpretable.
        blocks: list[list[str]] = []
        if assembly_decision is not None:
            from nanopore_pipeline.assembly.selector import summarise_decision
            blocks.append(_wrap(summarise_decision(assembly_decision)))
        if risk is not None:
            reasons = [line for r in getattr(risk, "rationale", []) for line in _wrap(f"• {r}")]
            caveats = [line for c in getattr(risk, "caveats", []) for line in _wrap(f"• {c}")]
            blocks.append(["<b>Why this score</b>", *(reasons or ["• no evidence above threshold"])])
            blocks.append(["<b>Limitations</b>", *caveats])
        if not abundance_interpretable:
            blocks.append(_wrap("Abundance cannot be interpreted for this searched input. "
                                "If assembled, genes absent from the assembly may still be present "
                                "in the sample."))
        text = [line for i, block in enumerate(blocks) for line in ([""] if i else []) + block]

        # The table gets the height of all its rows, so none is hidden behind a scroll
        # bar, and the text gets its own space below, so it cannot cover the gauge.
        top, gauge_height = 90, 320
        plot_height = max(gauge_height, 60 + 42 * len(profiles))
        bottom = 40 + 16 * len(text)
        fig.data[0].domain.y = [1 - gauge_height / plot_height, 1]
        fig.update_layout(
            title=f"Composite score assessment: {sample_name}",
            height=top + plot_height + bottom,
            margin=dict(t=top, b=bottom),
            annotations=list(fig.layout.annotations) + ([dict(
                text="<br>".join(text), showarrow=False, xref="paper", yref="paper",
                x=0, y=0, yshift=-15, align="left", xanchor="left", yanchor="top",
                font=dict(size=11),
            )] if text else []),
        )

        if save_html:
            out = self.output_dir / f"{sample_name}_risk_dashboard.html"
            fig.write_html(str(out))
            logger.info("Saved risk dashboard -> %s", out)

        return fig

    # ── Alignment quality distribution plots ─────────────────────────────

    def plot_alignment_quality(
        self,
        hits_data: list[dict],
        sample_name: str,
        hit_type: str = "VF",
        pident_cutoff: float | None = None,
        bitscore_cutoff: float | None = None,
        save_html: bool = True,
        *,
        min_gene_coverage: float | None = None,
        max_evalue: float | None = None,
    ) -> go.Figure:
        """Describe alignments retained after filtering and locus de-duplication.

        Rejected candidates are absent, so these distributions cannot independently
        justify or validate the filters. Callers should supply the actual run's
        identity, reference-gene coverage and E-value thresholds. Missing threshold
        metadata is disclosed rather than replaced with assumed values.

        ``bitscore_cutoff`` is retained for caller compatibility, but is only an
        optional visual guide: this pipeline does not apply a bit-score filter.
        ``save_html`` retains its original positional argument location.
        """
        if not hits_data:
            logger.warning("plot_alignment_quality: no hits supplied for %s", sample_name)
            return go.Figure()

        pidents = [h["pident"] for h in hits_data]
        bitscores = [h["bitscore"] for h in hits_data]

        fig = make_subplots(
            rows=1, cols=2,
            subplot_titles=(
                "% Identity Distribution",
                "Bit Score Distribution",
            ),
        )

        # Identity histogram
        fig.add_trace(
            go.Histogram(
                x=pidents, nbinsx=40,
                marker_color="#1f77b4", name="% Identity",
                hovertemplate="Identity: %{x:.1f}%<br>Count: %{y}<extra></extra>",
            ),
            row=1, col=1,
        )
        if pident_cutoff is not None:
            fig.add_vline(
                x=pident_cutoff, line_dash="dash", line_color="red",
                annotation_text=f"Applied identity cutoff {pident_cutoff:g}%",
                annotation_position="top right",
                row=1, col=1,
            )

        # Bitscore histogram
        fig.add_trace(
            go.Histogram(
                x=bitscores, nbinsx=40,
                marker_color="#2ca02c", name="Bit Score",
                hovertemplate="Bitscore: %{x:.1f}<br>Count: %{y}<extra></extra>",
            ),
            row=1, col=2,
        )
        if bitscore_cutoff is not None:
            fig.add_vline(
                x=bitscore_cutoff, line_dash="dash", line_color="grey",
                annotation_text=f"Bit-score guide {bitscore_cutoff:g} (not an applied filter)",
                annotation_position="top right",
                row=1, col=2,
            )

        thresholds = [
            f"identity ≥ {pident_cutoff:g}%" if pident_cutoff is not None
            else "identity threshold not supplied",
            f"reference-gene coverage ≥ {min_gene_coverage:g}%" if min_gene_coverage is not None
            else "reference-gene coverage threshold not supplied",
            f"E-value ≤ {max_evalue:g}" if max_evalue is not None
            else "E-value threshold not supplied",
        ]

        fig.update_layout(
            title=dict(text=(
                f"Retained Alignment Quality: {sample_name} ({hit_type})<br>"
                f"<sub>n={len(hits_data)} retained after filtering and locus de-duplication.<br>"
                + "; ".join(thresholds)
                + ". No bit-score filter.<br>Rejected candidates are absent; these plots do not "
                  "independently validate thresholds.</sub>"
            ), y=0.94, yanchor="top", x=0.055, xanchor="left"),
            showlegend=False,
            height=520,
            margin=dict(t=155),
        )
        fig.update_xaxes(title_text="% Identity", row=1, col=1)
        fig.update_xaxes(title_text="Bit Score", row=1, col=2)
        fig.update_yaxes(title_text="Number of hits", row=1, col=1)

        if save_html:
            out = self.output_dir / f"{sample_name}_{hit_type.lower()}_alignment_quality.html"
            fig.write_html(str(out))
            logger.info("Saved alignment quality chart -> %s", out)

        return fig

    # ── Benchmark heatmap (6-test comparison) ────────────────────────────

    def plot_benchmark_heatmap(
        self,
        test_results: list[dict],
        save_html: bool = True,
    ) -> go.Figure:
        """
        Generate a benchmark heatmap showing detection rate per category across
        all tests (T1–T6). Requested by supervisor as replacement for bar charts.

        Args:
            test_results: list of dicts, one per test, each with:
                {
                  "label":      str,           e.g. "T4 MRSA RefSeq"
                  "profiles":   list[CategoryProfile],
                  "recall":     dict[str, float] | None,  # for ground-truth tests
                  "difficulty": dict[str, str],            # from settings
                }
            save_html: write to results dir

        Detection rate per cell:
          - If recall dict is present for this test+category: use recall (0–1)
          - Otherwise: 1.0 if category was detected (hit_count > 0), else 0.0
        """
        from config import settings as cfg

        # Collect all categories across all tests
        all_cats: list[str] = []
        seen: set[str] = set()
        for tr in test_results:
            for p in tr["profiles"]:
                if p.category not in seen:
                    all_cats.append(p.category)
                    seen.add(p.category)
        all_cats = sorted(all_cats)

        test_labels = [tr["label"] for tr in test_results]

        # Build z-matrix (rows=categories, cols=tests)
        z: list[list[float]] = []
        text_matrix: list[list[str]] = []

        for cat in all_cats:
            row_z: list[float] = []
            row_text: list[str] = []

            for tr in test_results:
                recall_dict = tr.get("recall") or {}
                profiles_map = {p.category: p for p in tr["profiles"]}

                if cat in recall_dict:
                    val = recall_dict[cat]
                    row_z.append(val)
                    row_text.append(f"{val * 100:.0f}%")
                elif cat in profiles_map:
                    row_z.append(1.0)
                    row_text.append("100%")
                else:
                    row_z.append(0.0)
                    row_text.append("0%")

            z.append(row_z)
            text_matrix.append(row_text)

        # Sort rows by first column (T1) ascending — worst-detected categories at top
        if z and z[0]:
            order = sorted(range(len(all_cats)), key=lambda i: z[i][0])
            all_cats   = [all_cats[i]    for i in order]
            z          = [z[i]           for i in order]
            text_matrix = [text_matrix[i] for i in order]

        # Y-axis labels: category + full difficulty word
        y_labels = [
            f"{cat}  ({cfg.CATEGORY_DIFFICULTY.get(cat, 'Unknown')})"
            for cat in all_cats
        ]

        # Identify which tests have GFF ground truth for subtitle
        gt_labels = [tr["label"] for tr in test_results if tr.get("recall")]
        gt_note = (
            f"Ground-truth GFF recall used for: {', '.join(gt_labels)}. "
            "Remaining tests show presence/absence (100%/0%)."
            if gt_labels else
            "All tests show presence/absence detection (100%/0%)."
        )

        fig = go.Figure(go.Heatmap(
            z=z,
            x=test_labels,
            y=y_labels,
            text=text_matrix,
            texttemplate="%{text}",
            textfont={"size": 11},
            colorscale=[
                [0.0, "#d62728"],    # red   = not detected
                [0.5, "#ffbb33"],    # amber = partial recall
                [1.0, "#2ca02c"],    # green = fully detected
            ],
            zmin=0.0,
            zmax=1.0,
            colorbar=dict(
                title="Detection Rate",
                tickvals=[0, 0.5, 1],
                ticktext=["0%", "50%", "100%"],
            ),
        ))

        fig.update_layout(
            title=(
                f"Benchmark Heatmap — Pathogenicity Gene Detection Rate<br>"
                f"<sup>{gt_note} Sorted by T1 detection (worst → best).</sup>"
            ),
            xaxis=dict(title="Test", side="bottom", tickangle=-20),
            yaxis=dict(title="Category", autorange="reversed"),
            height=max(500, len(all_cats) * 35 + 200),
            margin=dict(l=260, r=80, t=130, b=80),
        )

        if save_html:
            out = self.output_dir / "benchmark_heatmap.html"
            fig.write_html(str(out))
            logger.info("Saved benchmark heatmap -> %s", out)

        return fig

    # ── 3-Way comparison report (5-section HTML) ─────────────────────────

    def generate_comparison_report(
        self,
        tests: list[dict],
        results: list,  # list[PipelineResult]
        output_name: str = "comparison_report",
        save_html: bool = True,
    ) -> Path:
        """
        Generate the 5-section comparison report from real pipeline results.

        Sections:
          1. Input Data — fasta stats per test
          2. Assembly   — contig counts, N50, contig length histogram
          3. Annotation — contigs/sequences with gene hits
          4. Classification table — all categories, sortable/filterable
          5. Visual analysis — 4 Plotly charts embedded as JSON
        """
        import json as _json

        def _fmt(n: int) -> str:
            return f"{n:,}"

        def _bins(lengths: list[int], n_bins: int = 10) -> tuple[list[str], list[int]]:
            """Pre-bin a length list into n_bins equal-width buckets."""
            if not lengths:
                return [], []
            lo, hi = min(lengths), max(lengths)
            if lo == hi:
                return [f"{lo // 1000}k"], [len(lengths)]
            step = (hi - lo) / n_bins
            edges = [lo + i * step for i in range(n_bins + 1)]
            counts = [0] * n_bins
            labels = []
            for i in range(n_bins):
                lo_k = edges[i] / 1000
                hi_k = edges[i + 1] / 1000
                labels.append(f"{lo_k:.0f}–{hi_k:.0f}k")
                for l in lengths:
                    if edges[i] <= l < edges[i + 1]:
                        counts[i] += 1
            # last edge inclusive
            for l in lengths:
                if l == edges[-1]:
                    counts[-1] += 1
            return labels, counts

        # ── colour constants ──────────────────────────────────────────────
        T_COLORS = ["#3f51b5", "#e65100", "#2e7d32", "#7b1fa2", "#00838f", "#f57f17"]
        HARD_C, MED_C, EASY_C = "#c62828", "#f9a825", "#00897b"
        DIFF_COLOR = {"Hard": HARD_C, "Medium": MED_C, "Easy": EASY_C}

        # ── collect per-test data ─────────────────────────────────────────
        entries = []
        for test, result in zip(tests, results):
            if not test.get("fasta", test.get("fasta_path", Path("x"))).exists() if hasattr(test.get("fasta", None), "exists") else False:
                continue
            entries.append((test, result))

        if not entries:
            raise ValueError("No valid test/result pairs to report")

        n = len(entries)
        colors = T_COLORS[:n]

        # ── build read-length histogram data ──────────────────────────────
        read_hist_data = []
        for test, result in entries:
            labels, counts = _bins(result.fasta_stats.read_lengths)
            read_hist_data.append({"labels": labels, "counts": counts})

        # ── build contig-length histogram data ────────────────────────────
        contig_hist_data = []
        for test, result in entries:
            ar = result.assembly_result
            if ar and ar.success and ar.contig_lengths:
                cl_sorted = sorted(ar.contig_lengths, reverse=True)
                labels = [f"Ctg {i+1}" for i in range(len(cl_sorted))]
                counts = [c // 1000 for c in cl_sorted]  # kbp
                contig_hist_data.append({
                    "labels": labels, "counts": counts,
                    "n50_kbp": round(ar.n50 / 1000, 1),
                    "n_contigs": ar.contigs,
                    "skipped": False,
                })
            else:
                contig_hist_data.append({"skipped": True})

        # ── category data for charts ──────────────────────────────────────
        DIFF = settings.CATEGORY_DIFFICULTY
        diff_order = {"Hard": 0, "Medium": 1, "Easy": 2}

        # collect all categories, sort Easy→Hard then alpha
        all_cats = sorted(
            {p.category for _, r in entries for p in r.profiles},
            key=lambda c: (diff_order.get(DIFF.get(c, "Medium"), 1), c)
        )

        # per-category hit counts for each test
        cat_hits = []
        for cat in all_cats:
            row = []
            for _, r in entries:
                p = next((x for x in r.profiles if x.category == cat), None)
                row.append(p.hit_count if p else 0)
            cat_hits.append(row)

        # annotation coverage
        annot_labels, annot_text, annot_y = [], [], []
        for (test, result), color in zip(entries, colors):
            ar = result.assembly_result
            if ar and ar.success:
                total_in = ar.contigs
                label = f"T{entries.index((test, result))+1} — {test['label'].split(' ', 1)[-1]}"
            else:
                total_in = result.fasta_stats.total_reads
                label = f"T{entries.index((test, result))+1} — {test['label'].split(' ', 1)[-1]}"
            annotated = result.annotated_queries
            pct = round(annotated / total_in * 100) if total_in else 0
            annot_labels.append(label)
            annot_y.append(pct)
            annot_text.append(f"{annotated} / {total_in} ({pct}%)")

        # drop T1→last for each category
        drop_vals, drop_colors = [], []
        for i, cat in enumerate(all_cats):
            h_first = cat_hits[i][0] if cat_hits[i] else 0
            h_last  = cat_hits[i][-1] if cat_hits[i] else 0
            d = round((h_first - h_last) / h_first * 100) if h_first else 0
            drop_vals.append(d)
            drop_colors.append(DIFF_COLOR.get(DIFF.get(cat, "Medium"), MED_C))

        # sort drop by value descending
        drop_order = sorted(range(len(all_cats)), key=lambda i: drop_vals[i], reverse=True)
        drop_cats_sorted  = [all_cats[i] for i in drop_order]
        drop_vals_sorted  = [drop_vals[i] for i in drop_order]
        drop_colors_sorted = [drop_colors[i] for i in drop_order]

        # average hits by tier
        tier_avgs = {}
        for tier in ("Easy", "Medium", "Hard"):
            avgs = []
            tier_cats = [c for c in all_cats if DIFF.get(c) == tier]
            for ti, (_, r) in enumerate(entries):
                hits = [p.hit_count for p in r.profiles if p.category in tier_cats]
                avgs.append(round(sum(hits) / len(tier_cats), 1) if tier_cats else 0)
            tier_avgs[tier] = avgs

        # ── HTML -----------------------------------------------------------
        test_labels_js = _json.dumps([t["label"] for t, _ in entries])
        colors_js       = _json.dumps(colors)
        annot_labels_js = _json.dumps(annot_labels)
        annot_y_js      = _json.dumps(annot_y)
        annot_text_js   = _json.dumps(annot_text)
        cats_js         = _json.dumps(all_cats)
        drop_cats_js    = _json.dumps(drop_cats_sorted)
        drop_vals_js    = _json.dumps(drop_vals_sorted)
        drop_colors_js  = _json.dumps(drop_colors_sorted)

        # per-test hit series for bar chart
        bar_series_js = _json.dumps([
            {"name": t["label"], "y": [cat_hits[ci][ti] for ci in range(len(all_cats))]}
            for ti, (t, _) in enumerate(entries)
        ])

        tier_labels_js = _json.dumps(["Easy", "Medium", "Hard"])
        tier_avgs_js   = _json.dumps([tier_avgs[t] for t in ("Easy", "Medium", "Hard")])

        # zone dividers for bar chart (after Easy / after Medium)
        n_easy   = sum(1 for c in all_cats if DIFF.get(c) == "Easy")
        n_medium = sum(1 for c in all_cats if DIFF.get(c) == "Medium")
        div1 = n_easy - 0.5
        div2 = n_easy + n_medium - 0.5

        # read histograms js
        read_hist_js = _json.dumps(read_hist_data)
        contig_hist_js = _json.dumps(contig_hist_data)

        # ── Section 1 cards ───────────────────────────────────────────────
        input_cards_html = ""
        for idx, (test, result) in enumerate(entries):
            fs = result.fasta_stats
            color = colors[idx]
            label = test["label"]
            is_ref = result.fasta_stats.total_reads <= 10
            rows = []
            if is_ref:
                rows.append(("Sequences", _fmt(fs.total_reads) + " (whole genome)"))
            else:
                rows.append(("Reads", _fmt(fs.total_reads)))
            rows.append(("Total bases", f"{fs.total_bases:,} bp"))
            if not is_ref:
                rows.append(("Mean read length", f"{fs.mean_read_length:,.0f} bp"))
            rows.append(("GC content", f"{fs.mean_gc_content:.1f}%"))
            rows.append(("Error rate", "0% (reference)" if is_ref else "~10% (Nanopore)"))
            source = test.get("source_tag", "")
            rows_html = "".join(
                f'<div class="stat-row"><span class="stat-label">{k}</span>'
                f'<span class="stat-val">{v}</span></div>'
                for k, v in rows
            )
            source_html = f'<span class="source-tag">{source}</span>' if source else ""
            input_cards_html += f"""
            <div class="stat-card" style="border-top:4px solid {color}">
              <h3>{label}</h3>
              {rows_html}
              {source_html}
            </div>"""

        # ── Section 2 cards ───────────────────────────────────────────────
        assembly_cards_html = ""
        for idx, (test, result) in enumerate(entries):
            color = colors[idx]
            label = test["label"]
            ar = result.assembly_result
            if ar and ar.success:
                n_in = result.fasta_stats.total_reads
                tool_label = ar.assembly_dir.name if ar.assembly_dir and "flye" in str(ar.assembly_dir).lower() else "Unicycler (normal)"
                if ar.assembly_dir and "flye" in str(ar.assembly_dir).lower():
                    tool_label = "Flye"
                rows_html = (
                    f'<div class="stat-row"><span class="stat-label">Tool</span>'
                    f'<span class="stat-val" style="color:#00695c;">{tool_label}</span></div>'
                    f'<div class="stat-row"><span class="stat-label">Input reads → contigs</span>'
                    f'<span class="stat-val" style="color:#00695c;">{_fmt(n_in)} → {ar.contigs}</span></div>'
                    f'<div class="stat-row"><span class="stat-label">Assembly N50</span>'
                    f'<span class="stat-val" style="color:#00695c;">{ar.n50:,} bp</span></div>'
                    f'<div class="stat-row"><span class="stat-label">Total assembled</span>'
                    f'<span class="stat-val" style="color:#00695c;">{ar.total_bases:,} bp</span></div>'
                )
                assembly_cards_html += f"""
                <div class="assembly-card done" style="border-left-color:{color}">
                  <h3>{label}</h3>{rows_html}
                </div>"""
            else:
                if test.get("assembly_mode", "").startswith("pre"):
                    reason = "Pre-assembled reference genome — no assembly needed"
                elif ar and ar.error_message:
                    reason = ar.error_message[:120]
                else:
                    reason = "Assembly skipped"
                assembly_cards_html += f"""
                <div class="assembly-card skipped">
                  <h3>{label}</h3>
                  <div class="stat-row"><span class="stat-label">Assembly</span>
                    <span class="stat-val" style="color:#9e9e9e;">Skipped</span></div>
                  <div class="stat-row"><span class="stat-label">Reason</span>
                    <span class="stat-val" style="color:#9e9e9e;font-size:.85em;">{reason}</span></div>
                </div>"""

        # ── Section 3 cards ───────────────────────────────────────────────
        annot_cards_html = ""
        for idx, (test, result) in enumerate(entries):
            color = colors[idx]
            label = test["label"]
            ar = result.assembly_result
            total_in = ar.contigs if (ar and ar.success) else result.fasta_stats.total_reads
            input_label = "contigs" if (ar and ar.success) else "sequences"
            annotated = result.annotated_queries
            pct = round(annotated / total_in * 100) if total_in else 0
            vf_cats = sum(1 for p in result.profiles if p.category in settings.VF_CATEGORIES)
            amr_cats = sum(1 for p in result.profiles if p.category in settings.AMR_CATEGORIES)
            annot_cards_html += f"""
            <div class="annot-card" style="border-top:4px solid {color}">
              <h3>{label}</h3>
              <div class="annot-row"><span>Input to BLAST</span>
                <span style="font-weight:600;color:{color};">{_fmt(total_in)} {input_label}</span></div>
              <div class="annot-row"><span>{input_label.capitalize()} with gene hits</span>
                <span style="font-weight:600;color:{color};">{_fmt(annotated)} / {_fmt(total_in)} ({pct}%)</span></div>
              <div class="annot-row"><span>Total unique genes</span>
                <span style="font-weight:600;">{result.total_unique_genes}</span></div>
              <div class="annot-row"><span>VF categories detected</span>
                <span style="font-weight:600;">{vf_cats} / {len(settings.VF_CATEGORIES)}</span></div>
              <div class="annot-row"><span>AMR categories detected</span>
                <span style="font-weight:600;">{amr_cats} / {len(settings.AMR_CATEGORIES)}</span></div>
            </div>"""

        # ── Section 4 table rows ──────────────────────────────────────────
        RISK_BADGE = {
            "Critical": '<span class="badge Critical">Critical</span>',
            "High":     '<span class="badge High">High</span>',
            "Medium":   '<span class="badge Medium">Medium</span>',
            "Low":      '<span class="badge Low">Low</span>',
        }
        DELTA_CLASS = {"pos": "delta-pos", "med": "delta-med", "low": "delta-low"}
        table_rows_html = ""
        for ci, cat in enumerate(all_cats):
            diff = DIFF.get(cat, "Medium")
            cat_type = "VF" if cat in settings.VF_CATEGORIES else "AMR"
            border_class = "cat-vf" if cat_type == "VF" else "cat-amr"
            diff_badge = f'<span class="diff-badge {diff}">{diff}</span>'
            # drop value
            h0 = cat_hits[ci][0] if cat_hits[ci] else 0
            hl = cat_hits[ci][-1] if cat_hits[ci] else 0
            drop_pct = round((h0 - hl) / h0 * 100) if h0 else 0
            delta_cls = "delta-pos" if drop_pct >= 60 else "delta-med" if drop_pct >= 40 else "delta-low"
            cells = f'<td class="{border_class}"><strong>{cat}</strong></td>'
            cells += f'<td>{cat_type}</td><td>{diff_badge}</td>'
            for ti, (_, r) in enumerate(entries):
                p = next((x for x in r.profiles if x.category == cat), None)
                hits = p.hit_count if p else 0
                risk_badge = RISK_BADGE.get(p.risk_level, "") if p else '<span class="badge Low">—</span>'
                cells += f'<td>{hits}</td><td>{risk_badge}</td>'
            cells += f'<td class="{delta_cls}" data-val="{drop_pct}">−{drop_pct}%</td>'
            table_rows_html += f'<tr data-type="{cat_type}" data-diff="{diff}">{cells}</tr>\n'

        # ── Table header ──────────────────────────────────────────────────
        th_tests = "".join(
            f'<th onclick="sortTable({3 + ti*2})">T{ti+1} Hits ↕</th>'
            f'<th>T{ti+1} Risk</th>'
            for ti in range(n)
        )
        last_col = 3 + n * 2
        th_all = (
            '<th onclick="sortTable(0)">Category ↕</th>'
            '<th onclick="sortTable(1)">Type ↕</th>'
            '<th onclick="sortTable(2)">Detectability ↕</th>'
            + th_tests +
            f'<th onclick="sortTable({last_col})">Drop T1→Tn ↕</th>'
        )

        html = f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8"/>
  <meta name="viewport" content="width=device-width, initial-scale=1.0"/>
  <title>Nanopore Sequence Analysis — Comparison Report</title>
  <script src="https://cdn.plot.ly/plotly-2.27.0.min.js"></script>
  <style>
    * {{ box-sizing: border-box; margin: 0; padding: 0; }}
    body {{ font-family: 'Segoe UI', sans-serif; background: #f4f6f9; color: #2c3e50; }}
    .header {{ background: linear-gradient(135deg, #1a237e, #283593); color: white; padding: 32px 40px; }}
    .header h1 {{ font-size: 1.8em; font-weight: 600; }}
    .header p  {{ margin-top: 6px; opacity: 0.8; font-size: 0.95em; }}
    .container {{ max-width: 1300px; margin: 0 auto; padding: 30px 20px; }}
    .section-title {{
      font-size: 1.1em; font-weight: 600; color: #1a237e;
      margin: 36px 0 14px; padding-bottom: 6px;
      border-bottom: 2px solid #c5cae9;
      display: flex; align-items: center; gap: 10px;
    }}
    .section-num {{
      background: #1a237e; color: white;
      width: 26px; height: 26px; border-radius: 50%;
      display: inline-flex; align-items: center; justify-content: center;
      font-size: 0.85em; font-weight: 700; flex-shrink: 0;
    }}
    .stats-grid {{ display: grid; grid-template-columns: repeat({n}, 1fr); gap: 16px; margin-bottom: 16px; }}
    .stat-card {{ background: white; border-radius: 10px; padding: 20px 24px; box-shadow: 0 1px 4px rgba(0,0,0,.08); }}
    .stat-card h3 {{ font-size: .85em; text-transform: uppercase; letter-spacing: .5px; color: #78909c; margin-bottom: 12px; }}
    .stat-row {{ display: flex; justify-content: space-between; padding: 5px 0; font-size: .9em; border-bottom: 1px solid #f0f0f0; }}
    .stat-row:last-child {{ border: none; }}
    .stat-label {{ color: #546e7a; }}
    .stat-val {{ font-weight: 600; color: #1a237e; }}
    .source-tag {{ display: inline-block; margin-top: 10px; padding: 4px 10px; background: #e8eaf6; color: #283593; border-radius: 6px; font-size: .78em; font-weight: 600; }}
    .two-col {{ display: grid; grid-template-columns: 1fr 1fr; gap: 16px; margin-top: 16px; }}
    .assembly-grid {{ display: grid; grid-template-columns: repeat({n}, 1fr); gap: 16px; margin-bottom: 16px; }}
    .assembly-card {{ background: white; border-radius: 10px; padding: 20px 24px; box-shadow: 0 1px 4px rgba(0,0,0,.08); border-left: 4px solid #607d8b; }}
    .assembly-card.skipped {{ border-left-color: #bdbdbd; background: #fafafa; }}
    .assembly-card.done {{ border-left-color: #00897b; }}
    .assembly-card h3 {{ font-size: .85em; text-transform: uppercase; letter-spacing: .5px; color: #78909c; margin-bottom: 12px; }}
    .annot-grid {{ display: grid; grid-template-columns: repeat({n}, 1fr); gap: 16px; }}
    .annot-card {{ background: white; border-radius: 10px; padding: 20px 24px; box-shadow: 0 1px 4px rgba(0,0,0,.08); }}
    .annot-card h3 {{ font-size: .82em; text-transform: uppercase; letter-spacing: .5px; color: #78909c; margin-bottom: 14px; }}
    .annot-row {{ display: flex; justify-content: space-between; padding: 5px 0; font-size: .88em; border-bottom: 1px solid #f0f0f0; }}
    .annot-row:last-child {{ border: none; }}
    .table-controls {{ display: flex; gap: 12px; margin-bottom: 12px; align-items: center; flex-wrap: wrap; }}
    .table-controls label {{ font-size: .85em; color: #546e7a; margin-right: 4px; }}
    .table-controls select {{ padding: 5px 10px; border: 1px solid #c5cae9; border-radius: 6px; font-size: .85em; background: white; color: #283593; cursor: pointer; }}
    .sort-hint {{ font-size: .8em; color: #90a4ae; margin-left: auto; }}
    table {{ width: 100%; border-collapse: collapse; background: white; border-radius: 10px; overflow: hidden; box-shadow: 0 1px 4px rgba(0,0,0,.08); }}
    th {{ background: #283593; color: white; padding: 11px 14px; font-size: .82em; text-align: left; font-weight: 500; cursor: pointer; user-select: none; white-space: nowrap; }}
    th:hover {{ background: #3949ab; }}
    td {{ padding: 10px 14px; font-size: .86em; border-bottom: 1px solid #f0f0f0; }}
    tr:last-child td {{ border: none; }}
    tr:hover td {{ background: #f8f9ff; }}
    .cat-vf  {{ border-left: 4px solid #3f51b5; }}
    .cat-amr {{ border-left: 4px solid #ff5722; }}
    .badge {{ display: inline-block; padding: 3px 10px; border-radius: 12px; font-size: .78em; font-weight: 600; }}
    .badge.Critical {{ background: #f3e5f5; color: #6a1b9a; }}
    .badge.High     {{ background: #e0f2f1; color: #00695c; }}
    .badge.Medium   {{ background: #e3f2fd; color: #1565c0; }}
    .badge.Low      {{ background: #fafafa; color: #757575; border: 1px solid #e0e0e0; }}
    .diff-badge {{ display: inline-block; padding: 2px 8px; border-radius: 8px; font-size: .76em; font-weight: 700; }}
    .diff-badge.Easy   {{ background: #e0f2f1; color: #00695c; }}
    .diff-badge.Medium {{ background: #fff8e1; color: #f57f17; }}
    .diff-badge.Hard   {{ background: #ffebee; color: #c62828; }}
    .delta-pos {{ color: #c62828; font-weight: 600; }}
    .delta-med {{ color: #e65100; font-weight: 600; }}
    .delta-low {{ color: #1565c0; font-weight: 600; }}
    .section-note {{ background: #e8eaf6; border-left: 3px solid #3f51b5; padding: 10px 16px; border-radius: 0 6px 6px 0; font-size: .84em; color: #37474f; margin-bottom: 16px; }}
    .charts-grid {{ display: grid; grid-template-columns: 1fr 1fr; gap: 20px; }}
    .chart-box {{ background: white; border-radius: 10px; padding: 20px; box-shadow: 0 1px 4px rgba(0,0,0,.08); }}
    .chart-box.full {{ grid-column: 1 / -1; }}
    .chart-title {{ font-size: .9em; font-weight: 600; color: #37474f; margin-bottom: 4px; }}
    .chart-sub {{ font-size: .8em; color: #90a4ae; margin-bottom: 12px; }}
    .footer {{ text-align: center; padding: 24px; font-size: .8em; color: #90a4ae; margin-top: 20px; }}
  </style>
</head>
<body>
<div class="header">
  <h1>Nanopore Sequence Analysis — Performance Report</h1>
  <p>{n}-Way Comparison</p>
</div>
<div class="container">

  <div class="section-title"><span class="section-num">1</span> Input Data Description</div>
  <div class="stats-grid">{input_cards_html}</div>

  <div class="two-col">
    <div class="chart-box">
      <div class="chart-title">Read Length Distributions</div>
      <div class="chart-sub">Length histogram for each test (Nanopore reads before assembly)</div>
      <div id="hist-reads"></div>
    </div>
    <div class="chart-box">
      <div class="chart-title">Note on Test 1</div>
      <div class="chart-sub" style="margin-top:40px;font-size:.9em;">
        Test 1 is a pre-assembled reference genome from NCBI (3 complete sequences).
        No read length distribution applies — the sequences are complete chromosomes, not raw reads.
      </div>
    </div>
  </div>

  <div class="section-title"><span class="section-num">2</span> Genome Assembly</div>
  <div class="section-note">
    Assembly reduces thousands of short overlapping reads into a smaller number of longer contiguous sequences (contigs).
    Reference genomes (Test 1) are already fully assembled and skip this step.
  </div>
  <div class="assembly-grid">{assembly_cards_html}</div>

  <div class="two-col" id="contig-hists-wrapper"></div>

  <div class="section-title"><span class="section-num">3</span> Annotation Results</div>
  <div class="section-note">
    Annotation = aligning assembled sequences against VFDB (virulence factors) and CARD (resistance genes) using BLAST.
  </div>
  <div class="annot-grid">{annot_cards_html}</div>

  <div class="section-title"><span class="section-num">4</span> Pathogenicity Classification</div>
  <div class="section-note">
    <strong>Detectability</strong> = how reliably BLAST detects this gene category given Nanopore error rate.
    <strong>Risk</strong> = biological danger level (independent from detectability).
    <strong>Drop T1→Tn</strong> = % reduction in hits from perfect reference to last test.
    Click column headers to sort. Use filters to narrow results.
  </div>
  <div class="table-controls">
    <div><label for="filter-type">Type:</label>
      <select id="filter-type" onchange="applyFilters()">
        <option value="all">All</option><option value="VF">VF only</option><option value="AMR">AMR only</option>
      </select></div>
    <div><label for="filter-diff">Detectability:</label>
      <select id="filter-diff" onchange="applyFilters()">
        <option value="all">All</option><option value="Hard">Hard</option>
        <option value="Medium">Medium</option><option value="Easy">Easy</option>
      </select></div>
    <span class="sort-hint">↑↓ Click column headers to sort</span>
  </div>
  <table id="classTable">
    <thead><tr>{th_all}</tr></thead>
    <tbody id="classTableBody">{table_rows_html}</tbody>
  </table>

  <div class="section-title"><span class="section-num">5</span> Visual Analysis</div>
  <div class="charts-grid">
    <div class="chart-box full">
      <div class="chart-title">Annotation Coverage — Sequences/Contigs with at Least One Gene Hit</div>
      <div id="chart-annot"></div>
    </div>
    <div class="chart-box full">
      <div class="chart-title">Hit Count Comparison (sorted Easy → Hard)</div>
      <div class="chart-sub">Zone labels show detectability tiers</div>
      <div id="chart-bar"></div>
    </div>
    <div class="chart-box">
      <div class="chart-title">Detection Drop-off T1→Tn (sorted by magnitude)</div>
      <div class="chart-sub">Bar color = detectability tier (red=Hard, amber=Medium, teal=Easy)</div>
      <div id="chart-dropoff"></div>
    </div>
    <div class="chart-box">
      <div class="chart-title">Average Gene Hits by Detectability Tier</div>
      <div class="chart-sub">Mean hit count per category within each detectability tier</div>
      <div id="chart-tier"></div>
    </div>
  </div>

</div>
<div class="footer">
  Nanopore Pathogenicity Diagnostic Pipeline &nbsp;|&nbsp;
  VFDB + CARD databases &nbsp;|&nbsp; Alignment: BLAST+ blastn &nbsp;|&nbsp; Assembly: Unicycler
</div>

<script>
const COLORS    = {colors_js};
const TEST_LBLS = {test_labels_js};
const CATS      = {cats_js};
const HARD_C = '{HARD_C}', MED_C = '{MED_C}', EASY_C = '{EASY_C}';
const READ_HISTS   = {read_hist_js};
const CONTIG_HISTS = {contig_hist_js};
const BAR_SERIES   = {bar_series_js};
const DROP_CATS    = {drop_cats_js};
const DROP_VALS    = {drop_vals_js};
const DROP_COLORS  = {drop_colors_js};
const ANNOT_LBL    = {annot_labels_js};
const ANNOT_Y      = {annot_y_js};
const ANNOT_TXT    = {annot_text_js};
const TIER_LBL     = {tier_labels_js};
const TIER_AVGS    = {tier_avgs_js};
const DIV1 = {div1}, DIV2 = {div2};
const N_EASY = {n_easy}, N_MED = {n_medium};

// ── Read length histograms ────────────────────────────────────────────────────
const readTraces = READ_HISTS
  .map((h, i) => ({{
    x: h.labels, y: h.counts, name: TEST_LBLS[i], type: 'bar',
    marker: {{color: COLORS[i], opacity: 0.8}},
  }}));
Plotly.newPlot('hist-reads', readTraces, {{
  barmode: 'group', height: 260,
  margin: {{t:10,b:55,l:65,r:10}},
  xaxis: {{title:'Read length (bp)', tickfont:{{size:10}}}},
  yaxis: {{title:'Number of reads (log scale)', type:'log'}},
  legend: {{orientation:'h', y:1.1, x:.5, xanchor:'center'}},
  plot_bgcolor:'#fff', paper_bgcolor:'#fff',
}});

// ── Contig length charts ──────────────────────────────────────────────────────
const contigWrapper = document.getElementById('contig-hists-wrapper');
CONTIG_HISTS.forEach((ch, i) => {{
  if (ch.skipped) return;
  const div = document.createElement('div');
  div.className = 'chart-box';
  div.innerHTML = `<div class="chart-title">${{TEST_LBLS[i]}} — Contig Length Distribution</div>
    <div class="chart-sub">${{ch.n_contigs}} contigs · N50 = ${{ch.n50_kbp}} kbp</div>
    <div id="contig-chart-${{i}}"></div>`;
  contigWrapper.appendChild(div);
  Plotly.newPlot(`contig-chart-${{i}}`, [{{
    x: ch.labels, y: ch.counts, type:'bar',
    marker: {{color: COLORS[i], opacity:0.85}},
    hovertemplate: '%{{x}}: %{{y}} kbp<extra></extra>',
  }}], {{
    height:220, margin:{{t:10,b:55,l:60,r:10}},
    xaxis:{{title:'Contig', tickfont:{{size:9}}, tickangle:-45}},
    yaxis:{{title:'Length (kbp)'}},
    plot_bgcolor:'#fff', paper_bgcolor:'#fff', showlegend:false,
  }});
}});

// ── Annotation coverage ───────────────────────────────────────────────────────
Plotly.newPlot('chart-annot', [{{
  x: ANNOT_LBL, y: ANNOT_Y, type:'bar',
  marker:{{color:COLORS}},
  text: ANNOT_TXT, textposition:'outside',
}}], {{
  height:300, margin:{{t:20,b:80,l:65,r:20}},
  yaxis:{{title:'% with gene hits', range:[0,115]}},
  plot_bgcolor:'#fff', paper_bgcolor:'#fff', showlegend:false,
}});

// ── Hit count bar chart Easy→Hard ─────────────────────────────────────────────
const barTraces = BAR_SERIES.map((s,i) => ({{
  name: s.name, x: CATS, y: s.y, type:'bar', marker:{{color: COLORS[i]}},
}}));
const nCats = CATS.length;
Plotly.newPlot('chart-bar', barTraces, {{
  barmode:'group', height:410,
  margin:{{t:55,b:145,l:55,r:20}},
  xaxis:{{tickangle:-42, tickfont:{{size:10}}}},
  yaxis:{{title:'Hit Count'}},
  legend:{{orientation:'h', y:-0.40, x:.5, xanchor:'center'}},
  plot_bgcolor:'#fff', paper_bgcolor:'#fff',
  shapes:[
    {{type:'line',x0:DIV1,x1:DIV1,y0:0,y1:1,yref:'paper',line:{{color:'#bdbdbd',dash:'dot',width:1.5}}}},
    {{type:'line',x0:DIV2,x1:DIV2,y0:0,y1:1,yref:'paper',line:{{color:'#bdbdbd',dash:'dot',width:1.5}}}},
  ],
  annotations:[
    {{x:DIV1/2,      y:1.1,xref:'x',yref:'paper',text:'← Easy',showarrow:false,font:{{color:EASY_C,size:12}}}},
    {{x:(DIV1+DIV2)/2, y:1.1,xref:'x',yref:'paper',text:'Medium',showarrow:false,font:{{color:MED_C,size:12}}}},
    {{x:(DIV2+nCats-1)/2, y:1.1,xref:'x',yref:'paper',text:'Hard →',showarrow:false,font:{{color:HARD_C,size:12}}}},
  ]
}});

// ── Drop-off chart ────────────────────────────────────────────────────────────
Plotly.newPlot('chart-dropoff', [{{
  x: DROP_CATS, y: DROP_VALS, type:'bar',
  marker:{{color: DROP_COLORS}},
  text: DROP_VALS.map(v=>v+'%'), textposition:'outside',
  hovertemplate:'%{{x}}<br>Drop: %{{y}}%<extra></extra>',
}}], {{
  height:400, margin:{{t:40,b:145,l:55,r:20}},
  xaxis:{{tickangle:-45, tickfont:{{size:10}}}},
  yaxis:{{title:'% Reduction in Hits', range:[0,105]}},
  plot_bgcolor:'#fff', paper_bgcolor:'#fff', showlegend:false,
  annotations:[
    {{x:.02,y:.97,xref:'paper',yref:'paper',text:'■ Hard',showarrow:false,font:{{color:HARD_C,size:11}}}},
    {{x:.15,y:.97,xref:'paper',yref:'paper',text:'■ Medium',showarrow:false,font:{{color:MED_C,size:11}}}},
    {{x:.30,y:.97,xref:'paper',yref:'paper',text:'■ Easy',showarrow:false,font:{{color:EASY_C,size:11}}}},
  ]
}});

// ── Tier average chart ────────────────────────────────────────────────────────
const tierTraces = TEST_LBLS.map((lbl,i) => ({{
  name:lbl, x:TIER_LBL, y:TIER_AVGS.map(t=>t[i]), type:'bar', marker:{{color:COLORS[i]}},
}}));
Plotly.newPlot('chart-tier', tierTraces, {{
  barmode:'group', height:360,
  margin:{{t:20,b:60,l:65,r:20}},
  xaxis:{{title:'Detectability Tier'}},
  yaxis:{{title:'Average gene hits per category'}},
  legend:{{orientation:'h', y:1.1, x:.5, xanchor:'center'}},
  plot_bgcolor:'#fff', paper_bgcolor:'#fff',
}});

// ── Table sort + filter ───────────────────────────────────────────────────────
let sortCol = -1, sortAsc = true;
const NUMERIC_COLS = Array.from({{length: {n}}}, (_, i) => 3 + i*2);

function sortTable(col) {{
  const tbody = document.getElementById('classTableBody');
  const rows  = Array.from(tbody.querySelectorAll('tr[data-type]'));
  if (sortCol === col) sortAsc = !sortAsc; else {{ sortCol = col; sortAsc = true; }}
  rows.sort((a, b) => {{
    let av = a.cells[col]?.textContent.trim() || '';
    let bv = b.cells[col]?.textContent.trim() || '';
    if (NUMERIC_COLS.includes(col)) return sortAsc ? parseInt(av)-parseInt(bv) : parseInt(bv)-parseInt(av);
    if (col === {last_col}) {{
      const an = parseFloat(a.cells[col]?.dataset.val)||0;
      const bn = parseFloat(b.cells[col]?.dataset.val)||0;
      return sortAsc ? an-bn : bn-an;
    }}
    return sortAsc ? av.localeCompare(bv) : bv.localeCompare(av);
  }});
  rows.forEach(r => tbody.appendChild(r));
  applyFilters();
}}

function applyFilters() {{
  const tv = document.getElementById('filter-type').value;
  const dv = document.getElementById('filter-diff').value;
  document.querySelectorAll('#classTableBody tr[data-type]').forEach(r => {{
    r.style.display =
      (tv==='all'||r.dataset.type===tv) && (dv==='all'||r.dataset.diff===dv) ? '' : 'none';
  }});
}}
</script>
</body>
</html>"""

        if save_html:
            out = self.output_dir / f"{output_name}.html"
            out.write_text(html, encoding="utf-8")
            logger.info("Saved comparison report -> %s", out)
            return out

        return self.output_dir / f"{output_name}.html"

    # ── JSON export ───────────────────────────────────────────────────────

    def export_json(
        self,
        profiles: list[CategoryProfile],
        sample_name: str,
        abundance_interpretable: bool = True,
        assembly_decision: Optional[dict] = None,
    ) -> Path:
        # The abundance fields below are emitted whatever the input kind, because a
        # consumer may legitimately want the raw counts. `abundance_interpretable`
        # travels with them so that a consumer reading this file alone can tell
        # whether reads/kb/Gb means what it appears to mean: for assembled input it
        # does not, since a contig aligns once per reference gene irrespective of
        # copy number (docs/AUDIT_FINDINGS.md F25). Without this flag the export was
        # the one surface that published abundance with no way to know.
        data = {
            "sample": sample_name,
            "abundance_interpretable": abundance_interpretable,
            # Which assembler ran and why (assembly.selector.decision_record); None for
            # callers that do not pass it.
            "assembly": assembly_decision,
            "categories": [
                {
                    "category": p.category,
                    "unique_genes": p.unique_genes,
                    "hit_count": p.hit_count,
                    "source": p.source,
                    "mean_identity": round(p.mean_identity, 2),
                    "mean_gene_coverage": round(p.mean_gene_coverage, 2),
                    # reads per kb of reference gene per Gb sequenced. Replaces "tpm",
                    # which was a transcript measure misapplied to DNA read counts and
                    # rescaled per category (docs/AUDIT_FINDINGS.md F9).
                    "reads_per_kb_per_gb": round(p.reads_per_kb_per_gb, 4),
                    "rpkm": round(p.rpkm, 4),
                    "read_count": p.read_count,
                    "gene_names": p.gene_names,
                }
                for p in profiles
            ],
        }
        out = self.output_dir / f"{sample_name}_classification.json"
        with open(out, "w") as fh:
            json.dump(data, fh, indent=2)
        logger.info("Exported JSON -> %s", out)
        return out

    def export_assembly_decision(self, decision: dict, sample_name: str) -> Path:
        """Write the run's assembly decision next to the other results.

        A separate file, not a database column: the samples table has no column for it
        and the project has no automatic migration. It is written even when no gene is
        detected, so the sample page can always say what was searched.
        """
        out = self.output_dir / f"{sample_name}{ASSEMBLY_DECISION_SUFFIX}"
        with open(out, "w") as fh:
            json.dump(decision, fh, indent=2)
        logger.info("Exported assembly decision -> %s", out)
        return out
