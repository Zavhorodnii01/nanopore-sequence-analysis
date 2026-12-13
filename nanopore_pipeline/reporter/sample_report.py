"""Saved sample report: one self-contained HTML page built from the live results.

The web interface saves this report on request (``POST /api/samples/{id}/report``)
and then opens the saved file. It is built from the same classification the sample
page shows (``get_classification``), so the score, the categories and the genes in
the file match the page at the moment of saving. The page carries its save time,
because it is a snapshot: a later analysis of the sample is not reflected until the
report is saved again.

The page has no external dependencies (no scripts, fonts or images), so the file can
be opened offline, attached to an e-mail or printed.
"""

from __future__ import annotations

import re
from datetime import datetime
from html import escape
from pathlib import Path
from typing import Any, Iterable, Optional

APP_NAME = "Nanopore Sequence Analysis"
SAVED_REPORT_SUFFIX = "_saved_report.html"

# Same colours as the web interface (frontend/src/styles.css, --risk-*).
_RISK_COLOURS = {
    "low": ("#136c34", "#e6f5ec"),
    "medium": ("#855d00", "#fdf3d6"),
    "high": ("#a33f0c", "#fdebdf"),
    "critical": ("#b4232f", "#fde8ea"),
}
_UNKNOWN_COLOURS = ("#3f4856", "#eef0f3")


def saved_report_path(results_dir: Path, sample_name: str) -> Path:
    """Where the saved report of a sample lives. Unsafe filename characters are replaced."""
    safe = re.sub(r"[^A-Za-z0-9._-]", "_", sample_name).strip(".") or "sample"
    return Path(results_dir) / f"{safe}{SAVED_REPORT_SUFFIX}"


def _e(value: Any) -> str:
    return escape("" if value is None else str(value), quote=True)


def _int(value: Optional[float]) -> str:
    return "Not calculated" if value is None else f"{round(value):,}"


def _bases(value: Optional[float]) -> str:
    if value is None:
        return "Not calculated"
    if value >= 1e9:
        return f"{value / 1e9:.2f} Gb"
    if value >= 1e6:
        return f"{value / 1e6:.2f} Mb"
    if value >= 1e3:
        return f"{value / 1e3:.1f} kb"
    return f"{int(value)} bp"


def _pct(value: Optional[float]) -> str:
    return "–" if value is None else f"{value:.1f}%"


def _gc(value: Optional[float]) -> str:
    if value is None:
        return "Not calculated"
    # Stored either as a fraction (0.505) or as a percentage (50.5).
    return f"{value * 100:.1f}%" if value <= 1 else f"{value:.1f}%"


def _band_scale() -> str:
    """'Low <15 · Medium <30 · High <42 · Critical >=42', from risk_model.RISK_BANDS."""
    from nanopore_pipeline.classifier.risk_model import RISK_BANDS
    bands = sorted(RISK_BANDS)  # ascending thresholds
    parts = [f"{label} <{bands[i + 1][0]}" for i, (_, label) in enumerate(bands[:-1])]
    parts.append(f"{bands[-1][1]} ≥{bands[-1][0]}")
    return " · ".join(parts)


def _list(items: Iterable[str]) -> str:
    rows = "".join(f"<li>{_e(item)}</li>" for item in items)
    return f"<ul>{rows}</ul>" if rows else '<p class="muted">None.</p>'


def _stat(label: str, value: str) -> str:
    return f'<div class="stat"><div class="stat__label">{_e(label)}</div><div class="stat__value">{_e(value)}</div></div>'


def _category_table(categories: list[dict], abundance_interpretable: bool) -> str:
    if not categories:
        return '<p class="muted">No categories with retained hits.</p>'
    rows = []
    for c in categories:
        abundance = (f"{c.get('reads_per_kb_per_gb', 0):,.2f}" if abundance_interpretable
                     else "Not interpretable")
        rows.append(
            "<tr>"
            f"<td>{_e(c.get('category'))}</td>"
            f"<td>{_e(c.get('source'))}</td>"
            f'<td class="num">{_e(c.get("gene_count"))}</td>'
            f'<td class="num">{_e(c.get("hit_count"))}</td>'
            f'<td class="num">{_pct(c.get("mean_identity"))}</td>'
            f'<td class="num">{_pct(c.get("mean_gene_coverage"))}</td>'
            f'<td class="num">{_e(abundance)}</td>'
            "</tr>"
        )
    return (
        "<table><thead><tr><th>Category</th><th>Source</th><th class=\"num\">Genes</th>"
        "<th class=\"num\">Hits</th><th class=\"num\">Mean identity</th>"
        "<th class=\"num\">Gene coverage</th><th class=\"num\">reads/kb/Gb</th></tr></thead>"
        f"<tbody>{''.join(rows)}</tbody></table>"
    )


def _gene_table(genes: list[dict], amr: bool) -> str:
    if not genes:
        return '<p class="muted">No genes reported.</p>'
    genes = sorted(genes, key=lambda g: (str(g.get("category") or ""), str(g.get("gene_name") or "")))
    rows = []
    for g in genes:
        if amr:
            detail = ", ".join(g.get("drug_classes") or []) or "–"
            extra = g.get("resistance_mechanism") or "–"
            ident = g.get("aro_accession") or g.get("gene_id")
        else:
            detail = g.get("category") or "–"
            extra = g.get("product") or "–"
            ident = g.get("gene_id")
        rows.append(
            "<tr>"
            f'<td class="gene">{_e(g.get("gene_name"))}</td>'
            f'<td class="mono">{_e(ident)}</td>'
            f"<td>{_e(detail)}</td>"
            f"<td>{_e(extra)}</td>"
            f'<td class="num">{_pct(g.get("identity"))}</td>'
            f'<td class="num">{_pct(g.get("gene_coverage"))}</td>'
            "</tr>"
        )
    head = ("<th>Gene</th><th>ARO</th><th>Drug classes</th><th>Mechanism</th>" if amr else
            "<th>Gene</th><th>VFDB ID</th><th>Category</th><th>Product</th>")
    return (f"<table><thead><tr>{head}<th class=\"num\">Identity</th>"
            f"<th class=\"num\">Gene coverage</th></tr></thead><tbody>{''.join(rows)}</tbody></table>")


def _provenance(provenance: Optional[dict]) -> str:
    if not provenance:
        return ""
    accession = provenance.get("accession")
    if isinstance(accession, list):
        accession = ", ".join(accession)
    fields = [
        ("Organism", provenance.get("organism")),
        ("Archive", provenance.get("database")),
        ("Accession", accession),
        ("Platform", provenance.get("platform")),
        ("Citation", provenance.get("citation")),
    ]
    rows = "".join(f"<dt>{_e(k)}</dt><dd>{_e(v)}</dd>" for k, v in fields if v)
    return f'<dl class="facts">{rows}</dl>' if rows else ""


_CSS = """
:root { --ink:#0b1220; --soft:#3f4856; --faint:#5b6371; --rule:#dde0e6; --bg:#eef1f5;
  --panel:#fff; --alt:#f6f7fa; --accent:#1f5fbf; }
* { box-sizing: border-box; }
body { margin:0; background:var(--bg); color:var(--ink); font:14px/1.5 system-ui,-apple-system,
  'Segoe UI',Roboto,Helvetica,Arial,sans-serif; -webkit-font-smoothing:antialiased; }
.page { max-width: 1040px; margin: 0 auto; padding: 32px 24px 48px; }
header.top { display:flex; justify-content:space-between; align-items:flex-start; gap:24px;
  margin-bottom: 20px; }
.eyebrow { color:var(--faint); font-size:12px; letter-spacing:.06em; text-transform:uppercase; margin:0 0 4px; }
h1 { font-size: 24px; margin: 0; font-family: ui-monospace,'SF Mono',Menlo,Consolas,monospace; }
.saved { color:var(--soft); font-size:13px; margin:6px 0 0; }
.badge { display:inline-flex; align-items:center; gap:8px; padding:8px 14px; border-radius:999px;
  font-weight:700; font-size:13px; letter-spacing:.04em; text-transform:uppercase; white-space:nowrap; }
.badge b { font-size: 20px; letter-spacing:0; }
section { background:var(--panel); border:1px solid var(--rule); border-radius:12px;
  padding: 20px 22px; margin-bottom: 16px; box-shadow:0 1px 2px rgba(16,24,40,.05),0 1px 3px rgba(16,24,40,.08); }
h2 { font-size: 16px; margin: 0 0 12px; }
h3 { font-size: 14px; margin: 18px 0 8px; color: var(--soft); }
.score { display:grid; grid-template-columns: 220px 1fr; gap: 24px; align-items:center; }
.score__number { font-size: 56px; font-weight: 700; line-height: 1; }
.score__number small { font-size: 20px; color: var(--faint); font-weight: 500; }
.bar { height: 10px; background: #e3e6eb; border-radius: 999px; overflow:hidden; margin-top: 12px; }
.bar > span { display:block; height:100%; border-radius:999px; }
.scale { display:flex; justify-content:space-between; color:var(--faint); font-size:11px; margin-top:4px; }
.stats { display:grid; grid-template-columns: repeat(4, minmax(0,1fr)); gap: 10px; }
.stat { background:var(--alt); border:1px solid var(--rule); border-radius:8px; padding:10px 12px; }
.stat__label { color:var(--soft); font-size:12px; }
.stat__value { font-size:18px; font-weight:600; }
.two { display:grid; grid-template-columns: 1fr 1fr; gap: 16px; }
ul { margin: 0; padding-left: 18px; } li { margin: 2px 0; }
table { width:100%; border-collapse: collapse; font-size: 13px; }
th, td { text-align:left; padding: 7px 10px; border-bottom: 1px solid var(--rule); vertical-align: top; }
th { background: var(--alt); color: var(--soft); font-weight:600; font-size:12px; position: sticky; top: 0; }
td.num, th.num { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
td.gene { font-style: italic; font-weight: 600; }
.mono { font-family: ui-monospace,'SF Mono',Menlo,Consolas,monospace; font-size: 12px; }
.muted { color: var(--faint); }
.facts { display:grid; grid-template-columns: max-content 1fr; gap: 4px 16px; margin: 12px 0 0; }
.facts dt { color: var(--soft); } .facts dd { margin: 0; }
.note { background:#fdf6e3; border-left:3px solid #b07d2b; border-radius:0 8px 8px 0; padding:10px 12px;
  font-size:13px; margin: 0; }
footer { color: var(--faint); font-size: 12px; text-align: center; margin-top: 24px; }
.print { border:1px solid var(--rule); background:#fff; border-radius:8px; padding:7px 12px; font:inherit;
  cursor:pointer; }
@media (max-width: 760px) { .score, .two { grid-template-columns: 1fr; }
  .stats { grid-template-columns: repeat(2, minmax(0,1fr)); } header.top { flex-direction: column; } }
@media print { body { background:#fff; } .page { padding: 0; } section { box-shadow:none; break-inside: avoid-page; }
  .print { display:none; } th { position: static; } }
"""


def render_sample_report(
    sample: dict,
    classification: dict,
    saved_at: datetime,
    assembly_summary: Optional[str] = None,
) -> str:
    """Render the saved report. ``sample`` is the sample detail, ``classification`` the
    live classification (both as the API returns them)."""
    level = str(classification.get("risk_level") or "Not available")
    fg, bg = _RISK_COLOURS.get(level.lower(), _UNKNOWN_COLOURS)
    score = classification.get("risk_score")
    score_text = "–" if score is None else f"{score:.0f}"
    width = 0 if score is None else max(0.0, min(100.0, float(score)))
    abundance_ok = bool(classification.get("abundance_interpretable", True))

    genes = classification.get("genes") or []
    vf_genes = [g for g in genes if g.get("aro_accession") is None]
    amr_genes = [g for g in genes if g.get("aro_accession") is not None]
    categories = classification.get("categories") or []
    last_line = classification.get("last_line_drug_classes") or []

    input_kind = classification.get("input_kind")
    kind_text = {"assembly": "Assembled sequence", "reads": "Sequencing reads"}.get(
        str(input_kind), str(input_kind or "Not recorded"))

    stats = "".join([
        _stat("Reads", _int(sample.get("total_reads"))),
        _stat("Bases", _bases(sample.get("total_bases"))),
        _stat("Mean length", f"{_int(sample.get('mean_read_length'))} bp"
              if sample.get("mean_read_length") is not None else "Not calculated"),
        _stat("N50", _int(sample.get("n50"))),
        _stat("GC content", _gc(sample.get("mean_gc_content"))),
        _stat("Format", str(sample.get("source_format") or "–").upper()),
        _stat("Input", kind_text),
        _stat("Genes detected", f"{len(vf_genes):,} VFDB · {len(amr_genes):,} CARD"),
    ])

    assembly_html = (f'<p class="muted" style="margin:12px 0 0">{_e(assembly_summary)}</p>'
                     if assembly_summary else "")
    last_line_html = (f'<p class="note" style="margin-top:12px">Last-line agent resistance detected: '
                      f'{_e(", ".join(last_line))}.</p>' if last_line else "")
    saved_text = saved_at.strftime("%d %b %Y, %H:%M")

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="generator" content="{APP_NAME} saved report">
<title>{_e(sample.get('sample_name'))} — Sample report — {APP_NAME}</title>
<style>{_CSS}</style>
</head>
<body>
<div class="page">
  <header class="top">
    <div>
      <p class="eyebrow">{APP_NAME} · Sample report</p>
      <h1>{_e(sample.get('sample_name'))}</h1>
      <p class="saved">Saved {_e(saved_text)} from the current results. A later analysis of this
        sample is not included until the report is saved again.</p>
    </div>
    <div style="display:flex;gap:10px;align-items:center">
      <span class="badge" style="color:{fg};background:{bg}">Composite score: {_e(level.lower())} <b>{_e(score_text)}</b></span>
      <button class="print" type="button" onclick="window.print()">Print / PDF</button>
    </div>
  </header>

  <section>
    <h2>Composite score</h2>
    <div class="score">
      <div>
        <div class="score__number" style="color:{fg}">{_e(score_text)} <small>/ 100</small></div>
        <div class="bar"><span style="width:{width:.1f}%;background:{fg}"></span></div>
        <div class="scale"><span>0</span><span>{_e(_band_scale())}</span><span>100</span></div>
      </div>
      <div>
        <h3 style="margin-top:0">Why this score</h3>
        {_list(classification.get('risk_rationale') or [])}
      </div>
    </div>
    {last_line_html}
  </section>

  <section>
    <h2>Input</h2>
    <div class="stats">{stats}</div>
    {assembly_html}
    {_provenance(sample.get('provenance'))}
  </section>

  <section>
    <h2>Evidence by category</h2>
    {_category_table(categories, abundance_ok)}
    {'' if abundance_ok else '<p class="muted" style="margin:10px 0 0">Abundance (reads/kb/Gb) is not interpretable for this input: an assembled sequence aligns once per gene, whatever its copy number.</p>'}
  </section>

  <section>
    <h2>Virulence genes (VFDB) <span class="muted">· {len(vf_genes):,}</span></h2>
    {_gene_table(vf_genes, amr=False)}
  </section>

  <section>
    <h2>Antimicrobial resistance genes (CARD) <span class="muted">· {len(amr_genes):,}</span></h2>
    {_gene_table(amr_genes, amr=True)}
  </section>

  <section>
    <h2>Limitations</h2>
    {_list(classification.get('caveats') or [])}
  </section>

  <footer>{APP_NAME} · research use only, not a validated clinical diagnostic · sample #{_e(sample.get('id'))}</footer>
</div>
</body>
</html>
"""
