"""Table tab:titration_seeds: the coverage experiment between 5x and 8x repeated with three seeds.

Merges the cells of the crossing-check kernel (kaggle/titration_crossing_check/, results.json) with the
seed-1 5x cells of the 30 Oct 2026 phase-2 titration (run_titration.py, results.json), which the
kernel did not run again. Prints a Markdown table (recall = share of the reference genes found,
agreement = precision) and, per seed, where Flye recall first exceeds raw-read recall.

usage: titration_seeds_table.py <crossing-check output folder with results.json> \
                                <phase-2 titration results.json (sakai_real)>
"""
import json
import sys
from pathlib import Path

D = Path(sys.argv[1])
rows = json.loads((D / "results.json").read_text())
p2 = json.loads(Path(sys.argv[2]).read_text())
for r in p2:
    if r["coverage"] == 5.0:
        r["source"] = "phase2 (30 Oct 2026, not re-run)"
        rows.append(r)
cells = {}
for r in rows:
    cells.setdefault((r["seed"], r["coverage"]), {})[r["arm"]] = r
def pct(x): return "n/a" if x is None else f"{100*x:.2f}"
out = []
hdr = "| seed | nominal | actual cov | reads in subset | arm | recall % | agreement % | found | true_pos | extra | contigs | N50 | note |"
out += [hdr, "|" + "---|" * 13]
for (s, c) in sorted(cells):
    for arm in ("reads", "unicycler", "flye"):
        r = cells[(s, c)].get(arm)
        if not r: continue
        g = r.get("gene") or {}
        note = r.get("source", "") or ("" if r.get("success") else r.get("outcome", ""))
        out.append(f"| {s} | {c:g}x | {r['actual_coverage']:.2f} | {r['reads']} | {arm} | {pct(g.get('recall'))} | {pct(g.get('precision'))} | {g.get('found')} | {g.get('true_pos')} | {len(g.get('extra', [])) if g else ''} | {r.get('contigs','')} | {r.get('n50','')} | {note} |")
out.append("")
out.append("Crossing (flye recall minus reads recall, percentage points):")
for s in sorted({k[0] for k in cells}):
    levels = sorted(c for (ss, c) in cells if ss == s and "reads" in cells[(ss, c)] and "flye" in cells[(ss, c)] and cells[(ss, c)]["reads"].get("success") and cells[(ss, c)]["flye"].get("success"))
    pts = []
    for c in levels:
        rr, ff = cells[(s, c)]["reads"], cells[(s, c)]["flye"]
        d = ff["gene"]["recall"] - rr["gene"]["recall"]
        pts.append((c, rr["actual_coverage"], d, rr["gene"]["recall"], ff["gene"]["recall"]))
    out.append(f"seed {s}: " + ", ".join(f"{c:g}x: {100*d:+.2f}" for c, a, d, *_ in pts))
    first = next((p for p in pts if p[2] > 0), None)
    out.append(f"  lowest tested coverage with flye recall > reads recall: {'none' if not first else f'{first[0]:g}x'}")
    for p, q in zip(pts, pts[1:]):
        if p[2] <= 0 < q[2]:
            f = (0 - p[2]) / (q[2] - p[2])
            nom = p[0] + f * (q[0] - p[0]); act = p[1] + f * (q[1] - p[1])
            out.append(f"  linear crossing between {p[0]:g}x and {q[0]:g}x: nominal {nom:.2f}x, actual-coverage axis {act:.2f}x")
print("\n".join(out))
