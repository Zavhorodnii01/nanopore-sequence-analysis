"""Shading of Figure fig:cutoff_scatter (where the detection thresholds cut), from saved T1 hits.

Input: the T1 blastn alignments against VFDB and CARD as saved by the completeness analysis
(``raw/T1_vfdb.blast6`` and ``raw/T1_card.blast6``, 14-column outfmt 6 with qlen and slen). They are
a local re-run of the evaluation-run T1 searches that reproduced its raw and retained hit counts.

Each hit is placed in a 5 % x 5 % bin of identity and reference coverage. Reference coverage is the
inclusive subject span divided by the subject length, capped at 100 % (the pipeline's definition).
The opacity of a bin is ``round(0.10 + 0.85 * ln(1 + n) / ln(1 + max), 2)``.

The output is the list of TikZ ``\\fill`` lines of the figure plus a comment with the retained count
(identity >= 70 % and reference coverage >= 60 %).

usage: cutoff_scatter.py <folder with T1_vfdb.blast6 and T1_card.blast6> <output .tex>
"""
import math
import sys
from collections import Counter
from pathlib import Path

COLS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen".split()


def rows(raw: Path):
    for name in ("T1_vfdb.blast6", "T1_card.blast6"):
        for line in open(raw / name):
            r = dict(zip(COLS, line.rstrip("\n").split("\t")))
            cov = min(100.0, 100 * (abs(int(r["send"]) - int(r["sstart"])) + 1) / int(r["slen"]))
            yield float(r["pident"]), cov, float(r["evalue"])


def bins(hits):
    counts = Counter()
    kept = kept_with_evalue = 0
    for pid, cov, ev in hits:
        counts[(min(int(pid // 5) * 5, 95), min(int(cov // 5) * 5, 95))] += 1
        if pid >= 70 and cov >= 60:
            kept += 1
            kept_with_evalue += ev <= 1e-10
    return counts, kept, kept_with_evalue


def opacity(n: int, mx: int) -> float:
    return round(0.10 + 0.85 * math.log1p(n) / math.log1p(mx), 2)


def main() -> None:
    raw, out = Path(sys.argv[1]), Path(sys.argv[2])
    counts, kept, kept_e = bins(rows(raw))
    total = sum(counts.values())
    mx = max(counts.values())
    lines = [f"\\fill[black,opacity={opacity(n, mx):g}] ({x},{y}) rectangle +(5,5);"
             for (x, y), n in sorted(counts.items())]
    lines.append(f"% label: retained: {kept:,} of {total:,} hits".replace(",", "{,}"))
    out.write_text("\n".join(lines) + "\n")
    print(f"{total} hits, {len(counts)} bins, retained at 70/60 = {kept} (with the e-value too: {kept_e})")
    print(f"wrote {len(lines) - 1} fill lines to {out}; largest bin {mx}")


if __name__ == "__main__":
    main()
