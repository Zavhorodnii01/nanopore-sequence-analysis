"""
pLM track, round 2: can the over-calling of round 1 be fixed? Local analysis of the Kaggle
outputs of kaggle/round2/plm_round2.py (plus round 1 = data/plm/kaggle_out/v2).

Methods compared on the same genomes (MRSA reference = Gram-positive, E. coli O157 Sakai =
Gram-negative), each with the same metrics:
  diamond_permissive / diamond_strict   protein-level homology to VFDB setA (e <= 1e-5 and
                                         query cover >= 50 %; strict: also >= 80 % identity
                                         and >= 80 % cover, the ABRicate default)
  plm4vf_logreg        pLM4VF re-trained (round 1), logistic regression
  plm4vf_genome_neg    the same + proteins of two non-pathogenic genomes as extra negatives
  virulenthunter       published fine-tuned ESM-2 150M (Chen et al. 2025)
  embedding_search     max cosine similarity of the ESM embedding to any VFDB protein

Metrics:
  flagged              proteins called virulent in the test genome
  housekeeping         ribosomal proteins, tRNA synthetases, RNAP/ATP synthase subunits called
                       virulent (none of them is a VF in the VFDB sense)
  harmless_fp          share of background proteins (no VFDB homology) of a NON-pathogenic
                       genome called virulent. For methods trained or calibrated on those
                       genomes it is measured on the genome left out (leave-one-genome-out).
  blast_recall         share of the pipeline's blastn VFDB genes that are called virulent
  rank_auc             ROC AUC of the score for blastn VF genes vs all other genes (no threshold)

Thresholds: 0.5 for classifiers; for logistic regression also the cut-off with 95 %
specificity on the pLM4VF test negatives; for the embedding search the 95th percentile of
the background proteins of one non-pathogenic genome (FP measured on the other one).

Usage:  python run_plm_round2.py
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np

from config import settings
from nanopore_pipeline.plm.classifier import build_model, evaluate, plm4vf_label

PLM = settings.DATA_DIR / "plm"
R1 = PLM / "kaggle_out" / "v2"
R2 = PLM / "kaggle_out" / "round2"
VH = R2 / "vh"   # kernel version 2: VirulentHunter only (version 1 crashed on loading it)
LEAK = PLM / "leakage"

GRAMS = {
    "positive": {"model": "esm2_t33_650M_UR50D", "genome": "mrsa_reference",
                 "harmless": ["neg_bsubtilis_168", "neg_llactis_MG1363"]},
    "negative": {"model": "esm1b_t33_650M_UR50S", "genome": "ecoli_O157H7_reference",
                 "harmless": ["neg_pputida_KT2440", "neg_ccrescentus_CB15"]},
}


def load_npz(path: Path) -> tuple[np.ndarray, np.ndarray]:
    data = np.load(path)
    return data["ids"], data["X"]


def diamond_hits(name: str) -> dict[str, tuple[float, float, float]]:
    """gene -> (identity, query cover, bitscore) of the best VFDB hit."""
    best = {}
    with open(LEAK / f"{name}_vs_vfdb.tsv") as fh:
        for q, _s, pident, length, qlen, _sl, _e, bits in csv.reader(fh, delimiter="\t"):
            if q not in best or float(bits) > best[q][2]:
                best[q] = (float(pident), int(length) / int(qlen), float(bits))
    return best


def seen_by_virulenthunter(name: str) -> set[str]:
    """Proteins >= 90 % identical over >= 80 % of their length to a VirulentHunter training protein."""
    path = PLM / "virulenthunter_train" / f"{name}_vs_vhtrain.tsv"
    with open(path) as fh:
        return {q for q, _s, pid, length, qlen, *_ in csv.reader(fh, delimiter="\t")
                if float(pid) >= 90 and int(length) / int(qlen) >= 0.8}


def vfdb_like(name: str, strict: bool = False) -> set[str]:
    return {g for g, (pid, cov, _) in diamond_hits(name).items()
            if cov >= (0.8 if strict else 0.5) and (pid >= 80 or not strict)}


def genome_table(genome: str) -> list[dict]:
    with open(R1 / f"{genome}_compare.tsv") as fh:
        return [{"gene_id": r["gene_id"], "blast_vf": r["blast_vf"] == "True",
                 "housekeeping": r["housekeeping"] == "True", "product": r["product"]}
                for r in csv.DictReader(fh, delimiter="\t")]


def rank_auc(y: np.ndarray, score: np.ndarray) -> float:
    from sklearn.metrics import roc_auc_score
    return round(float(roc_auc_score(y, score)), 3)


def metrics(rows: list[dict], score: dict[str, float], threshold: float,
            harmless_fp: dict[str, float]) -> dict:
    s = np.array([score[r["gene_id"]] for r in rows])
    flag = s >= threshold
    y = np.array([r["blast_vf"] for r in rows])
    hk = np.array([r["housekeeping"] for r in rows])
    return {
        "threshold": round(float(threshold), 4),
        "flagged": f"{flag.sum()}/{len(flag)} ({flag.mean():.0%})",
        "housekeeping": f"{flag[hk].sum()}/{hk.sum()}",
        "harmless_fp": {k: f"{v:.1%}" for k, v in harmless_fp.items()},
        "blast_recall": round(float(flag[y].mean()), 3),
        "rank_auc": rank_auc(y, s),
    }


def protein_lengths(name: str) -> dict[str, int]:
    """gene_id -> protein length. validate=False: these are amino acids, not nucleotides."""
    from nanopore_pipeline.utils.sequence_io import parse_sequences
    return {rec.id: len(rec.sequence)
            for rec in parse_sequences(PLM / "proteins" / f"{name}.faa", validate=False)}


def background(name: str, model: str) -> tuple[np.ndarray, np.ndarray]:
    """Embeddings of a non-pathogenic proteome without its VFDB-like proteins."""
    ids, X = load_npz(R2 / "embeddings" / f"{name}.{model}.npz")
    like = vfdb_like(name)
    keep = np.array([i not in like for i in ids])
    return ids[keep], X[keep]


def max_cosine(X: np.ndarray, ref: np.ndarray) -> np.ndarray:
    Xn = X / np.linalg.norm(X, axis=1, keepdims=True)
    Rn = ref / np.linalg.norm(ref, axis=1, keepdims=True)
    return np.concatenate([(Xn[i:i + 2000] @ Rn.T).max(axis=1) for i in range(0, len(Xn), 2000)])


def analyse_gram(gram: str, cfg: dict) -> dict:
    model, genome, harmless = cfg["model"], cfg["genome"], cfg["harmless"]
    rows = genome_table(genome)
    g_ids, g_X = load_npz(R1 / "embeddings" / f"{genome}.{model}.npz")
    tr_ids, X_tr = load_npz(R1 / "embeddings" / f"pLM4VF_{gram}_train.{model}.npz")
    te_ids, X_te = load_npz(R1 / "embeddings" / f"pLM4VF_{gram}_test.{model}.npz")
    y_tr = np.array([plm4vf_label(i) for i in tr_ids])
    y_te = np.array([plm4vf_label(i) for i in te_ids])
    bg = {h: background(h, model) for h in harmless}
    out = {"background_proteins": {h: len(bg[h][0]) for h in harmless}}
    res = out["methods"] = {}

    # Homology baselines (DIAMOND blastp vs VFDB setA proteins); score = bitscore for the AUC.
    hits = diamond_hits(genome)
    for strict in (False, True):
        like = vfdb_like(genome, strict)
        score = {r["gene_id"]: (1e6 + hits[r["gene_id"]][2]) if r["gene_id"] in like
                 else hits.get(r["gene_id"], (0, 0, 0.0))[2] for r in rows}
        res["diamond_strict" if strict else "diamond_permissive"] = metrics(
            rows, score, 1e6, {h: 0.0 for h in harmless}) | {
            "note": "harmless background has no VFDB hit by definition; on whole harmless "
                    f"proteomes: " + ", ".join(
                        f"{h} {len(vfdb_like(h, strict))}" for h in harmless) + " proteins hit"}

    def logreg_rows(name: str, extra_neg: list[np.ndarray], fp_sets: dict[str, np.ndarray]):
        X = np.vstack([X_tr] + extra_neg) if extra_neg else X_tr
        y = np.concatenate([y_tr] + [np.zeros(len(e), int) for e in extra_neg])
        m = build_model("logreg", gram, balanced=bool(extra_neg)).fit(X, y)
        p_te = m.predict_proba(X_te)[:, 1]
        t95 = float(np.quantile(p_te[y_te == 0], 0.95))
        score = dict(zip(g_ids, m.predict_proba(g_X)[:, 1]))
        test = evaluate(y_te, p_te)
        fp_models = fp_sets(m, t95)
        for t, label in ((0.5, "0.5"), (t95, "t95")):
            fp = {h: float((m_fp.predict_proba(Xb)[:, 1] >= (t if label == "0.5" else t_fp)).mean())
                  for h, (m_fp, t_fp, Xb) in fp_models.items()}
            res[f"{name} @{label}"] = metrics(rows, score, t, fp) | {
                "plm4vf_test": {k: test[k] for k in ("acc", "auc", "mcc", "sn", "sp")}}

    # Round-1 model: harmless FP measured on both non-pathogenic genomes.
    logreg_rows("plm4vf_logreg", [], lambda m, t95: {h: (m, t95, bg[h][1]) for h in harmless})

    # With genome negatives: the model for the test genome uses both non-pathogens; harmless
    # FP for genome A comes from a model trained with genome B only (leave-one-genome-out).
    def loo(_m, _t95):
        sets = {}
        for h in harmless:
            other = [bg[o][1] for o in harmless if o != h]
            X = np.vstack([X_tr] + other)
            y = np.concatenate([y_tr] + [np.zeros(len(e), int) for e in other])
            m_h = build_model("logreg", gram, balanced=True).fit(X, y)
            p = m_h.predict_proba(X_te)[:, 1]
            sets[h] = (m_h, float(np.quantile(p[y_te == 0], 0.95)), bg[h][1])
        return sets
    logreg_rows("plm4vf_genome_neg", [bg[h][1] for h in harmless], loo)

    # VirulentHunter (published model, threshold 0.5 as in its predict.py).
    def vh(name: str) -> dict[str, float]:
        with open(VH / f"vh_scores_{name}.tsv") as fh:
            return {r["gene_id"]: float(r["p_virulenthunter"]) for r in csv.DictReader(fh, delimiter="\t")}
    if (VH / f"vh_scores_{genome}.tsv").exists():
        vh_fp = {}
        for h in harmless:
            s = vh(h)
            vh_fp[h] = float(np.mean([s[i] >= 0.5 for i in bg[h][0]]))
        res["virulenthunter @0.5"] = metrics(rows, vh(genome), 0.5, vh_fp)
        # Many test proteins are near-identical to VirulentHunter's own training proteins, so
        # it is also scored on the proteins it has not seen (either label).
        seen = seen_by_virulenthunter(genome)
        vh_fp_unseen = {}
        for h in harmless:
            s, seen_h = vh(h), seen_by_virulenthunter(h)
            vh_fp_unseen[h] = float(np.mean([s[i] >= 0.5 for i in bg[h][0] if i not in seen_h]))
        res["virulenthunter @0.5, unseen proteins only"] = metrics(
            [r for r in rows if r["gene_id"] not in seen], vh(genome), 0.5, vh_fp_unseen) | {
            "excluded_seen": len(seen)}

    # Embedding similarity search against VFDB setA proteins (same ESM model).
    _, vf_X = load_npz(R2 / "embeddings" / f"vfdb_setA_translated.{model}.npz")
    score = dict(zip(g_ids, max_cosine(g_X, vf_X)))
    bg_cos = {h: max_cosine(bg[h][1], vf_X) for h in harmless}
    bg_len = {h: np.array([protein_lengths(h)[i] for i in bg[h][0]]) for h in harmless}
    for h_cal in harmless:
        h_eval = [h for h in harmless if h != h_cal][0]
        t = float(np.quantile(bg_cos[h_cal], 0.95))
        res[f"embedding_search (cut-off from {h_cal})"] = metrics(
            rows, score, t, {h_eval: float((bg_cos[h_eval] >= t).mean())})

    # Remote-homology candidates: flagged by the search, invisible to DIAMOND (permissive).
    # Reported only together with (a) how many a 5 %-FPR cut-off yields by chance and (b) the
    # flag rate by protein length, because short proteins score high in harmless genomes too.
    # Without both, the raw count reads as discoveries when it may be noise or a length bias.
    t = float(np.quantile(np.concatenate(list(bg_cos.values())), 0.95))
    like = vfdb_like(genome)
    no_hit = [r for r in rows if r["gene_id"] not in like]
    extra = sorted(((score[r["gene_id"]], r["gene_id"], r["product"]) for r in no_hit
                    if score[r["gene_id"]] >= t), reverse=True)
    lengths = protein_lengths(genome)
    bins = ((0, 80), (80, 150), (150, 300), (300, 10 ** 9))
    by_len = {f"{lo}-{hi if hi < 10 ** 9 else '+'} aa": {
        "test_genome": f"{np.mean([score[r['gene_id']] >= t for r in no_hit if lo <= lengths[r['gene_id']] < hi]):.0%}",
        "harmless": {h: f"{np.mean(bg_cos[h][(bg_len[h] >= lo) & (bg_len[h] < hi)] >= t):.0%}"
                     for h in harmless},
    } for lo, hi in bins}
    out["embedding_extra_candidates"] = {
        "cut_off": round(t, 4), "n": len(extra),
        "expected_by_chance": round(0.05 * len(no_hit)),
        "excess_over_chance": round(len(extra) - 0.05 * len(no_hit)),
        "flag_rate_by_length": by_len,
        "top": [f"{s:.3f} {g} {p}" for s, g, p in extra[:15]]}
    return out


def main() -> None:
    report = {gram: analyse_gram(gram, cfg) for gram, cfg in GRAMS.items()}
    vh_info = VH / "run_info.json"
    run_info = json.loads(vh_info.read_text()) if vh_info.exists() else {}
    report["virulenthunter_sanity"] = {"own_test": run_info.get("vh_own_test"),
                                       "padding_max_abs_diff": run_info.get("vh_padding_max_abs_diff"),
                                       "errors": run_info.get("errors")}
    (R2 / "round2_summary.json").write_text(json.dumps(report, indent=1))
    for gram in GRAMS:
        print(f"\n== Gram-{gram} ({GRAMS[gram]['genome']}), background: {report[gram]['background_proteins']}")
        for name, m in report[gram]["methods"].items():
            print(f"  {name:48s} flagged {m['flagged']:>16s} | housekeeping {m['housekeeping']:>6s} | "
                  f"harmless FP {m['harmless_fp']} | BLAST recall {m['blast_recall']} | rank AUC {m['rank_auc']}"
                  + (f" | pLM4VF test {m['plm4vf_test']}" if "plm4vf_test" in m else ""))
        e = report[gram]["embedding_extra_candidates"]
        print(f"  embedding-only candidates (no DIAMOND hit), cut-off {e['cut_off']}: {e['n']}"
              f" | expected by chance {e['expected_by_chance']} -> excess {e['excess_over_chance']}")
        print(f"    flag rate by length (test genome vs harmless): "
              + "; ".join(f"{k} {v['test_genome']} vs {list(v['harmless'].values())}"
                          for k, v in e["flag_rate_by_length"].items()))
        for line in e["top"][:10]:
            print("    ", line)
    print("\nVirulentHunter sanity:", report["virulenthunter_sanity"])


if __name__ == "__main__":
    main()
