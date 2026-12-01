"""
Protein language model (pLM) track: pLM4VF re-trained, applied to two reference genomes.

The published pLM4VF models cannot be downloaded any more (plm4vf.com is gone), so the
classifier is re-trained on the pLM4VF datasets (Zenodo 10.5281/zenodo.16741404) with the
same ESM models: ESM-2 650M for Gram-positive, ESM-1b for Gram-negative bacteria.
Unlike the published notebook, the scaler is fitted on the training set only.

Stages (each one caches its output under data/plm/, so stages can be re-run alone):
  embed    ESM embeddings of the pLM4VF train/test sets and of the reference proteomes
  train    fit the stacking classifiers, score the independent test set
  predict  VF probability for every predicted protein of the reference genomes
  compare  pLM scores vs the BLAST/VFDB hits stored in the pipeline database, with a
           leakage split (DIAMOND vs the pLM4VF training set) and a housekeeping check

The embed/train/predict stages can also run on a free Kaggle GPU (kaggle/plm_run.py, which
uses the same embedder and classifier code); compare then reads its output folder.

Usage:
  python run_plm_experiment.py embed
  python run_plm_experiment.py train
  python run_plm_experiment.py predict
  python run_plm_experiment.py compare --scores-dir data/plm/kaggle_out
"""

from __future__ import annotations

import argparse
import json
import logging
import time
from pathlib import Path

import numpy as np

from config import settings
from nanopore_pipeline.plm.gene_calling import call_genes, write_proteins
from nanopore_pipeline.utils.sequence_io import parse_sequences

logging.basicConfig(level=logging.INFO, format="%(asctime)s %(levelname)s %(message)s")
logger = logging.getLogger("plm")

PLM_DIR = settings.DATA_DIR / "plm"
DATASET_DIR = PLM_DIR / "pLM4VF_zenodo" / "Dataset"
EMB_DIR = PLM_DIR / "embeddings"
PROT_DIR = PLM_DIR / "proteins"
OUT_DIR = PLM_DIR / "results"

# gram -> (pLM4VF train, pLM4VF raw test, reference genome of that Gram type)
GRAM_SETS = {
    "positive": ("train/G+_train.fasta", "test/Raw test/G+_test.txt", "mrsa_reference"),
    "negative": ("train/G-_train.fasta", "test/Raw test/G-_test.fasta", "ecoli_O157H7_reference"),
}


def read_protein_fasta(path: Path) -> tuple[list[str], list[str]]:
    ids, seqs = [], []
    for rec in parse_sequences(path, validate=False):
        ids.append(rec.id)
        seqs.append(rec.sequence.upper())
    return ids, seqs


def proteome_fasta(genome: str) -> Path:
    out = PROT_DIR / f"{genome}.faa"
    if not out.exists():
        write_proteins(call_genes(settings.SAMPLES_DIR / f"{genome}.fasta"), out)
    return out


def embedding_path(name: str, model_name: str) -> Path:
    return EMB_DIR / f"{name}.{model_name}.npz"


def stage_embed(device: str | None) -> None:
    from nanopore_pipeline.plm.embedder import MODEL_FOR_GRAM, ESMEmbedder

    EMB_DIR.mkdir(parents=True, exist_ok=True)
    timings = {}
    for gram, (train, test, genome) in GRAM_SETS.items():
        model_name = MODEL_FOR_GRAM[gram]
        jobs = {f"pLM4VF_{gram}_train": DATASET_DIR / train,
                f"pLM4VF_{gram}_test": DATASET_DIR / test,
                genome: proteome_fasta(genome)}
        todo = {k: v for k, v in jobs.items() if not embedding_path(k, model_name).exists()}
        if not todo:
            continue
        t0 = time.perf_counter()
        embedder = ESMEmbedder(model_name, device=device)
        timings[f"load {model_name}"] = round(time.perf_counter() - t0, 1)
        for name, fasta in todo.items():
            ids, seqs = read_protein_fasta(fasta)
            run = embedder.embed(seqs)
            np.savez_compressed(embedding_path(name, model_name), ids=np.array(ids), X=run.embeddings)
            timings[name] = {"proteins": len(seqs), "aa": sum(min(len(s), 1000) for s in seqs),
                             "seconds": round(run.seconds, 1), "device": run.device}
            logger.info("%s: %s", name, timings[name])
        del embedder
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with open(OUT_DIR / "embed_timings.json", "a") as fh:
        fh.write(json.dumps(timings) + "\n")


def load_embeddings(name: str, model_name: str) -> tuple[np.ndarray, np.ndarray]:
    data = np.load(embedding_path(name, model_name))
    return data["ids"], data["X"]


def stage_train() -> None:
    import joblib
    from nanopore_pipeline.plm.classifier import build_model, evaluate, plm4vf_label
    from nanopore_pipeline.plm.embedder import MODEL_FOR_GRAM

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    report = {}
    for gram in GRAM_SETS:
        model_name = MODEL_FOR_GRAM[gram]
        tr_ids, X_tr = load_embeddings(f"pLM4VF_{gram}_train", model_name)
        te_ids, X_te = load_embeddings(f"pLM4VF_{gram}_test", model_name)
        y_tr = np.array([plm4vf_label(i) for i in tr_ids])
        y_te = np.array([plm4vf_label(i) for i in te_ids])
        report[gram] = {"train": {"n": len(y_tr), "vf": int(y_tr.sum())},
                        "test": {"n": len(y_te), "vf": int(y_te.sum())}}
        for kind in ("logreg", "stacking"):
            t0 = time.perf_counter()
            model = build_model(kind, gram).fit(X_tr, y_tr)
            fit_s = time.perf_counter() - t0
            metrics = evaluate(y_te, model.predict_proba(X_te)[:, 1])
            metrics["fit_seconds"] = round(fit_s, 1)
            report[gram][kind] = metrics
            logger.info("%s %s: %s", gram, kind, metrics)
            joblib.dump(model, OUT_DIR / f"model_{gram}_{kind}.joblib")
    with open(OUT_DIR / "test_metrics.json", "w") as fh:
        json.dump(report, fh, indent=1)


def stage_predict() -> None:
    import csv
    import joblib
    from nanopore_pipeline.plm.embedder import MODEL_FOR_GRAM

    for gram, (_, _, genome) in GRAM_SETS.items():
        model_name = MODEL_FOR_GRAM[gram]
        ids, X = load_embeddings(genome, model_name)
        model = joblib.load(OUT_DIR / f"model_{gram}_stacking.joblib")
        baseline = joblib.load(OUT_DIR / f"model_{gram}_logreg.joblib")
        p_stack = model.predict_proba(X)[:, 1]
        p_lr = baseline.predict_proba(X)[:, 1]
        with open(OUT_DIR / f"{genome}_vf_scores.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["gene_id", "p_pLM4VF_stacking", "p_pLM4VF_logreg"])
            for i, a, b in zip(ids, p_stack, p_lr):
                w.writerow([i, f"{a:.4f}", f"{b:.4f}"])
        logger.info("%s: %d proteins, %d with p>=0.5, %d with p>=0.9", genome, len(ids),
                    int((p_stack >= 0.5).sum()), int((p_stack >= 0.9).sum()))


# genome -> (pipeline sample holding its blastn VFDB hits, CDS annotation files)
COMPARE_SOURCES = {
    "mrsa_reference": ("test4_mrsa_reference", [settings.SAMPLES_DIR / "mrsa_reference.gff"]),
    "ecoli_O157H7_reference": ("test1_perfect_reference",
                               sorted((PLM_DIR / "annotation").glob("*.ft"))),
}


def blast_vf_hits(sample_name: str) -> tuple[int, list]:
    """VF hits of the latest pipeline run of ``sample_name`` (contig coordinates)."""
    import sqlite3
    from nanopore_pipeline.plm.compare import Interval

    db = sqlite3.connect(settings.DATABASE_URL.removeprefix("sqlite:///"))
    (sample_id,) = db.execute("SELECT max(id) FROM samples WHERE sample_name = ?",
                              (sample_name,)).fetchone()
    rows = db.execute("SELECT query_id, query_start, query_end, subject_id FROM alignment_hits "
                      "WHERE sample_id = ? AND hit_type = 'VF'", (sample_id,)).fetchall()
    return sample_id, [Interval(q, min(a, b), max(a, b), s) for q, a, b, s in rows]


def stage_compare(scores_dir: Path) -> None:
    import csv
    from nanopore_pipeline.plm import compare as cmp
    from nanopore_pipeline.plm.classifier import plm4vf_label

    report = {}
    for genome, (sample_name, annotation_files) in COMPARE_SOURCES.items():
        genes = cmp.read_gene_coords(PROT_DIR / f"{genome}.faa")
        sample_id, hits = blast_vf_hits(sample_name)
        annotation = [iv for f in annotation_files
                      for iv in (cmp.read_gff_products(f) if f.suffix == ".gff"
                                 else cmp.read_feature_table_products(f))]
        leakage = cmp.read_leakage(PLM_DIR / "leakage" / f"{genome}_vs_train.tsv", plm4vf_label)
        with open(scores_dir / f"{genome}_vf_scores.tsv") as fh:
            score_rows = list(csv.DictReader(fh, delimiter="\t"))
        score_cols = [c for c in score_rows[0] if c.startswith("p_")]

        rows = []
        for sr in score_rows:
            gene = genes[sr["gene_id"]]
            hit = cmp.best_overlap(gene, hits, 0.5)
            cds = cmp.best_overlap(gene, annotation, 0.5)
            product = cds.label if cds else ""
            row = {"gene_id": sr["gene_id"], "contig": gene.contig, "start": gene.start,
                   "end": gene.end, "product": product,
                   "blast_vf": bool(hit), "vfdb_hit": hit.label if hit else "",
                   "leakage": leakage.get(sr["gene_id"], "unseen"),
                   "housekeeping": bool(cmp.HOUSEKEEPING.search(product))}
            row.update({c: float(sr[c]) for c in score_cols})
            rows.append(row)

        report[genome] = {"blast_sample": f"{sample_name} (id {sample_id}, {len(hits)} VF hits)",
                          "genes_annotated": sum(bool(r["product"]) for r in rows),
                          "scores": {c: {str(t): cmp.summarise(rows, c, t) for t in (0.5, 0.9)}
                                     for c in score_cols}}
        with open(scores_dir / f"{genome}_compare.tsv", "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        logger.info("%s: %s", genome, json.dumps(report[genome]["scores"], indent=1))
    with open(scores_dir / "compare_summary.json", "w") as fh:
        json.dump(report, fh, indent=1)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("stage", choices=["embed", "train", "predict", "compare"])
    parser.add_argument("--device", default=None, help="mps, cuda or cpu (default: best available)")
    parser.add_argument("--scores-dir", type=Path, default=OUT_DIR,
                        help="folder with <genome>_vf_scores.tsv (compare stage)")
    args = parser.parse_args()
    if args.stage == "embed":
        stage_embed(args.device)
    elif args.stage == "train":
        stage_train()
    elif args.stage == "predict":
        stage_predict()
    else:
        stage_compare(args.scores_dir)


if __name__ == "__main__":
    main()
