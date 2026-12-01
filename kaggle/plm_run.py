"""
Kaggle GPU run of the pLM track (diploma thesis): ESM embeddings + pLM4VF re-trained.

Runs on a free Kaggle GPU (T4) so the laptop stays cool. Pushed with
``kaggle kernels push -p kaggle --accelerator NvidiaTeslaT4``.

Input: private Kaggle dataset ``<kaggle-user>/plm-inputs`` containing
  pLM4VF.zip               Zenodo 10.5281/zenodo.16741404 (Kaggle unpacks it; md5 per file below)
  *.faa                    Pyrodigal proteomes from run_plm_experiment.py (md5 in run_info.json)
  embedder.py, classifier.py   copies of nanopore_pipeline/plm/ (same code as locally)

Two embedding settings:
  pLM4VF   ESM-2 650M for Gram-positive, ESM-1b for Gram-negative (as in the paper)
  esm2_3B  ESM-2 3B (float16) for both, an extra comparison: does a bigger model help?

Output (/kaggle/working): embeddings/*.npz, test_metrics.json, <genome>_vf_scores.tsv,
models/*.joblib, run_info.json. The 650M results are written before the 3B run starts.
"""

import subprocess
import sys

subprocess.run([sys.executable, "-m", "pip", "install", "-q", "fair-esm==2.0.0"], check=True)

import csv
import glob
import hashlib
import json
import os
import platform
import shutil
import time
import traceback


import joblib
import numpy as np
import torch

IN = os.path.dirname(glob.glob("/kaggle/input/**/embedder.py", recursive=True)[0])
OUT = "/kaggle/working"
sys.path.insert(0, IN)

from classifier import build_model, evaluate, plm4vf_label  # noqa: E402
from embedder import ESMEmbedder  # noqa: E402


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def read_fasta(path):
    ids, seqs, cur = [], [], []
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            if ids:
                seqs.append("".join(cur).upper())
            ids.append(line[1:].split()[0])
            cur = []
        elif line:
            cur.append(line)
    if ids:
        seqs.append("".join(cur).upper())
    return ids, seqs


# Kaggle unpacks pLM4VF.zip on upload, so each file is checked against the Zenodo copy instead.
D = glob.glob("/kaggle/input/**/Dataset/train/G+_train.fasta", recursive=True)[0].replace(
    "train/G+_train.fasta", "")
DATASET_MD5 = {
    "test/Raw test/G+_test.txt": "75e25dd65c8ca2deb707c2b2aa5ea3c7",
    "test/Raw test/G-_test.fasta": "d6afb5a87fb4b0e26be8a7942cc8a26f",
    "test/Remove redundant data (Comparison with DeepVF)/G+_test.fasta": "018f4b9acfce2ebce9d4e808467af8aa",
    "test/Remove redundant data (Comparison with DeepVF)/G-_test.fasta": "735a17bb4a9872c7bd6c4f9f6a92015e",
    "train/G+_train.fasta": "55b847947a3c01b96321c575ce281634",
    "train/G-_train.fasta": "07ccf3773c875e91d9f8984f26d33ca7",
}
for rel, expected in DATASET_MD5.items():
    assert md5(D + rel) == expected, f"{rel} differs from the Zenodo copy"

SETS = {
    "positive": {"train": D + "train/G+_train.fasta",
                 "test": D + "test/Raw test/G+_test.txt",
                 "test_nonredundant": D + "test/Remove redundant data (Comparison with DeepVF)/G+_test.fasta",
                 "genome": "mrsa_reference"},
    "negative": {"train": D + "train/G-_train.fasta",
                 "test": D + "test/Raw test/G-_test.fasta",
                 "test_nonredundant": D + "test/Remove redundant data (Comparison with DeepVF)/G-_test.fasta",
                 "genome": "ecoli_O157H7_reference"},
}
# setting -> list of (gram, model_name); models are loaded once per setting
SETTINGS = {
    "pLM4VF": {"half": False, "tokens_per_batch": 8000,
               "jobs": [("positive", "esm2_t33_650M_UR50D"), ("negative", "esm1b_t33_650M_UR50S")]},
    "esm2_3B": {"half": True, "tokens_per_batch": 4000,
                "jobs": [("positive", "esm2_t36_3B_UR50D"), ("negative", "esm2_t36_3B_UR50D")]},
}
# Run 1 (2026-10-25) finished esm2_3B and the ESM-2 650M embeddings, then failed on ESM-1b
# (no `embed_dim` attribute, fixed in embedder.py). Run 2 only redoes the pLM4VF setting.
RUN_SETTINGS = ["pLM4VF"]

os.makedirs(f"{OUT}/embeddings", exist_ok=True)
os.makedirs(f"{OUT}/models", exist_ok=True)

# Embeddings from an earlier run, uploaded with the inputs as *.npz.bin (Kaggle would unpack
# a .npz, which is a zip), are reused: embed_setting skips any embedding that already exists.
for src in glob.glob(f"{IN}/*.npz.bin"):
    dest = f"{OUT}/embeddings/{os.path.basename(src)[:-len('.bin')]}"
    if not os.path.exists(dest):
        shutil.copy(src, dest)
        print("reusing", os.path.basename(dest), flush=True)


def versions():
    import catboost, lightgbm, sklearn, xgboost  # noqa: E401
    return {"python": platform.python_version(), "torch": torch.__version__,
            "cuda_device": torch.cuda.get_device_name(0) if torch.cuda.is_available() else None,
            "sklearn": sklearn.__version__, "xgboost": xgboost.__version__,
            "lightgbm": lightgbm.__version__, "catboost": catboost.__version__}


run_info = {"versions": versions(),
            "inputs_md5": {os.path.basename(p): md5(p) for p in glob.glob(f"{IN}/*") if os.path.isfile(p)},
            "timings": {}, "errors": {}}
metrics = {}
scores = {}   # genome -> {column: array}, plus ids


def path_for(name, model_name):
    return f"{OUT}/embeddings/{name}.{model_name}.npz"


def embed_setting(setting, cfg):
    embedders = {}
    for gram, model_name in cfg["jobs"]:
        if model_name not in embedders:
            t0 = time.perf_counter()
            embedders.clear()
            torch.cuda.empty_cache()
            embedders[model_name] = ESMEmbedder(model_name, device="cuda", half=cfg["half"],
                                                tokens_per_batch=cfg["tokens_per_batch"])
            run_info["timings"][f"load {model_name}"] = round(time.perf_counter() - t0, 1)
        emb = embedders[model_name]
        for part in ("train", "test", "test_nonredundant", "genome"):
            name = (f"pLM4VF_{gram}_{part}" if part != "genome" else SETS[gram]["genome"])
            if os.path.exists(path_for(name, model_name)):
                continue
            fasta = SETS[gram][part] if part != "genome" else f"{IN}/{SETS[gram]['genome']}.faa"
            ids, seqs = read_fasta(fasta)
            run = emb.embed(seqs)
            np.savez_compressed(path_for(name, model_name), ids=np.array(ids), X=run.embeddings)
            run_info["timings"][f"{setting} {name}"] = {
                "model": model_name, "proteins": len(seqs),
                "aa": sum(min(len(s), 1000) for s in seqs), "seconds": round(run.seconds, 1)}
            print(setting, name, run_info["timings"][f"{setting} {name}"], flush=True)
    embedders.clear()
    torch.cuda.empty_cache()


def load(name, model_name):
    data = np.load(path_for(name, model_name))
    return data["ids"], data["X"]


def train_setting(setting, cfg):
    for gram, model_name in cfg["jobs"]:
        key = f"{setting} {gram}"
        tr_ids, X_tr = load(f"pLM4VF_{gram}_train", model_name)
        y_tr = np.array([plm4vf_label(i) for i in tr_ids])
        metrics[key] = {"model": model_name, "train_n": len(y_tr), "train_vf": int(y_tr.sum())}
        g_ids, X_g = load(SETS[gram]["genome"], model_name)
        genome = SETS[gram]["genome"]
        scores.setdefault(genome, {"gene_id": list(g_ids)})
        for kind in ("logreg", "stacking"):
            t0 = time.perf_counter()
            model = build_model(kind, gram).fit(X_tr, y_tr)
            fit_s = round(time.perf_counter() - t0, 1)
            joblib.dump(model, f"{OUT}/models/{setting}_{gram}_{kind}.joblib")
            res = {"fit_seconds": fit_s}
            for part in ("test", "test_nonredundant"):
                te_ids, X_te = load(f"pLM4VF_{gram}_{part}", model_name)
                y_te = np.array([plm4vf_label(i) for i in te_ids])
                res[part] = evaluate(y_te, model.predict_proba(X_te)[:, 1])
                res[part]["n"] = len(y_te)
            metrics[key][kind] = res
            scores[genome][f"p_{setting}_{kind}"] = model.predict_proba(X_g)[:, 1]
            print(key, kind, json.dumps(res), flush=True)


def write_outputs():
    json.dump(metrics, open(f"{OUT}/test_metrics.json", "w"), indent=1)
    json.dump(run_info, open(f"{OUT}/run_info.json", "w"), indent=1)
    for genome, cols in scores.items():
        names = list(cols)
        with open(f"{OUT}/{genome}_vf_scores.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(names)
            for row in zip(*(cols[n] for n in names)):
                w.writerow([row[0]] + [f"{v:.4f}" for v in row[1:]])


for setting in RUN_SETTINGS:
    cfg = SETTINGS[setting]
    t0 = time.perf_counter()
    try:
        embed_setting(setting, cfg)
        train_setting(setting, cfg)
    except Exception:
        run_info["errors"][setting] = traceback.format_exc()
        print(run_info["errors"][setting], flush=True)
    run_info["timings"][f"{setting} total"] = round(time.perf_counter() - t0, 1)
    write_outputs()

print(json.dumps(metrics, indent=1))
