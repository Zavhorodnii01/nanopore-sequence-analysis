"""
Kaggle GPU run, round 2 of the pLM track (diploma thesis). Three follow-up experiments after
round 1 showed that the re-trained pLM4VF flags ~2/3 of every genome as virulent:

  A  ESM embeddings of four NON-pathogenic proteomes (B. subtilis 168, L. lactis MG1363:
     ESM-2 650M; P. putida KT2440, C. crescentus CB15: ESM-1b), to retrain the classifier
     with real-genome negatives (training and evaluation happen locally, they take seconds).
  B  ESM embeddings of the frozen VFDB setA proteins (translated from the pipeline's
     nucleotide file) with both models, for an embedding-similarity search.
  C  VirulentHunter (Chen et al. 2025, Brief Bioinform 26(3)), a published fine-tuned
     ESM-2 150M, on the two test genomes and the four non-pathogenic genomes, with a sanity
     check on its own test set.

Input: private dataset <kaggle-user>/plm-inputs (same embedder.py as the repo).
Pushed with ``kaggle kernels push -p kaggle/round2 --accelerator NvidiaTeslaT4``.
"""

import subprocess
import sys

VH_COMMIT = "aa9ea2f3fbe46075e09f82b2909f75c73d398749"
# Version 1 of this kernel (2026-10-25) ran both steps; VirulentHunter crashed on loading:
# recent peft refuses Kaggle's preinstalled torchao 0.10. Nothing here uses torchao, so it is
# removed (peft then skips its torchao path). Version 2 runs only the VirulentHunter step,
# the embeddings from version 1 were already downloaded.
RUN_STEPS = ("run_virulenthunter",)
subprocess.run([sys.executable, "-m", "pip", "uninstall", "-y", "-q", "torchao"], check=False)
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "fair-esm==2.0.0", "peft"], check=True)
subprocess.run(["git", "clone", "-q", "https://github.com/mini-ops996/VirulentHunter.git",
                "/kaggle/tmp/VirulentHunter"], check=True)
subprocess.run(["git", "-C", "/kaggle/tmp/VirulentHunter", "checkout", "-q", VH_COMMIT], check=True)

import csv
import glob
import hashlib
import json
import os
import platform
import time
import traceback

import numpy as np
import torch

IN = os.path.dirname(glob.glob("/kaggle/input/**/embedder.py", recursive=True)[0])
OUT = "/kaggle/working"
VH = "/kaggle/tmp/VirulentHunter"
sys.path.insert(0, IN)
from embedder import ESMEmbedder  # noqa: E402

os.makedirs(f"{OUT}/embeddings", exist_ok=True)
NEG_POSITIVE = ["neg_bsubtilis_168", "neg_llactis_MG1363"]
NEG_NEGATIVE = ["neg_pputida_KT2440", "neg_ccrescentus_CB15"]
EMBED_JOBS = {   # model -> proteomes
    "esm2_t33_650M_UR50D": NEG_POSITIVE + ["vfdb_setA_translated"],
    "esm1b_t33_650M_UR50S": NEG_NEGATIVE + ["vfdb_setA_translated"],
}
VH_INPUTS = ["mrsa_reference", "ecoli_O157H7_reference"] + NEG_POSITIVE + NEG_NEGATIVE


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


import transformers  # noqa: E402

run_info = {"versions": {"python": platform.python_version(), "torch": torch.__version__,
                         "transformers": transformers.__version__,
                         "gpu": torch.cuda.get_device_name(0)},
            "virulenthunter_commit": VH_COMMIT,
            "inputs_md5": {os.path.basename(p): md5(p) for p in glob.glob(f"{IN}/*.faa")},
            "timings": {}, "errors": {}}


def save_info():
    json.dump(run_info, open(f"{OUT}/run_info.json", "w"), indent=1)


# ── C: VirulentHunter (small model, run first) ─────────────────────────────────────────
def run_virulenthunter():
    import peft
    from transformers import AutoModelForSequenceClassification, AutoTokenizer

    run_info["versions"]["peft"] = peft.__version__
    base_name = "facebook/esm2_t30_150M_UR50D"
    tok = AutoTokenizer.from_pretrained(base_name)
    base = AutoModelForSequenceClassification.from_pretrained(base_name)
    model = peft.PeftModel.from_pretrained(base, f"{VH}/models/binary/").eval().cuda()

    def score(seqs, batch=16, pad_to_max=False):
        """P(VF) per sequence. Their predict.py pads every sequence to 2000 tokens one at a
        time; length-sorted batches with padding to the longest give the same output (the
        classifier reads the CLS token and padding is masked), checked below."""
        order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
        out = np.zeros(len(seqs), dtype=np.float32)
        for s in range(0, len(order), batch):
            idx = order[s:s + batch]
            enc = tok([seqs[i] for i in idx], truncation=True, max_length=2000, return_tensors="pt",
                      padding="max_length" if pad_to_max else "longest").to("cuda")
            with torch.no_grad():
                p = torch.softmax(model(**enc).logits.float(), dim=-1)[:, 1].cpu().numpy()
            out[idx] = p
        return out

    # Sanity 1: batching/padding does not change the scores.
    ids, seqs = read_fasta(f"{IN}/mrsa_reference.faa")
    rng = np.random.default_rng(0)
    pick = rng.choice(len(seqs), 24, replace=False)
    sub = [seqs[i] for i in pick]
    a = np.array([score([s], batch=1, pad_to_max=True)[0] for s in sub])
    b = score(sub, batch=16)
    run_info["vh_padding_max_abs_diff"] = float(np.abs(a - b).max())

    # Sanity 2: their own test set should give the published-level performance.
    from sklearn.metrics import accuracy_score, roc_auc_score
    t_ids, t_seqs = read_fasta(f"{VH}/data/binary/test.fasta")
    labels = {row["id"]: int(row["label"]) for row in csv.DictReader(open(f"{VH}/data/binary/test_labels.csv"))}
    y = np.array([labels[i] for i in t_ids])
    t0 = time.perf_counter()
    p = score(t_seqs)
    run_info["vh_own_test"] = {"n": len(y), "vf": int(y.sum()), "auc": round(float(roc_auc_score(y, p)), 3),
                               "acc": round(float(accuracy_score(y, p >= 0.5)), 3),
                               "seconds": round(time.perf_counter() - t0, 1)}
    print("VirulentHunter own test:", run_info["vh_own_test"], "padding diff:",
          run_info["vh_padding_max_abs_diff"], flush=True)
    save_info()

    for name in VH_INPUTS:
        ids, seqs = read_fasta(f"{IN}/{name}.faa")
        t0 = time.perf_counter()
        p = score(seqs)
        run_info["timings"][f"VH {name}"] = {"proteins": len(seqs), "seconds": round(time.perf_counter() - t0, 1)}
        with open(f"{OUT}/vh_scores_{name}.tsv", "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["gene_id", "p_virulenthunter"])
            w.writerows([i, f"{v:.4f}"] for i, v in zip(ids, p))
        print("VH", name, run_info["timings"][f"VH {name}"], "flagged>=0.5:", int((p >= 0.5).sum()), flush=True)
        save_info()
    del model, base
    torch.cuda.empty_cache()


# ── A + B: ESM embeddings ──────────────────────────────────────────────────────────────
def run_embeddings():
    for model_name, names in EMBED_JOBS.items():
        t0 = time.perf_counter()
        emb = ESMEmbedder(model_name, device="cuda", tokens_per_batch=8000)
        run_info["timings"][f"load {model_name}"] = round(time.perf_counter() - t0, 1)
        for name in names:
            ids, seqs = read_fasta(f"{IN}/{name}.faa")
            run = emb.embed(seqs)
            np.savez_compressed(f"{OUT}/embeddings/{name}.{model_name}.npz", ids=np.array(ids), X=run.embeddings)
            run_info["timings"][f"{model_name} {name}"] = {"proteins": len(seqs), "seconds": round(run.seconds, 1)}
            print(model_name, name, run_info["timings"][f"{model_name} {name}"], flush=True)
            save_info()
        del emb
        torch.cuda.empty_cache()


for step in (run_virulenthunter, run_embeddings):
    if step.__name__ not in RUN_STEPS:
        continue
    t0 = time.perf_counter()
    try:
        step()
    except Exception:
        run_info["errors"][step.__name__] = traceback.format_exc()
        print(run_info["errors"][step.__name__], flush=True)
    run_info["timings"][f"{step.__name__} total"] = round(time.perf_counter() - t0, 1)
    save_info()
