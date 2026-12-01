"""
Protein embeddings from ESM protein language models (fair-esm).

One fixed-length vector per protein: the last-layer representation averaged over the
residues (start/end tokens excluded), as in pLM4VF. Proteins longer than ``max_length``
are truncated to their first ``max_length`` residues, as in the pLM4VF notebooks
(ESM-1b cannot take more than 1022 residues).

The weights (about 2.5 GB per 650M model) are downloaded by fair-esm into the torch hub
cache on first use.

torch and fair-esm are optional dependencies (requirements-plm.txt), imported lazily so
that the rest of the pipeline does not need them.
"""

from __future__ import annotations

import logging
import time
from dataclasses import dataclass

import numpy as np

logger = logging.getLogger(__name__)

# pLM4VF model choice per Gram type (Liu et al. 2025, BMC Biology 23:307).
MODEL_FOR_GRAM = {
    "positive": "esm2_t33_650M_UR50D",
    "negative": "esm1b_t33_650M_UR50S",
}


@dataclass
class EmbeddingRun:
    embeddings: np.ndarray   # shape (n_proteins, dim), float32, in input order
    model_name: str
    device: str
    seconds: float


def pick_device(requested: str | None = None) -> str:
    import torch

    if requested:
        return requested
    if torch.backends.mps.is_available():
        return "mps"
    if torch.cuda.is_available():
        return "cuda"
    return "cpu"


def embedding_dim(model) -> int:
    """ESM-2 models have ``embed_dim``; ESM-1b (ProteinBertModel) keeps it in ``args``."""
    if hasattr(model, "embed_dim"):
        return model.embed_dim
    return model.args.embed_dim


class ESMEmbedder:
    def __init__(self, model_name: str, device: str | None = None, max_length: int = 1000,
                 tokens_per_batch: int = 1000, half: bool = False):
        """``half=True`` runs the model in float16 (GPU only), e.g. to fit ESM-2 3B on a 16 GB GPU."""
        import esm
        import torch

        self.model_name = model_name
        self.device = pick_device(device)
        self.max_length = max_length
        self.tokens_per_batch = tokens_per_batch
        self.half = half
        self.model, self.alphabet = getattr(esm.pretrained, model_name)()
        if half:
            self.model.half()
        self.model.eval().to(self.device)
        self.layer = self.model.num_layers
        self.batch_converter = self.alphabet.get_batch_converter()
        self._torch = torch

    def embed(self, sequences: list[str]) -> EmbeddingRun:
        """Embed ``sequences``; batches are built from length-sorted proteins."""
        torch = self._torch
        seqs = [s[: self.max_length] for s in sequences]
        order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
        out = np.zeros((len(seqs), embedding_dim(self.model)), dtype=np.float32)

        started = time.perf_counter()
        batch: list[int] = []
        for idx in order + [None]:
            if idx is not None:
                longest = max([len(seqs[i]) for i in batch] + [len(seqs[idx])]) + 2
                if not batch or longest * (len(batch) + 1) <= self.tokens_per_batch:
                    batch.append(idx)
                    continue
            if batch:
                _, _, tokens = self.batch_converter([(str(i), seqs[i]) for i in batch])
                with torch.no_grad():
                    reps = self.model(tokens.to(self.device), repr_layers=[self.layer],
                                      return_contacts=False)["representations"][self.layer]
                for row, i in enumerate(batch):
                    n = len(seqs[i])
                    out[i] = reps[row, 1: n + 1].float().mean(0).cpu().numpy()
            batch = [idx] if idx is not None else []
        seconds = time.perf_counter() - started
        logger.info("Embedded %d proteins with %s on %s in %.1f s",
                    len(seqs), self.model_name, self.device, seconds)
        return EmbeddingRun(out, self.model_name, self.device, seconds)
