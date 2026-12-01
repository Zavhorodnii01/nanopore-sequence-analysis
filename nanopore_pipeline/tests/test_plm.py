"""pLM track: gene calling, BLAST-vs-pLM comparison helpers, classifier and embedder."""

from pathlib import Path

import numpy as np
import pytest

from config import settings
from nanopore_pipeline.plm import compare as cmp
from nanopore_pipeline.plm.gene_calling import call_genes, write_proteins

MRSA = settings.SAMPLES_DIR / "mrsa_reference.fasta"


def _slice_fasta(tmp_path: Path, n_bp: int) -> Path:
    seq = "".join(line.strip() for line in MRSA.read_text().splitlines()[1:])[:n_bp]
    out = tmp_path / "slice.fasta"
    out.write_text(f">slice\n{seq}\n")
    return out


@pytest.mark.skipif(not MRSA.exists(), reason="MRSA reference not present")
class TestGeneCalling:
    @pytest.fixture(autouse=True)
    def _needs_pyrodigal(self):
        # pyrodigal is an optional pLM dependency (requirements-plm.txt)
        pytest.importorskip("pyrodigal")

    def test_proteins_have_no_stop_and_valid_coordinates(self, tmp_path):
        genes = call_genes(_slice_fasta(tmp_path, 200_000))
        assert len(genes) > 100                      # ~1 gene per kb in bacteria
        assert all("*" not in g.protein for g in genes)
        assert all(1 <= g.start < g.end <= 200_000 for g in genes)
        assert all(g.length_aa >= 30 for g in genes)

    def test_short_input_uses_meta_mode_instead_of_failing(self, tmp_path):
        assert call_genes(_slice_fasta(tmp_path, 20_000))   # single mode cannot train on 20 kb

    def test_written_headers_round_trip_to_coordinates(self, tmp_path):
        genes = call_genes(_slice_fasta(tmp_path, 120_000))
        coords = cmp.read_gene_coords(write_proteins(genes, tmp_path / "p.faa"))
        assert len(coords) == len(genes)
        g = genes[0]
        assert coords[g.gene_id] == cmp.Interval(g.contig, g.start, g.end)


class TestTranslateCds:
    def test_alternative_start_becomes_methionine_and_stop_is_dropped(self):
        from nanopore_pipeline.plm.gene_calling import translate_cds
        assert translate_cds("GTGAAATTTTAA") == "MKF"          # GTG start, TAA stop

    def test_internal_stop_is_kept_so_pseudogenes_can_be_rejected(self):
        from nanopore_pipeline.plm.gene_calling import translate_cds
        assert translate_cds("ATGTAGAAATGA") == "M*K"

    def test_ambiguous_codon_gives_x_and_partial_codon_is_ignored(self):
        from nanopore_pipeline.plm.gene_calling import translate_cds
        assert translate_cds("ATGNNNGGCA") == "MXG"


class TestOverlap:
    def test_fraction_is_relative_to_shorter_interval(self):
        gene, hit = cmp.Interval("c", 1, 1000), cmp.Interval("c", 501, 700)
        assert cmp.overlap_fraction(gene, hit) == 1.0

    def test_other_contig_never_overlaps(self):
        assert cmp.overlap_fraction(cmp.Interval("a", 1, 100), cmp.Interval("b", 1, 100)) == 0.0

    def test_best_overlap_respects_minimum(self):
        gene = cmp.Interval("c", 1, 100)
        hits = [cmp.Interval("c", 90, 300, "small"), cmp.Interval("c", 40, 160, "big")]
        assert cmp.best_overlap(gene, hits, 0.5).label == "big"
        assert cmp.best_overlap(gene, hits[:1], 0.5) is None


class TestHousekeeping:
    @pytest.mark.parametrize("product", [
        "50S ribosomal protein L9", "30S ribosomal subunit protein S19", "serine--tRNA ligase",
        "isoleucyl-tRNA synthetase", "DNA-directed RNA polymerase subunit beta",
        "RNA polymerase alpha subunit", "F0F1 ATP synthase subunit gamma",
    ])
    def test_core_proteins_match(self, product):
        assert cmp.HOUSEKEEPING.search(product)

    @pytest.mark.parametrize("product", [
        "flagellum-specific ATP synthase",                  # FliI, a virulence factor
        "RNA polymerase sigma S factor RpoS",
        "methyltransferase for 50S ribosomal subunit protein L11",
        "mnm(5)-s(2)U34-tRNA synthesis 2-thiolation protein",
        "elongation factor Tu",                             # moonlighting VF, left out on purpose
    ])
    def test_virulence_related_or_other_proteins_do_not_match(self, product):
        assert not cmp.HOUSEKEEPING.search(product)


def test_feature_table_parsing_handles_partial_and_multi_interval_cds(tmp_path):
    ft = tmp_path / "x.ft"
    ft.write_text(
        ">Feature dbj|BA000007.3|\n"
        "190\t273\tgene\n\t\t\tgene\tthrL\n"
        "190\t273\tCDS\n\t\t\tproduct\tthr operon leader peptide\n"
        "<500\t600\tCDS\n700\t>800\n\t\t\tproduct\tsplit protein\n"
        "4186504\t4185683\tCDS\n\t\t\tproduct\t30S ribosomal subunit protein S19\n"
    )
    got = cmp.read_feature_table_products(ft)
    assert got == [
        cmp.Interval("BA000007.3", 190, 273, "thr operon leader peptide"),
        cmp.Interval("BA000007.3", 500, 800, "split protein"),
        cmp.Interval("BA000007.3", 4185683, 4186504, "30S ribosomal subunit protein S19"),
    ]


def test_gff_products(tmp_path):
    gff = tmp_path / "x.gff"
    gff.write_text("##gff-version 3\n"
                   "c\tRefSeq\tgene\t1\t90\t.\t+\t.\tID=g\n"
                   "c\tRefSeq\tCDS\t1\t90\t.\t+\t0\tID=cds;gene=spa;product=protein A;x=1\n")
    assert cmp.read_gff_products(gff) == [cmp.Interval("c", 1, 90, "protein A")]


def test_leakage_needs_high_identity_and_coverage(tmp_path):
    tsv = tmp_path / "d.tsv"
    tsv.write_text(
        "g1\tgi|1|\t99.0\t300\t300\t300\t1e-100\t600\n"        # seen, VF
        "g2\t0|0|tr|X\t95.0\t290\t300\t300\t1e-90\t500\n"       # seen, non-VF
        "g3\tgi|2|\t60.0\t300\t300\t300\t1e-50\t200\n"          # homolog, not seen
        "g4\tgi|3|\t99.0\t100\t300\t300\t1e-40\t180\n"          # fragment, not seen
    )
    from nanopore_pipeline.plm.classifier import plm4vf_label
    assert cmp.read_leakage(tsv, plm4vf_label) == {"g1": "seen_vf", "g2": "seen_nonvf"}


def test_summarise_counts_the_two_by_two_table():
    rows = [
        {"blast_vf": True, "p": 0.95, "leakage": "seen_vf", "housekeeping": False},
        {"blast_vf": True, "p": 0.2, "leakage": "unseen", "housekeeping": False},
        {"blast_vf": False, "p": 0.7, "leakage": "unseen", "housekeeping": True},
        {"blast_vf": False, "p": 0.1, "leakage": "unseen", "housekeeping": False},
    ]
    s = cmp.summarise(rows, "p", 0.5)
    assert (s["both"], s["blast_only"], s["plm_only"]) == (1, 1, 1)
    assert s["plm_recall_of_blast"] == 0.5
    assert s["plm_recall_of_blast_unseen"] == 0.0
    assert s["housekeeping_flagged"] == 1
    assert s["plm_positive_by_leakage"] == {"seen_vf": 1, "seen_nonvf": 0, "unseen": 1}
    assert cmp.summarise(rows, "p", 0.9)["plm_positive"] == 1


class TestClassifier:
    @pytest.fixture
    def data(self):
        rng = np.random.default_rng(0)
        X = rng.normal(size=(160, 16))
        y = (X[:, 0] + 0.3 * rng.normal(size=160) > 0).astype(int)
        return X, y

    def test_label_from_pLM4VF_header(self):
        from nanopore_pipeline.plm.classifier import plm4vf_label
        assert plm4vf_label("0|0|tr|A0A0E8TN97|A0A0E8TN97_STREE") == 0
        assert plm4vf_label("gi|21392822|ref|NP_652902.1|") == 1

    def test_evaluate_uses_fixed_threshold(self):
        pytest.importorskip("sklearn")
        from nanopore_pipeline.plm.classifier import evaluate
        m = evaluate(np.array([1, 1, 0, 0]), np.array([0.9, 0.4, 0.6, 0.1]))
        assert (m["tp"], m["fn"], m["fp"], m["tn"]) == (1, 1, 1, 1)
        assert m["acc"] == 0.5 and m["auc"] == 0.75

    @pytest.mark.parametrize("gram", ["positive", "negative"])
    def test_stacking_learns_a_simple_signal(self, data, gram):
        pytest.importorskip("sklearn")
        if gram == "negative":
            for mod in ("xgboost", "lightgbm", "catboost"):
                pytest.importorskip(mod)
        from nanopore_pipeline.plm.classifier import build_model, evaluate
        X, y = data
        model = build_model("stacking", gram).fit(X[:120], y[:120])
        assert evaluate(y[120:], model.predict_proba(X[120:])[:, 1])["auc"] > 0.8

    def test_scaler_is_fitted_on_training_data_only(self, data):
        """A protein's score must not depend on what else is in the prediction batch."""
        pytest.importorskip("sklearn")
        from nanopore_pipeline.plm.classifier import build_model
        X, y = data
        model = build_model("logreg", "positive").fit(X[:120], y[:120])
        alone = model.predict_proba(X[120:121])[:, 1]
        in_batch = model.predict_proba(X[120:])[:1, 1]
        assert alone == pytest.approx(in_batch)

    def test_balanced_logreg_does_not_call_everything_negative(self, data):
        """With 10x more negatives an unweighted model drifts to 'not VF'; balancing keeps recall."""
        pytest.importorskip("sklearn")
        from nanopore_pipeline.plm.classifier import build_model
        X, y = data
        X_extra = np.vstack([X[y == 0]] * 10)
        X_all, y_all = np.vstack([X, X_extra]), np.concatenate([y, np.zeros(len(X_extra), int)])
        p = build_model("logreg", "positive", balanced=True).fit(X_all, y_all).predict_proba(X[y == 1])[:, 1]
        assert (p >= 0.5).mean() > 0.7
        with pytest.raises(ValueError):
            build_model("stacking", "positive", balanced=True)

    def test_unknown_gram_is_rejected(self):
        pytest.importorskip("sklearn")
        from nanopore_pipeline.plm.classifier import build_model
        with pytest.raises(ValueError):
            build_model("logreg", "unknown")


def test_embedding_dim_for_esm2_and_esm1b_model_layouts():
    """ESM-1b has no ``embed_dim`` attribute (the first Kaggle run failed on this)."""
    from types import SimpleNamespace

    from nanopore_pipeline.plm.embedder import embedding_dim

    assert embedding_dim(SimpleNamespace(embed_dim=2560)) == 2560                 # ESM-2
    assert embedding_dim(SimpleNamespace(args=SimpleNamespace(embed_dim=1280))) == 1280  # ESM-1b


_EMBED_CHECK = """
import numpy as np
from nanopore_pipeline.plm.embedder import ESMEmbedder
emb = ESMEmbedder("esm2_t6_8M_UR50D", device="cpu", tokens_per_batch=60)
seqs = ["MKTAYIAKQRQISFVKSHFSRQ", "MSEKEIWEKVLEIAQEKLSAVSYSTFLKD" * 3, "MA"]
batched = emb.embed(seqs).embeddings
single = np.stack([emb.embed([s]).embeddings[0] for s in seqs])
assert batched.shape == (3, 320), batched.shape
assert np.allclose(batched, single, atol=1e-4)
print("OK")
"""


def test_batched_embeddings_equal_single_protein_embeddings():
    """Padding inside a batch must not change a protein's embedding.

    Runs in a fresh process: on macOS torch deadlocks when LightGBM's OpenMP runtime is
    already loaded in the same process (as it is after the classifier tests).
    """
    import subprocess
    import sys

    torch = pytest.importorskip("torch")
    pytest.importorskip("esm")
    weights = Path(torch.hub.get_dir()) / "checkpoints" / "esm2_t6_8M_UR50D.pt"
    if not weights.exists():
        pytest.skip("tiny ESM-2 weights not cached (avoid a download in tests)")
    result = subprocess.run([sys.executable, "-c", _EMBED_CHECK], cwd=settings.BASE_DIR,
                            capture_output=True, text=True, timeout=300)
    assert result.returncode == 0 and "OK" in result.stdout, result.stderr[-2000:]
