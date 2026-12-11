"""Tests for the Pathogenicity Classifier.

These tests were rewritten during the audit. The previous versions asserted the
behaviour the audit disproved, and so passed while the science was wrong:

* they seeded ``category="Secretion System"`` and ``drug_class="Beta-Lactam
  Resistance"`` — vocabulary that appears in neither VFDB nor CARD, invented by the
  old keyword seeder (F5, F12). Fixtures now use the real vocabularies: VFDB's
  curated VFC categories and ARO drug-class labels.
* they asserted TPM, a transcript-abundance measure that does not apply to DNA read
  counts (F9). Abundance is now reads per kb of reference gene per Gb of sample.
* ``test_critical_risk_when_multiple_critical_cats`` asserted a tier that fired on
  that invented vocabulary; risk is now scored additively over independent evidence
  and is asserted on ordering rather than on a hardcoded tier name.
"""

import itertools
import json

import pytest
from pathlib import Path

from nanopore_pipeline.models.database import (
    init_db, get_session_factory, Base,
    Sample, VirulenceFactorEntry, AMREntry, AlignmentHit,
)
from nanopore_pipeline.classifier.pathogenicity import PathogenicityClassifier
from nanopore_pipeline.classifier.risk_model import (
    assess_risk,
    band_for_score,
    MAX_SCORE,
    RISK_BANDS,
    VIRULENCE_WEIGHTS,
)


@pytest.fixture
def db_url(tmp_path: Path) -> str:
    return f"sqlite:///{tmp_path / 'test_classifier.db'}"


@pytest.fixture
def populated_db(db_url: str):
    """Create a DB with sample, VF entries, AMR entries, and alignment hits."""
    init_db(db_url)
    SessionFactory = get_session_factory(db_url)
    session = SessionFactory()

    # Sample. total_bases is required: abundance is normalised per Gb of sample, so a
    # sample with reads but no base count cannot be normalised and the classifier now
    # refuses rather than silently dividing by zero (F9).
    sample = Sample(sample_name="test_patient", file_path="/tmp/reads.fastq",
                    total_reads=10000, total_bases=50_000_000)
    session.add(sample)
    session.flush()

    # VF entries. Categories are real VFDB VFC labels, verified against
    # VFDB_setA_nt.fas: "Adherence" (VFC0001), "Exotoxin" (VFC0235),
    # "Effector delivery system" (VFC0086) — the last is VFDB's name for what the old
    # fixture called "Secretion System", a label VFDB does not use.
    vf_adherence = VirulenceFactorEntry(
        vfdb_id="VFG000001", gene_name="fimA", product="fimbrial adhesin",
        organism="Escherichia coli", category="Adherence", subcategory="adhesin",
        vfc_id="VFC0001", header_parsed=True,
        sequence="ATCG" * 100, seq_length=400,
    )
    vf_toxin = VirulenceFactorEntry(
        vfdb_id="VFG000002", gene_name="stx1", product="shiga toxin",
        organism="Escherichia coli", category="Exotoxin", subcategory="toxin",
        vfc_id="VFC0235", header_parsed=True,
        sequence="GCTA" * 100, seq_length=400,
    )
    vf_secretion = VirulenceFactorEntry(
        vfdb_id="VFG000003", gene_name="escN", product="type III secretion ATPase",
        organism="Escherichia coli", category="Effector delivery system",
        subcategory="t3ss", vfc_id="VFC0086", header_parsed=True,
        sequence="TTTT" * 100, seq_length=400,
    )
    session.add_all([vf_adherence, vf_toxin, vf_secretion])
    session.flush()

    # AMR entry. ARO:3000873 -> "TEM-1", verified against this repository's own
    # data/card/aro.owl via reference_parsers.load_aro() (8,564 labelled terms). The
    # mapping is pinned by TestAccessionsUsedInFixtures in test_reference_parsers.py,
    # which resolves every accession a fixture hard-codes against the shipped ontology,
    # so a wrong accession or a CARD renumbering fails there rather than silently
    # encoding a false identifier here. drug_class and mechanism use ARO's vocabulary.
    amr = AMREntry(
        card_id="ARO:3000873", gene_name="TEM-1", aro_accession="ARO:3000873",
        aro_name="TEM-1",
        drug_class="beta-lactam antibiotic",
        drug_classes=json.dumps(["cephalosporin", "monobactam", "penicillin beta-lactam"]),
        resistance_mechanism="antibiotic inactivation",
        organism="Escherichia coli", sequence="AAAA" * 100, seq_length=400,
    )
    session.add(amr)
    session.flush()

    # Alignment hits
    hits = [
        AlignmentHit(sample_id=sample.id, query_id="read_1", hit_type="VF",
                     reference_id=vf_adherence.id, subject_id="VFG000001",
                     percent_identity=95.0, alignment_length=380,
                     evalue=1e-50, bitscore=200, query_length=420, subject_length=400,
                     query_coverage=90.5, subject_coverage=95.0),
        AlignmentHit(sample_id=sample.id, query_id="read_2", hit_type="VF",
                     reference_id=vf_toxin.id, subject_id="VFG000002",
                     percent_identity=92.0, alignment_length=360,
                     evalue=1e-40, bitscore=160, query_length=400, subject_length=400,
                     query_coverage=90.0, subject_coverage=90.0),
        AlignmentHit(sample_id=sample.id, query_id="read_3", hit_type="VF",
                     reference_id=vf_secretion.id, subject_id="VFG000003",
                     percent_identity=88.0, alignment_length=340,
                     evalue=1e-30, bitscore=120, query_length=380, subject_length=400,
                     query_coverage=89.5, subject_coverage=85.0),
        AlignmentHit(sample_id=sample.id, query_id="read_4", hit_type="AMR",
                     amr_reference_id=amr.id, subject_id="ARO:3000873",
                     percent_identity=99.0, alignment_length=396,
                     evalue=1e-80, bitscore=400, query_length=400, subject_length=400,
                     query_coverage=99.0, subject_coverage=99.0),
    ]
    session.add_all(hits)
    session.commit()
    session.close()

    return db_url, sample.id


class TestPathogenicityClassifier:
    def test_classify_returns_profiles(self, populated_db):
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        result = classifier.classify_sample(sample_id)
        assert len(result.profiles) > 0

    def test_categories_use_source_database_vocabulary(self, populated_db):
        """Categories must be the labels VFDB and CARD actually publish (F5, F12)."""
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        result = classifier.classify_sample(sample_id)
        cats = {p.category for p in result.profiles}
        assert "Adherence" in cats
        assert "Exotoxin" in cats
        assert "Effector delivery system" in cats      # VFDB's own term
        assert "beta-lactam antibiotic" in cats        # ARO's own term
        # The invented vocabulary must not reappear.
        assert "Secretion System" not in cats
        assert "Beta-Lactam Resistance" not in cats

    def test_risk_score_is_bounded_and_explained(self, populated_db):
        """Every risk score carries the reasons that produced it (F12)."""
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        result = classifier.classify_sample(sample_id)
        risk = result.risk
        assert 0.0 <= risk.risk_score <= 100.0
        # Assert against the model's own band vocabulary rather than a literal
        # list. The literal here was stale — it named Minimal/Moderate/Very high,
        # none of which RISK_BANDS can produce — and passed only because this
        # fixture happens to score into "Low"/"High", the two names the stale and
        # real vocabularies share. A Critical or Medium result would have failed
        # it for the wrong reason (F33).
        assert risk.risk_level in {name for _, name in RISK_BANDS}
        assert risk.rationale, "risk score must be traceable to its contributions"
        assert risk.caveats, "homology-based detection limits must be stated"

    def test_toxin_bearing_sample_outranks_adherence_only_sample(self, populated_db, db_url):
        """Risk must be ordered by evidence, not by a hardcoded tier name."""

        toxin = assess_risk({"Exotoxin": 3, "Effector delivery system": 2},
                            {"beta-lactam antibiotic": 1}, total_reads=10000)
        adherence = assess_risk({"Adherence": 3}, {}, total_reads=10000)
        assert toxin.risk_score > adherence.risk_score

    def test_abundance_reported_in_valid_units(self, populated_db):
        """Abundance is reads/kb/Gb; TPM must not reappear (F9)."""
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        result = classifier.classify_sample(sample_id)
        for p in result.profiles:
            assert p.reads_per_kb_per_gb >= 0
            assert not hasattr(p, "tpm"), "TPM does not apply to DNA read counts"

    def test_classification_stored_in_db(self, populated_db):
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        classifier.classify_sample(sample_id)

        from nanopore_pipeline.models.database import ClassificationResult
        SessionFactory = get_session_factory(db_url)
        session = SessionFactory()
        results = session.query(ClassificationResult).filter_by(
            sample_id=sample_id
        ).all()
        assert len(results) > 0
        session.close()


class TestComparesamples:
    def test_compare_returns_dict(self, populated_db):
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        classifier.classify_sample(sample_id)   # comparison reads stored results
        # Compare sample with itself (trivial but tests the code path)
        comparison = classifier.compare_samples(sample_id, sample_id)
        assert isinstance(comparison, dict)
        assert len(comparison) > 0

    def test_self_comparison_gives_zero_log2_fold_change(self, populated_db):
        """log2(x/x) = 0. Fold change is computed on ``reads_per_kb_per_gb``, the
        measure that replaced TPM (F9), and reported as log2 so that up and down
        are symmetric.
        """
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        classifier.classify_sample(sample_id)
        comparison = classifier.compare_samples(sample_id, sample_id)
        assert comparison["categories"], "comparison must report categories"
        for entry in comparison["categories"]:
            assert entry["log2_fold_change"] == pytest.approx(0.0)
            assert entry["present_in"] == "both"


    def test_three_way_comparison_is_positional_and_has_no_fold_change(self, populated_db):
        """More than two samples: values, gene counts and detection are one entry per
        sample, in the order given; a pairwise log2 fold change is not defined."""
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        classifier.classify_sample(sample_id)
        comparison = classifier.compare_many([sample_id, sample_id, sample_id])
        assert [s["id"] for s in comparison["samples"]] == [sample_id] * 3
        assert comparison["categories"]
        for entry in comparison["categories"]:
            assert len(entry["values"]) == 3
            assert len(entry["gene_counts"]) == 3
            assert entry["detected_in"] == [True, True, True]
            assert entry["log2_fold_change"] is None
            assert entry["present_in"] == "all"

    def test_fewer_than_two_samples_is_refused(self, populated_db):
        db_url, sample_id = populated_db
        classifier = PathogenicityClassifier(db_url)
        with pytest.raises(ValueError, match="At least two"):
            classifier.compare_many([sample_id])


class TestAbundanceComputation:
    """Reads per kb of reference gene per Gb of sample — replaces TPM (F9).

    TPM was invalid here on two counts: it is a transcript-abundance measure applied
    to DNA read counts, and the old implementation rescaled it within each category,
    so values were not comparable across categories or samples.
    """

    TOTALS = dict(total_sample_bases=1_000_000_000, total_sample_reads=1_000_000)

    def test_longer_gene_gives_lower_abundance_at_equal_read_count(self):
        from nanopore_pipeline.alignment.hit_filtering import compute_abundance

        result = {a.gene_id: a for a in compute_abundance(
            {"short": ("geneS", "Adherence", 100, 500),
             "long": ("geneL", "Adherence", 100, 5000)}, **self.TOTALS)}
        assert result["short"].rpk > result["long"].rpk
        assert result["long"].rpk == pytest.approx(result["short"].rpk / 10)

    def test_scales_linearly_with_read_count(self):
        from nanopore_pipeline.alignment.hit_filtering import compute_abundance

        result = {a.gene_id: a for a in compute_abundance(
            {"a": ("geneA", "Adherence", 50, 1000),
             "b": ("geneB", "Adherence", 100, 1000)}, **self.TOTALS)}
        assert result["b"].rpk == pytest.approx(2 * result["a"].rpk)

    def test_normalisation_is_global_not_per_category(self):
        """Two categories with identical evidence must get identical values (F9)."""
        from nanopore_pipeline.alignment.hit_filtering import compute_abundance

        result = {a.gene_id: a for a in compute_abundance(
            {"vf": ("geneV", "Adherence", 100, 1000),
             "amr": ("geneA", "beta-lactam antibiotic", 100, 1000)}, **self.TOTALS)}
        assert result["vf"].reads_per_kb_per_gb == pytest.approx(
            result["amr"].reads_per_kb_per_gb
        )

    def test_zero_length_gene_is_dropped_not_silently_zeroed(self):
        """A gene with no reference length cannot be length-normalised, so it is
        excluded and logged rather than reported with a fabricated value."""
        from nanopore_pipeline.alignment.hit_filtering import compute_abundance

        result = {a.gene_id: a for a in compute_abundance(
            {"z": ("geneZ", "Adherence", 100, 0),
             "ok": ("geneOK", "Adherence", 100, 1000)}, **self.TOTALS)}
        assert "z" not in result
        assert "ok" in result

    def test_refuses_sample_without_totals(self):
        """A sample with no base count cannot be depth-normalised; refuse, don't guess."""
        from nanopore_pipeline.alignment.hit_filtering import compute_abundance

        with pytest.raises(ValueError, match="must be positive"):
            compute_abundance({"a": ("geneA", "Adherence", 10, 1000)},
                              total_sample_bases=0, total_sample_reads=1000)

class TestHundredPointScale:
    """The score is a plain additive sum on a 0-100 scale with no cap.

    The weights were chosen so that the largest sum any sample can reach is exactly
    100: 78 points of virulence (15, 12, 9, three categories of 6, eight of 3) and
    22 points of resistance (6, 6, 10). The earlier rule summed to a maximum of 165
    and capped at 100, so every well-armed sample read 100 and could not be told
    apart from another (F34). With no cap there is nothing to flag, and the
    ``risk_score_unclamped`` and ``risk_score_saturated`` fields no longer exist.
    """

    WEIGHTS = {
        "Exotoxin": 15, "Effector delivery system": 12, "Invasion": 9,
        "Adherence": 6, "Immune modulation": 6, "Stress survival": 6,
        "Exoenzyme": 3, "Motility": 3, "Biofilm": 3,
        "Nutritional/Metabolic factor": 3,
        "Antimicrobial activity/Competitive advantage": 3, "Regulation": 3,
        "Post-translational modification": 3, "Others": 3,
    }
    AMR_BY_STATE = {
        "none": {},
        "one class": {"penicillin beta-lactam": 1},
        "multidrug": {"penicillin beta-lactam": 1, "aminoglycoside": 1, "tetracycline": 1},
        "last line": {"carbapenem": 1},
        "multidrug and last line": {"carbapenem": 1, "aminoglycoside": 1, "tetracycline": 1},
    }

    def test_weights_are_the_published_ones(self):
        assert VIRULENCE_WEIGHTS == self.WEIGHTS

    def test_the_weights_sum_to_exactly_100(self):
        assert sum(VIRULENCE_WEIGHTS.values()) == 78
        assert MAX_SCORE == 100

    def test_bands_are_the_published_ones(self):
        assert RISK_BANDS == ((42, "Critical"), (30, "High"), (15, "Medium"), (0, "Low"))
        for score, band in [(0, "Low"), (14, "Low"), (15, "Medium"), (29, "Medium"),
                            (30, "High"), (41, "High"), (42, "Critical"), (100, "Critical")]:
            assert band_for_score(score) == band, score

    def test_the_maximum_profile_scores_exactly_100_and_is_not_capped(self):
        risk = assess_risk(
            virulence_genes_by_category={c: 3 for c in VIRULENCE_WEIGHTS},
            amr_genes_by_drug_class=self.AMR_BY_STATE["multidrug and last line"],
            total_reads=1,
            input_kind="assembly",
        )
        assert risk.risk_score == 100.0
        assert risk.risk_level == "Critical"
        assert not any("saturat" in line.lower() or "capped" in line.lower()
                       for line in risk.rationale + risk.caveats)

    def test_the_saturation_fields_are_gone_from_the_payload(self):
        payload = assess_risk({"Exotoxin": 1}, {}).as_dict()
        assert "risk_score_unclamped" not in payload
        assert "risk_score_saturated" not in payload
        assert not hasattr(assess_risk({"Exotoxin": 1}, {}), "raw_score")

    def test_each_rationale_line_states_the_new_points(self):
        risk = assess_risk(
            {"Exotoxin": 2, "Adherence": 1, "Motility": 1},
            {"carbapenem": 1, "aminoglycoside": 1, "tetracycline": 1},
        )
        assert risk.risk_score == 15 + 6 + 3 + 6 + 6 + 10
        text = "\n".join(risk.rationale)
        for expected in ("Exotoxin: 2 gene(s) detected (+15)", "Adherence: 1 gene(s) detected (+6)",
                         "Motility: 1 gene(s) detected (+3)", "(+6)", "(+10)"):
            assert expected in text

    def test_an_unlisted_virulence_label_cannot_push_the_score_past_100(self):
        risk = assess_risk(
            {**{c: 1 for c in VIRULENCE_WEIGHTS}, "Made-up A": 1, "Made-up B": 1},
            self.AMR_BY_STATE["multidrug and last line"],
        )
        assert risk.risk_score == 100.0

    def test_unclassified_is_excluded(self):
        assert assess_risk({"Unclassified": 7}, {"Unclassified": 3}).risk_score == 0.0


class TestHundredPointScaleEquivalence:
    """The 100-point weights and bands assign every profile to the band it had before.

    Earlier rule: weights 25, 20, 15, 10 (x3), 5 (x8), AMR 10 / +10 / +15, capped at
    100, bands 70 / 50 / 25. The reference below reproduces it so that the claim is
    tested rather than asserted.
    """

    OLD_BANDS = ((70, "Critical"), (50, "High"), (25, "Medium"), (0, "Low"))
    OLD_WEIGHTS = {
        "Exotoxin": 25, "Effector delivery system": 20, "Invasion": 15,
        "Adherence": 10, "Immune modulation": 10, "Stress survival": 10,
    }

    @classmethod
    def _old_band(cls, score: float) -> str:
        score = min(100.0, score)
        return next(label for threshold, label in cls.OLD_BANDS if score >= threshold)

    @classmethod
    def _old_total(cls, categories: set[str], res: str) -> float:
        total = sum(cls.OLD_WEIGHTS.get(c, 5) for c in categories)
        if res != "none":
            total += 10
        if "multidrug" in res:
            total += 10
        if "last line" in res:
            total += 15
        return total

    def test_all_1440_count_profiles_keep_their_band(self):
        """Exotoxin, effector, invasion present or absent; 0-3 of the 3 mid-weight
        categories; 0-8 of the 8 low-weight categories; five resistance states."""
        old = {"Exotoxin": 25, "Effector delivery system": 20, "Invasion": 15}
        new = {"Exotoxin": 15, "Effector delivery system": 12, "Invasion": 9}
        old_res = [0, 10, 20, 25, 35]
        new_res = [0, 6, 12, 16, 22]
        profiles = 0
        for exo, eff, inv in itertools.product((0, 1), repeat=3):
            for mid in range(4):
                for low in range(9):
                    for r in range(5):
                        old_sum = (exo * old["Exotoxin"] + eff * old["Effector delivery system"]
                                   + inv * old["Invasion"] + 10 * mid + 5 * low + old_res[r])
                        new_sum = (exo * new["Exotoxin"] + eff * new["Effector delivery system"]
                                   + inv * new["Invasion"] + 6 * mid + 3 * low + new_res[r])
                        assert new_sum <= 100
                        assert band_for_score(new_sum) == self._old_band(old_sum), \
                            (exo, eff, inv, mid, low, r, old_sum, new_sum)
                        profiles += 1
        assert profiles == 1440

    def test_every_category_subset_through_assess_risk_keeps_its_band(self):
        """The same check through the real function: 2^14 category subsets x 5
        resistance states, with no score above 100."""
        categories = list(VIRULENCE_WEIGHTS)
        checked = 0
        for mask in range(1 << len(categories)):
            chosen = {c for i, c in enumerate(categories) if mask >> i & 1}
            for state, amr in TestHundredPointScale.AMR_BY_STATE.items():
                risk = assess_risk({c: 1 for c in chosen}, amr)
                assert 0.0 <= risk.risk_score <= 100.0
                assert risk.risk_level == self._old_band(self._old_total(chosen, state)), \
                    (sorted(chosen), state)
                checked += 1
        assert checked == (1 << 14) * 5
