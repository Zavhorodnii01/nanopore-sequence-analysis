"""
Virulence-factor classifiers on ESM embeddings, following pLM4VF (Liu et al. 2025).

pLM4VF stacking design (paper, Methods):
  Gram-positive: KNN + SVM + RF            -> logistic regression meta-model
  Gram-negative: KNN + SVM + RF + XGBoost + LightGBM + CatBoost -> SVM meta-model

Differences from the paper, on purpose:
- The Z-score scaler is fitted on the training set only, inside the pipeline. The published
  notebook fits it on the batch being predicted, which makes a protein's score depend on
  the other proteins in the batch.
- Fixed hyperparameters instead of the paper's grid search (no meta-model settings are
  reported). This is a re-trained model in the style of pLM4VF, not the published one.

A plain logistic regression is kept as a baseline: if stacking does not beat it, the
extra complexity is not justified.
"""

from __future__ import annotations

import numpy as np

RANDOM_STATE = 42


def plm4vf_label(record_id: str) -> int:
    """pLM4VF headers: ``0|0|tr|...`` = non-VF (PBVF/UniProt), anything else = VF (Victors)."""
    return 0 if record_id.startswith("0|0|") else 1


def _base_estimators(gram: str) -> list:
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.neighbors import KNeighborsClassifier
    from sklearn.svm import SVC

    estimators = [
        ("knn", KNeighborsClassifier(n_neighbors=15, weights="distance")),
        ("svm", SVC(C=4.0, gamma="scale", probability=True, random_state=RANDOM_STATE)),
        ("rf", RandomForestClassifier(n_estimators=500, n_jobs=-1, random_state=RANDOM_STATE)),
    ]
    if gram == "negative":
        from catboost import CatBoostClassifier
        from lightgbm import LGBMClassifier
        from xgboost import XGBClassifier

        estimators += [
            ("xgb", XGBClassifier(n_estimators=400, learning_rate=0.05, max_depth=6,
                                  subsample=0.8, colsample_bytree=0.5, n_jobs=-1,
                                  random_state=RANDOM_STATE)),
            ("lgbm", LGBMClassifier(n_estimators=400, learning_rate=0.05, num_leaves=31,
                                    colsample_bytree=0.5, verbose=-1, random_state=RANDOM_STATE)),
            ("cat", CatBoostClassifier(iterations=500, learning_rate=0.05, depth=6, verbose=0,
                                       random_seed=RANDOM_STATE, thread_count=-1)),
        ]
    return estimators


def build_model(kind: str, gram: str, balanced: bool = False):
    """
    ``kind`` is "logreg" (baseline) or "stacking" (pLM4VF design for ``gram``).
    ``balanced=True`` reweights the classes (logreg only), for training sets with many more
    negatives than positives, e.g. after adding whole non-pathogen proteomes.
    """
    from sklearn.ensemble import StackingClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.svm import SVC

    if gram not in ("positive", "negative"):
        raise ValueError(f"gram must be 'positive' or 'negative', got {gram!r}")
    if kind == "logreg":
        return make_pipeline(StandardScaler(), LogisticRegression(
            C=0.05, max_iter=5000, class_weight="balanced" if balanced else None))
    if kind != "stacking":
        raise ValueError(f"unknown model kind {kind!r}")
    if balanced:
        raise ValueError("balanced=True is only implemented for logreg")
    meta = (LogisticRegression(max_iter=5000) if gram == "positive"
            else SVC(probability=True, random_state=RANDOM_STATE))
    stack = StackingClassifier(estimators=_base_estimators(gram), final_estimator=meta,
                               cv=5, stack_method="predict_proba", n_jobs=1)
    return make_pipeline(StandardScaler(), stack)


def evaluate(y_true: np.ndarray, p_vf: np.ndarray, threshold: float = 0.5) -> dict:
    """Metrics at a FIXED threshold (not tuned on the test set)."""
    from sklearn.metrics import accuracy_score, matthews_corrcoef, roc_auc_score

    y_pred = (p_vf >= threshold).astype(int)
    tp = int(((y_pred == 1) & (y_true == 1)).sum())
    tn = int(((y_pred == 0) & (y_true == 0)).sum())
    fp = int(((y_pred == 1) & (y_true == 0)).sum())
    fn = int(((y_pred == 0) & (y_true == 1)).sum())
    return {
        "acc": round(accuracy_score(y_true, y_pred), 3),
        "auc": round(roc_auc_score(y_true, p_vf), 3),
        "mcc": round(matthews_corrcoef(y_true, y_pred), 3),
        "sn": round(tp / (tp + fn), 3) if tp + fn else None,
        "sp": round(tn / (tn + fp), 3) if tn + fp else None,
        "tp": tp, "tn": tn, "fp": fp, "fn": fn,
    }
