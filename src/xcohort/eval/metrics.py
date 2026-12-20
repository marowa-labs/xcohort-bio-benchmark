"""Discrimination and calibration metrics."""

from __future__ import annotations

import numpy as np
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score


def safe_auroc(y_true, y_score) -> float:
    y_true = np.asarray(y_true)
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(roc_auc_score(y_true, y_score))


def safe_prauc(y_true, y_score) -> float:
    y_true = np.asarray(y_true)
    if len(np.unique(y_true)) < 2:
        return float("nan")
    return float(average_precision_score(y_true, y_score))


def brier(y_true, y_score) -> float:
    return float(brier_score_loss(y_true, y_score))


def metric_bundle(y_true, y_score) -> dict[str, float]:
    return {
        "auroc": safe_auroc(y_true, y_score),
        "pr_auc": safe_prauc(y_true, y_score),
        "brier": brier(y_true, y_score),
        "n": int(len(y_true)),
        "prevalence": float(np.mean(y_true)),
    }


def within_cohort_auroc(predictions) -> list[dict]:
    """AUROC computed inside each cohort, where score shifts cannot reorder patients."""
    rows = []
    for cohort, frame in predictions.groupby("cohort"):
        rows.append(
            {
                "cohort": cohort,
                "auroc": safe_auroc(frame["label"], frame["score"]),
                "n": int(len(frame)),
                "prevalence": float(frame["label"].mean()),
            }
        )
    return rows


def mean_within_cohort_auroc(predictions) -> float:
    values = [row["auroc"] for row in within_cohort_auroc(predictions)]
    finite = [v for v in values if v == v]
    if not finite:
        return float("nan")
    return float(sum(finite) / len(finite))


def calibration_curve_table(y_true, y_score, n_bins: int = 8):
    y_true = np.asarray(y_true, dtype=float)
    y_score = np.asarray(y_score, dtype=float)
    bins = np.linspace(0.0, 1.0, n_bins + 1)
    rows = []
    for i in range(n_bins):
        if i == n_bins - 1:
            mask = (y_score >= bins[i]) & (y_score <= bins[i + 1])
        else:
            mask = (y_score >= bins[i]) & (y_score < bins[i + 1])
        if not np.any(mask):
            continue
        rows.append(
            {
                "bin_left": float(bins[i]),
                "bin_right": float(bins[i + 1]),
                "mean_predicted": float(y_score[mask].mean()),
                "fraction_positive": float(y_true[mask].mean()),
                "n": int(mask.sum()),
            }
        )
    return rows
