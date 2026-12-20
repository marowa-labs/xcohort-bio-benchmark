"""Cross-cohort feature-importance stability."""

from __future__ import annotations

import itertools

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def topk_jaccard(left: dict[str, float], right: dict[str, float], k: int) -> float:
    a = set(_topk(left, k))
    b = set(_topk(right, k))
    if not a and not b:
        return float("nan")
    return len(a & b) / len(a | b)


def _topk(weights: dict[str, float], k: int) -> list[str]:
    ranked = sorted(weights, key=lambda name: abs(weights[name]), reverse=True)
    return ranked[:k]


def stability_table(fold_importance: dict[str, dict[str, float]], k: int) -> pd.DataFrame:
    rows = []
    folds = sorted(fold_importance)
    for left, right in itertools.combinations(folds, 2):
        shared = sorted(set(fold_importance[left]) & set(fold_importance[right]))
        if len(shared) >= 3:
            rho = spearmanr(
                [fold_importance[left][g] for g in shared],
                [fold_importance[right][g] for g in shared],
            ).statistic
        else:
            rho = float("nan")
        rows.append(
            {
                "fold_a": left,
                "fold_b": right,
                "jaccard_topk": topk_jaccard(fold_importance[left], fold_importance[right], k),
                "spearman": float(rho) if rho is not None else float("nan"),
                "n_shared": len(shared),
                "top_k": k,
            }
        )
    return pd.DataFrame(rows)


def mean_stability(table: pd.DataFrame) -> dict[str, float]:
    if table.empty:
        return {"mean_jaccard_topk": float("nan"), "mean_spearman": float("nan")}
    return {
        "mean_jaccard_topk": float(np.nanmean(table["jaccard_topk"])),
        "mean_spearman": float(np.nanmean(table["spearman"])),
    }
