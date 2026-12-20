"""Bootstrap confidence intervals and permutation tests."""

from __future__ import annotations

import numpy as np

from xcohort.eval.metrics import safe_auroc


def bootstrap_auroc_ci(
    y_true,
    y_score,
    replicates: int,
    seed: int,
    alpha: float = 0.05,
) -> dict[str, float]:
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    rng = np.random.default_rng(seed)
    stats = []
    n = len(y_true)
    for _ in range(replicates):
        idx = rng.integers(0, n, size=n)
        if len(np.unique(y_true[idx])) < 2:
            continue
        stats.append(safe_auroc(y_true[idx], y_score[idx]))
    if not stats:
        return {"auroc_ci_low": float("nan"), "auroc_ci_high": float("nan"), "bootstrap_n": 0}
    low, high = np.quantile(stats, [alpha / 2, 1 - alpha / 2])
    return {
        "auroc_ci_low": float(low),
        "auroc_ci_high": float(high),
        "bootstrap_n": int(len(stats)),
    }


def permutation_pvalue(y_true, y_score, replicates: int, seed: int) -> dict[str, float]:
    """One-sided p-value for AUROC under label permutation, predictions frozen."""
    y_true = np.asarray(y_true)
    y_score = np.asarray(y_score)
    observed = safe_auroc(y_true, y_score)
    rng = np.random.default_rng(seed)
    exceed = 0
    valid = 0
    for _ in range(replicates):
        shuffled = rng.permutation(y_true)
        if len(np.unique(shuffled)) < 2:
            continue
        valid += 1
        if safe_auroc(shuffled, y_score) >= observed:
            exceed += 1
    p = (exceed + 1) / (valid + 1) if valid else float("nan")
    return {"auroc": observed, "permutation_p": float(p), "permutation_n": int(valid)}
