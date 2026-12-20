"""Fold-fitted abundance transforms.

Every statistic that depends on more than one sample is estimated in ``fit``
and reused in ``transform``. Test samples never update those statistics.
Within-sample operations (library-size scaling already applied, log, rank)
do not use other samples.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd


@dataclass
class TransformState:
    normalization: str
    batch_method: str
    genes: list[str]
    gene_mean: np.ndarray | None = None
    gene_sd: np.ndarray | None = None
    quantile_reference: np.ndarray | None = None
    train_cohorts: list[str] = field(default_factory=list)
    cohort_mean: dict[str, np.ndarray] = field(default_factory=dict)
    cohort_sd: dict[str, np.ndarray] = field(default_factory=dict)
    grand_mean: np.ndarray | None = None
    grand_sd: np.ndarray | None = None
    fitted_on_samples: tuple[str, ...] = ()


class LeakageSafeTransformer:
    """Fit normalisation, gene filters, scaling, and batch adjustment on training samples."""

    def __init__(
        self,
        normalization: str = "log2",
        batch_method: str = "none",
        min_gene_mean: float = 0.1,
    ) -> None:
        if normalization not in {"log2", "rank", "quantile"}:
            raise ValueError(f"unknown normalization: {normalization}")
        if batch_method not in {"none", "zscore", "combat_inductive", "combat_transductive"}:
            raise ValueError(f"unknown batch_method: {batch_method}")
        self.normalization = normalization
        self.batch_method = batch_method
        self.min_gene_mean = min_gene_mean
        self.state: TransformState | None = None

    def fit(self, expression: pd.DataFrame, obs: pd.DataFrame) -> "LeakageSafeTransformer":
        aligned = expression.copy()
        means = aligned.mean(axis=0)
        keep = means[means >= self.min_gene_mean].index.tolist()
        if len(keep) < 5:
            keep = list(aligned.columns)
        train = aligned.loc[:, keep]
        transformed = self._normalize_fit(train)
        state = TransformState(
            normalization=self.normalization,
            batch_method=self.batch_method,
            genes=keep,
            fitted_on_samples=tuple(map(str, train.index)),
            train_cohorts=sorted(obs.loc[train.index, "cohort"].unique()),
        )
        adjusted = self._batch_fit(transformed, obs.loc[train.index], state)
        if self.batch_method == "zscore":
            state.gene_mean = adjusted.mean(axis=0).to_numpy(copy=True)
            sd = adjusted.std(axis=0, ddof=0).to_numpy(copy=True)
            sd[sd < 1e-8] = 1.0
            state.gene_sd = sd
        self.state = state
        return self

    def transform(
        self,
        expression: pd.DataFrame,
        obs: pd.DataFrame,
        *,
        allow_transductive: bool = False,
    ) -> pd.DataFrame:
        if self.state is None:
            raise RuntimeError("transformer has not been fit")
        missing = [g for g in self.state.genes if g not in expression.columns]
        frame = expression.reindex(columns=self.state.genes)
        if missing:
            frame.loc[:, missing] = 0.0
        normalized = self._normalize_apply(frame)
        return self._batch_apply(normalized, obs.loc[frame.index], allow_transductive=allow_transductive)

    def fit_transform(self, expression: pd.DataFrame, obs: pd.DataFrame) -> pd.DataFrame:
        self.fit(expression, obs)
        return self.transform(expression, obs, allow_transductive=True)

    def _normalize_fit(self, expression: pd.DataFrame) -> pd.DataFrame:
        if self.normalization == "log2":
            return np.log2(expression + 1.0)
        if self.normalization == "rank":
            return _rank_percentile(expression)
        # Quantile reference is the mean of sorted training sample profiles.
        values = np.sort(expression.to_numpy(dtype=float), axis=1)
        self._pending_quantile = values.mean(axis=0)
        return _quantile_apply(expression, self._pending_quantile)

    def _normalize_apply(self, expression: pd.DataFrame) -> pd.DataFrame:
        if self.normalization == "log2":
            return np.log2(expression + 1.0)
        if self.normalization == "rank":
            return _rank_percentile(expression)
        if self.state is None or self.state.quantile_reference is None:
            # During fit, reference is stored just before state exists.
            reference = getattr(self, "_pending_quantile")
        else:
            reference = self.state.quantile_reference
        return _quantile_apply(expression, reference)

    def fit_quantile_reference(self) -> None:
        if self.state is not None and self.normalization == "quantile":
            self.state.quantile_reference = np.asarray(self._pending_quantile, dtype=float)

    def _batch_fit(self, transformed: pd.DataFrame, obs: pd.DataFrame, state: TransformState) -> pd.DataFrame:
        if self.normalization == "quantile":
            state.quantile_reference = np.asarray(self._pending_quantile, dtype=float)
        if self.batch_method in {"none", "zscore"}:
            return transformed
        values = transformed.to_numpy(dtype=float)
        grand_mean = np.array(values.mean(axis=0), dtype=float, copy=True)
        grand_sd = np.array(values.std(axis=0, ddof=0), dtype=float, copy=True)
        grand_sd[grand_sd < 1e-8] = 1.0
        state.grand_mean = grand_mean
        state.grand_sd = grand_sd
        adjusted = transformed.copy()
        for cohort, idx in obs.groupby("cohort").groups.items():
            block = transformed.loc[idx]
            mean = block.mean(axis=0).to_numpy(copy=True)
            sd = block.std(axis=0, ddof=0).to_numpy(copy=True)
            sd[sd < 1e-8] = 1.0
            state.cohort_mean[str(cohort)] = mean
            state.cohort_sd[str(cohort)] = sd
            adjusted.loc[idx] = (block.to_numpy() - mean) / sd * grand_sd + grand_mean
        return adjusted

    def _batch_apply(
        self,
        transformed: pd.DataFrame,
        obs: pd.DataFrame,
        *,
        allow_transductive: bool,
    ) -> pd.DataFrame:
        assert self.state is not None
        if self.batch_method == "none":
            return transformed
        if self.batch_method == "zscore":
            mean = self.state.gene_mean
            sd = self.state.gene_sd
            assert mean is not None and sd is not None
            return (transformed - mean) / sd
        adjusted = transformed.copy()
        grand_mean = self.state.grand_mean
        grand_sd = self.state.grand_sd
        assert grand_mean is not None and grand_sd is not None
        for cohort, idx in obs.groupby("cohort").groups.items():
            cohort = str(cohort)
            block = transformed.loc[idx]
            if cohort in self.state.cohort_mean:
                mean = self.state.cohort_mean[cohort]
                sd = self.state.cohort_sd[cohort]
            elif self.batch_method == "combat_transductive" or allow_transductive:
                # Unsupervised alignment of an unseen cohort. Uses test expression
                # moments, never labels. Disabled for strict inductive LOCO.
                mean = block.mean(axis=0).to_numpy(copy=True)
                sd = block.std(axis=0, ddof=0).to_numpy(copy=True)
                sd[sd < 1e-8] = 1.0
            else:
                # Inductive: unseen cohort is not recentered using its own moments.
                continue
            adjusted.loc[idx] = (block.to_numpy() - mean) / sd * grand_sd + grand_mean
        return adjusted


def _rank_percentile(expression: pd.DataFrame) -> pd.DataFrame:
    ranks = expression.rank(axis=1, method="average")
    return ranks.div(expression.shape[1])


def _quantile_apply(expression: pd.DataFrame, reference: np.ndarray) -> pd.DataFrame:
    values = expression.to_numpy(dtype=float)
    order = np.argsort(values, axis=1)
    ranked = np.empty_like(values)
    ref = np.asarray(reference, dtype=float)
    if ref.shape[0] != values.shape[1]:
        # Reference length follows the training gene set; columns are already aligned.
        raise ValueError("quantile reference length does not match gene dimension")
    for i in range(values.shape[0]):
        ranked[i, order[i]] = ref
    return pd.DataFrame(ranked, index=expression.index, columns=expression.columns)
