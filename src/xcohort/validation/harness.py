"""Naive leaked cross-validation versus leave-one-cohort-out validation."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedGroupKFold

from xcohort.data.schema import CohortDataset
from xcohort.eval.metrics import metric_bundle
from xcohort.models.zoo import feature_importance, make_model, positive_proba
from xcohort.preprocess.features import build_features, fit_feature_genes
from xcohort.preprocess.transforms import LeakageSafeTransformer


@dataclass
class ProtocolResult:
    protocol: str
    predictions: pd.DataFrame
    metrics: dict
    fold_importance: dict[str, dict[str, float]]
    selected_genes: dict[str, list[str]]


def _fit_predict(model_name: str, seed: int, x_train, y_train, x_test):
    model = make_model(model_name, seed)
    model.fit(x_train, y_train)
    scores = positive_proba(model, x_test)
    importance = feature_importance(model, list(x_train.columns))
    return scores, importance


def run_naive_cv(
    dataset: CohortDataset,
    *,
    normalization: str,
    batch_method: str,
    feature_set: str,
    model_name: str,
    n_hvg: int,
    min_gene_mean: float,
    n_folds: int,
    seed: int,
) -> ProtocolResult:
    """Random patient-stratified CV after preprocessing fit on all samples.

    Gene filtering, quantile references, scaling, batch moments, and highly
    variable gene selection all see the held-out folds. That is the leakage
    condition this benchmark is designed to quantify.
    """
    # Naive protocol: gene availability is decided on the pooled matrix.
    pooled = dataset.expression.loc[:, dataset.expression.notna().all(axis=0)]
    transformer = LeakageSafeTransformer(normalization, batch_method, min_gene_mean)
    transformed = transformer.fit_transform(pooled, dataset.obs)
    genes = fit_feature_genes(transformed, feature_set, n_hvg)
    features, genes = build_features(
        transformed, feature_set, transformed.index, n_hvg, selected_genes=genes
    )
    y = dataset.obs["label"].to_numpy()
    groups = dataset.obs["patient_id"].to_numpy()
    splitter = StratifiedGroupKFold(n_splits=n_folds, shuffle=True, random_state=seed)
    records = []
    importance_acc: dict[str, list[float]] = {g: [] for g in features.columns}
    for fold, (train_idx, test_idx) in enumerate(splitter.split(features, y, groups)):
        scores, importance = _fit_predict(
            model_name,
            seed + fold,
            features.iloc[train_idx],
            y[train_idx],
            features.iloc[test_idx],
        )
        for local, sample_id in enumerate(features.index[test_idx]):
            records.append(
                {
                    "sample_id": sample_id,
                    "cohort": dataset.obs.loc[sample_id, "cohort"],
                    "patient_id": dataset.obs.loc[sample_id, "patient_id"],
                    "label": int(y[test_idx][local]),
                    "score": float(scores[local]),
                    "fold": f"naive_{fold}",
                    "protocol": "naive_cv",
                }
            )
        for gene, weight in importance.items():
            importance_acc[gene].append(weight)
    predictions = pd.DataFrame(records)
    metrics = metric_bundle(predictions["label"], predictions["score"])
    mean_importance = {g: float(np.mean(v)) if v else 0.0 for g, v in importance_acc.items()}
    return ProtocolResult(
        protocol="naive_cv",
        predictions=predictions,
        metrics=metrics,
        fold_importance={"naive_mean": mean_importance},
        selected_genes={"global": genes},
    )


def run_loco(
    dataset: CohortDataset,
    *,
    normalization: str,
    batch_method: str,
    feature_set: str,
    model_name: str,
    n_hvg: int,
    min_gene_mean: float,
    seed: int,
) -> ProtocolResult:
    """Leave-one-cohort-out evaluation with training-only preprocessing."""
    records = []
    fold_importance: dict[str, dict[str, float]] = {}
    selected: dict[str, list[str]] = {}
    for fold_i, held_out in enumerate(dataset.cohorts):
        train_ids = dataset.obs.index[dataset.obs["cohort"] != held_out]
        test_ids = dataset.obs.index[dataset.obs["cohort"] == held_out]
        train_expr = dataset.expression.loc[train_ids]
        train_obs = dataset.obs.loc[train_ids]
        # Gene universe is the intersection of training cohorts only.
        # Gene availability is decided from training cohorts only. A gene missing
        # from the held-out cohort is filled with zero after that training-only choice.
        train_genes = train_expr.columns[train_expr.notna().all(axis=0)].tolist()
        transformer = LeakageSafeTransformer(normalization, batch_method, min_gene_mean)
        transformer.fit(train_expr.loc[:, train_genes], train_obs)
        train_t = transformer.transform(train_expr.loc[:, train_genes], train_obs)
        test_block = dataset.expression.loc[test_ids, train_genes].fillna(0.0)
        test_t = transformer.transform(
            test_block,
            dataset.obs.loc[test_ids],
            allow_transductive=False,
        )
        genes = fit_feature_genes(train_t, feature_set, n_hvg)
        train_x, genes = build_features(train_t, feature_set, train_t.index, n_hvg, selected_genes=genes)
        test_x, _ = build_features(test_t, feature_set, train_t.index, n_hvg, selected_genes=genes)
        y_train = train_obs["label"].to_numpy()
        scores, importance = _fit_predict(
            model_name,
            seed + fold_i,
            train_x,
            y_train,
            test_x,
        )
        fold_importance[held_out] = importance
        selected[held_out] = genes
        for sample_id, score in zip(test_ids, scores):
            records.append(
                {
                    "sample_id": sample_id,
                    "cohort": held_out,
                    "patient_id": dataset.obs.loc[sample_id, "patient_id"],
                    "label": int(dataset.obs.loc[sample_id, "label"]),
                    "score": float(score),
                    "fold": held_out,
                    "protocol": "loco",
                }
            )
    predictions = pd.DataFrame(records)
    metrics = metric_bundle(predictions["label"], predictions["score"])
    per_cohort = []
    for cohort, frame in predictions.groupby("cohort"):
        cohort_metrics = metric_bundle(frame["label"], frame["score"])
        cohort_metrics["cohort"] = cohort
        per_cohort.append(cohort_metrics)
    metrics["per_cohort"] = per_cohort
    return ProtocolResult(
        protocol="loco",
        predictions=predictions,
        metrics=metrics,
        fold_importance=fold_importance,
        selected_genes=selected,
    )


def leakage_audit(dataset: CohortDataset, seed: int = 0) -> dict:
    """Show that held-out values affect naive global fits and not LOCO fits."""
    train_cohort = dataset.cohorts[0]
    test_ids = dataset.obs.index[dataset.obs["cohort"] != train_cohort]
    train_ids = dataset.obs.index[dataset.obs["cohort"] == train_cohort]
    # Use the complement of the first cohort as "train" and the first as held out,
    # matching LOCO. For the audit, mutate the held-out cohort.
    held = dataset.cohorts[-1]
    train_ids = dataset.obs.index[dataset.obs["cohort"] != held]
    test_ids = dataset.obs.index[dataset.obs["cohort"] == held]

    train_expr = dataset.expression.loc[train_ids].fillna(0.0)
    base = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    base.fit(train_expr, dataset.obs.loc[train_ids])
    train_before = base.transform(train_expr, dataset.obs.loc[train_ids])

    mutated = dataset.expression.copy()
    mutated.loc[test_ids] = mutated.loc[test_ids].fillna(0.0) * 7.0 + 3.0
    after = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    after.fit(mutated.loc[train_ids].fillna(0.0), dataset.obs.loc[train_ids])
    train_after = after.transform(mutated.loc[train_ids].fillna(0.0), dataset.obs.loc[train_ids])
    loco_train_unchanged = bool(np.allclose(train_before.to_numpy(), train_after.to_numpy()))
    loco_state_unchanged = bool(
        np.allclose(base.state.gene_mean, after.state.gene_mean)
        and np.allclose(base.state.quantile_reference, after.state.quantile_reference)
    )

    naive_before = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    naive_before.fit(dataset.expression.fillna(0.0), dataset.obs)
    naive_after = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    naive_after.fit(mutated.fillna(0.0), dataset.obs)
    naive_state_changed = not bool(
        np.allclose(naive_before.state.gene_mean, naive_after.state.gene_mean)
        and np.allclose(naive_before.state.quantile_reference, naive_after.state.quantile_reference)
    )
    return {
        "held_out_cohort": held,
        "loco_train_transform_unchanged": loco_train_unchanged,
        "loco_fitted_state_unchanged": loco_state_unchanged,
        "naive_global_fit_changed_when_test_mutated": naive_state_changed,
        "seed": seed,
    }
