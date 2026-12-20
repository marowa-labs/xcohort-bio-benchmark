"""Training-fold feature construction."""

from __future__ import annotations

import pandas as pd

from xcohort.data.signatures import immune_genes, pathway_sets


def select_hvg(train_expression: pd.DataFrame, n_hvg: int) -> list[str]:
    variances = train_expression.var(axis=0, ddof=0).sort_values(ascending=False)
    k = min(n_hvg, train_expression.shape[1])
    return variances.index[:k].tolist()


def select_immune(train_expression: pd.DataFrame) -> list[str]:
    present = [gene for gene in immune_genes() if gene in train_expression.columns]
    if len(present) < 3:
        raise ValueError("fewer than 3 immune-signature genes are present")
    return present


def ssgsea_scores(expression: pd.DataFrame) -> pd.DataFrame:
    """Unweighted single-sample enrichment from within-sample ranks.

    For each pathway, genes are ranked within the sample. The score is the
    difference between the mean rank of pathway genes and the mean rank of
    the complementary genes, scaled by the number of genes. This is a
    rank-based single-sample score in the spirit of ssGSEA; it is not a
    full Kolmogorov-Smirnov running-sum implementation.
    """
    ranks = expression.rank(axis=1, method="average")
    n_genes = expression.shape[1]
    scores = {}
    for name, genes in pathway_sets().items():
        present = [g for g in genes if g in expression.columns]
        if len(present) < 2:
            scores[name] = pd.Series(0.0, index=expression.index)
            continue
        hit = ranks.loc[:, present].mean(axis=1)
        scores[name] = (hit - (n_genes + 1) / 2.0) / n_genes
    return pd.DataFrame(scores, index=expression.index)


def build_features(
    transformed: pd.DataFrame,
    feature_set: str,
    train_index: pd.Index,
    n_hvg: int,
    selected_genes: list[str] | None = None,
) -> tuple[pd.DataFrame, list[str]]:
    if feature_set == "hvg":
        genes = selected_genes or select_hvg(transformed.loc[train_index], n_hvg)
        return transformed.loc[:, genes], genes
    if feature_set == "immune":
        genes = selected_genes or select_immune(transformed.loc[train_index])
        return transformed.loc[:, genes], genes
    if feature_set == "ssgsea":
        scores = ssgsea_scores(transformed)
        return scores, list(scores.columns)
    raise ValueError(f"unknown feature_set: {feature_set}")


def fit_feature_genes(
    transformed_train: pd.DataFrame,
    feature_set: str,
    n_hvg: int,
) -> list[str]:
    if feature_set == "hvg":
        return select_hvg(transformed_train, n_hvg)
    if feature_set == "immune":
        return select_immune(transformed_train)
    if feature_set == "ssgsea":
        return list(pathway_sets())
    raise ValueError(f"unknown feature_set: {feature_set}")
