"""Automated leakage tests.

These tests prove that held-out cohort values do not affect training-fold
transforms or highly variable gene selection, and that the naive global fit
does change when held-out values change.
"""

import numpy as np

from xcohort.data.synthetic import make_fixture
from xcohort.preprocess.features import select_hvg
from xcohort.preprocess.transforms import LeakageSafeTransformer
from xcohort.validation.harness import leakage_audit


def _split():
    dataset = make_fixture(seed=11)
    held = dataset.cohorts[-1]
    train_ids = dataset.obs.index[dataset.obs["cohort"] != held]
    test_ids = dataset.obs.index[dataset.obs["cohort"] == held]
    return dataset, train_ids, test_ids


def test_loco_transform_ignores_held_out_values():
    dataset, train_ids, test_ids = _split()
    transformer = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    transformer.fit(dataset.expression.loc[train_ids], dataset.obs.loc[train_ids])
    before = transformer.transform(dataset.expression.loc[train_ids], dataset.obs.loc[train_ids])
    state_mean = transformer.state.gene_mean.copy()
    state_ref = transformer.state.quantile_reference.copy()

    mutated = dataset.expression.copy()
    mutated.loc[test_ids] = mutated.loc[test_ids] * 11.0 + 5.0
    transformer_mut = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    transformer_mut.fit(mutated.loc[train_ids], dataset.obs.loc[train_ids])
    after = transformer_mut.transform(mutated.loc[train_ids], dataset.obs.loc[train_ids])

    assert np.allclose(before.to_numpy(), after.to_numpy())
    assert np.allclose(state_mean, transformer_mut.state.gene_mean)
    assert np.allclose(state_ref, transformer_mut.state.quantile_reference)
    # The fitted object must refuse to treat the held-out cohort as a training batch.
    assert dataset.obs.loc[test_ids[0], "cohort"] not in transformer.state.train_cohorts


def test_hvg_selection_ignores_held_out_values():
    dataset, train_ids, test_ids = _split()
    transformer = LeakageSafeTransformer("log2", "none", min_gene_mean=0.0)
    transformer.fit(dataset.expression.loc[train_ids], dataset.obs.loc[train_ids])
    train_t = transformer.transform(dataset.expression.loc[train_ids], dataset.obs.loc[train_ids])
    genes_before = select_hvg(train_t, 12)

    mutated = dataset.expression.copy()
    mutated.loc[test_ids] = 0.0
    transformer.fit(mutated.loc[train_ids], dataset.obs.loc[train_ids])
    train_t_after = transformer.transform(mutated.loc[train_ids], dataset.obs.loc[train_ids])
    genes_after = select_hvg(train_t_after, 12)
    assert genes_before == genes_after


def test_naive_global_fit_changes_when_held_out_values_change():
    dataset, _, test_ids = _split()
    base = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    base.fit(dataset.expression, dataset.obs)
    mutated = dataset.expression.copy()
    mutated.loc[test_ids] = mutated.loc[test_ids] * 11.0 + 5.0
    changed = LeakageSafeTransformer("quantile", "zscore", min_gene_mean=0.0)
    changed.fit(mutated, dataset.obs)
    assert not np.allclose(base.state.gene_mean, changed.state.gene_mean)
    assert not np.allclose(base.state.quantile_reference, changed.state.quantile_reference)


def test_runtime_audit_flags_expected_pattern():
    audit = leakage_audit(make_fixture(seed=11))
    assert audit["loco_train_transform_unchanged"] is True
    assert audit["loco_fitted_state_unchanged"] is True
    assert audit["naive_global_fit_changed_when_test_mutated"] is True


def test_inductive_batch_does_not_use_held_out_moments():
    dataset, train_ids, test_ids = _split()
    transformer = LeakageSafeTransformer("log2", "combat_inductive", min_gene_mean=0.0)
    transformer.fit(dataset.expression.loc[train_ids], dataset.obs.loc[train_ids])
    baseline = dataset.expression.loc[test_ids].copy()
    test_before = transformer.transform(
        baseline,
        dataset.obs.loc[test_ids],
        allow_transductive=False,
    )
    mutated_test = baseline.copy()
    # Changing one held-out sample must not change another held-out sample
    # under the inductive transform, because held-out moments are unused.
    mutated_test.iloc[0] = mutated_test.iloc[0] * 4.0 + 2.0
    test_after = transformer.transform(
        mutated_test,
        dataset.obs.loc[test_ids],
        allow_transductive=False,
    )
    assert np.allclose(test_before.iloc[1:].to_numpy(), test_after.iloc[1:].to_numpy())
    assert not np.allclose(test_before.iloc[0].to_numpy(), test_after.iloc[0].to_numpy())
