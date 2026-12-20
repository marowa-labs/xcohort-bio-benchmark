import numpy as np

from xcohort.data.schema import CohortDataset
from xcohort.data.synthetic import make_fixture, make_synthetic_cohorts
from xcohort.eval.metrics import metric_bundle, safe_auroc
from xcohort.eval.uncertainty import bootstrap_auroc_ci, permutation_pvalue
from xcohort.preprocess.features import ssgsea_scores


def test_fixture_is_deterministic_and_labelled_fixture():
    a = make_fixture(seed=11)
    b = make_fixture(seed=11)
    assert a.source_kind == "fixture"
    assert a.expression.equals(b.expression)
    assert set(a.obs["label"].unique()) == {0, 1}
    assert a.obs["patient_id"].is_unique


def test_synthetic_is_not_marked_real():
    dataset = make_synthetic_cohorts(seed=7, n_per_cohort=8, n_background=10)
    assert dataset.source_kind == "synthetic"
    assert "Not derived from patient" in dataset.provenance["note"]


def test_auroc_and_bootstrap_shapes():
    y = np.array([0, 0, 1, 1, 0, 1])
    s = np.array([0.1, 0.2, 0.8, 0.7, 0.3, 0.9])
    assert safe_auroc(y, s) == 1.0
    bundle = metric_bundle(y, s)
    assert bundle["brier"] < 0.2
    ci = bootstrap_auroc_ci(y, s, replicates=40, seed=1)
    assert ci["auroc_ci_low"] <= ci["auroc_ci_high"]
    perm = permutation_pvalue(y, s, replicates=40, seed=1)
    assert 0 < perm["permutation_p"] <= 1


def test_ssgsea_returns_pathway_columns():
    dataset = make_fixture(seed=11)
    scores = ssgsea_scores(np.log2(dataset.expression + 1))
    assert scores.shape[0] == dataset.expression.shape[0]
    assert scores.shape[1] >= 3


def test_dataset_rejects_label_mismatch():
    dataset = make_fixture(seed=11)
    bad = dataset.obs.copy()
    bad.loc[bad.index[0], "label"] = 2
    try:
        CohortDataset(dataset.expression, bad, dataset.abundance_unit, "fixture")
    except ValueError:
        return
    raise AssertionError("expected ValueError")
