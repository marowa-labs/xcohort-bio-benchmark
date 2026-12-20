"""MLP fits used by the benchmark must converge without ConvergenceWarning."""

import warnings

import numpy as np
from sklearn.exceptions import ConvergenceWarning

from xcohort.data.synthetic import make_fixture
from xcohort.models.zoo import make_model
from xcohort.preprocess.features import build_features, fit_feature_genes
from xcohort.preprocess.transforms import LeakageSafeTransformer


def _fixture_train_features(feature_set: str):
    dataset = make_fixture(seed=11)
    held = dataset.cohorts[-1]
    train_ids = dataset.obs.index[dataset.obs["cohort"] != held]
    train_expr = dataset.expression.loc[train_ids]
    train_obs = dataset.obs.loc[train_ids]
    transformer = LeakageSafeTransformer("log2", "zscore", min_gene_mean=0.0)
    transformer.fit(train_expr, train_obs)
    train_t = transformer.transform(train_expr, train_obs)
    genes = fit_feature_genes(train_t, feature_set, n_hvg=20)
    features, _ = build_features(train_t, feature_set, train_t.index, 20, selected_genes=genes)
    return features, train_obs["label"].to_numpy()


def test_mlp_converges_on_fixture_feature_sets():
    model = make_model("mlp", seed=11)
    classifier = model.named_steps["clf"]
    assert classifier.solver == "lbfgs"
    assert classifier.max_iter >= 5000

    for feature_set in ("hvg", "immune", "ssgsea"):
        features, labels = _fixture_train_features(feature_set)
        assert np.isfinite(features.to_numpy()).all()
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            model = make_model("mlp", seed=11)
            model.fit(features, labels)
        convergence = [item for item in caught if issubclass(item.category, ConvergenceWarning)]
        assert convergence == [], f"{feature_set}: {[str(item.message) for item in convergence]}"
        fitted = model.named_steps["clf"]
        assert fitted.n_iter_ < fitted.max_iter
