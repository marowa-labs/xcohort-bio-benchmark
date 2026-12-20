"""Small, seeded model families used in the ablation matrix."""

from __future__ import annotations

import inspect

from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.neural_network import MLPClassifier
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler


def _elasticnet_logistic(seed: int) -> LogisticRegression:
    params = inspect.signature(LogisticRegression.__init__).parameters
    kwargs = {
        "solver": "saga",
        "l1_ratio": 0.5,
        "max_iter": 4000,
        "class_weight": "balanced",
        "random_state": seed,
    }
    if "penalty" in params:
        kwargs["penalty"] = "elasticnet"
        kwargs["C"] = 0.5
    else:
        # scikit-learn 1.10 replaced C with alpha, where alpha = 1/C.
        kwargs["alpha"] = 2.0
    return LogisticRegression(**kwargs)


def make_model(name: str, seed: int):
    if name == "elasticnet":
        return Pipeline(
            [
                ("scale", StandardScaler()),
                ("clf", _elasticnet_logistic(seed)),
            ]
        )
    if name == "random_forest":
        return RandomForestClassifier(
            n_estimators=200,
            min_samples_leaf=2,
            class_weight="balanced",
            random_state=seed,
            n_jobs=1,
        )
    if name == "hist_gb":
        return HistGradientBoostingClassifier(
            max_depth=3,
            learning_rate=0.08,
            max_iter=120,
            random_state=seed,
        )
    if name == "mlp":
        # Small tabular folds converge with L-BFGS after training-fold scaling.
        # Adam with a few hundred epochs left ConvergenceWarning on these cohorts.
        return Pipeline(
            [
                ("scale", StandardScaler()),
                (
                    "clf",
                    MLPClassifier(
                        hidden_layer_sizes=(32,),
                        activation="relu",
                        solver="lbfgs",
                        alpha=1e-3,
                        max_iter=5000,
                        max_fun=100000,
                        random_state=seed,
                    ),
                ),
            ]
        )
    raise ValueError(f"unknown model: {name}")


def positive_proba(model, features) -> list[float]:
    proba = model.predict_proba(features)
    classes = list(model.classes_)
    if 1 not in classes:
        return [0.0] * len(features)
    return proba[:, classes.index(1)]


def feature_importance(model, feature_names: list[str]) -> dict[str, float]:
    estimator = model
    if hasattr(model, "named_steps"):
        estimator = model.named_steps["clf"]
    if hasattr(estimator, "coef_"):
        weights = estimator.coef_.ravel()
    elif hasattr(estimator, "feature_importances_"):
        weights = estimator.feature_importances_
    else:
        weights = [0.0] * len(feature_names)
    return {name: float(weight) for name, weight in zip(feature_names, weights)}
