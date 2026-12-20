import pandas as pd

from xcohort.data.schema import CohortDataset
from xcohort.data.synthetic import make_fixture
from xcohort.validation.harness import run_loco


def test_loco_gene_universe_ignores_held_out_only_genes():
    dataset = make_fixture(seed=11)
    held = dataset.cohorts[-1]
    expression = dataset.expression.copy()
    expression["HELDOUT_ONLY"] = 0.0
    expression.loc[dataset.obs["cohort"] == held, "HELDOUT_ONLY"] = 50.0
    # Remove the gene from training cohorts so it is observed only in the held-out cohort.
    expression.loc[dataset.obs["cohort"] != held, "HELDOUT_ONLY"] = pd.NA
    altered = CohortDataset(
        expression=expression,
        obs=dataset.obs,
        abundance_unit=dataset.abundance_unit,
        source_kind="fixture",
    )
    result = run_loco(
        altered,
        normalization="log2",
        batch_method="none",
        feature_set="hvg",
        model_name="elasticnet",
        n_hvg=15,
        min_gene_mean=0.0,
        seed=11,
    )
    assert "HELDOUT_ONLY" not in result.selected_genes[held]
