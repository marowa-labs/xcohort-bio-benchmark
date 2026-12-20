"""Custom local CSV cohorts can be loaded, audited, and benchmarked."""

import json
from pathlib import Path

import pandas as pd
import pytest
import yaml

from xcohort.cli import main
from xcohort.data.custom import load_custom_csv
from xcohort.data.signatures import immune_genes


def _write_custom_csvs(directory: Path) -> tuple[Path, Path]:
    genes = immune_genes()[:6] + ["GENE1", "GENE2", "GENE3"]
    expression_rows = []
    metadata_rows = []
    for cohort_i, cohort in enumerate(["CsvA", "CsvB", "CsvC"]):
        for sample_i in range(8):
            sample_id = f"{cohort}_{sample_i:02d}"
            response = int(sample_i < 4)
            row = {"sample_id": sample_id}
            for gene_i, gene in enumerate(genes):
                row[gene] = 2.0 + cohort_i + 0.3 * gene_i + (4.0 if response and gene_i < 3 else 0.0)
            expression_rows.append(row)
            metadata_rows.append({"sample_id": sample_id, "cohort": cohort, "response": response})
    expression_path = directory / "expression.csv"
    metadata_path = directory / "metadata.csv"
    pd.DataFrame(expression_rows).to_csv(expression_path, index=False)
    pd.DataFrame(metadata_rows).to_csv(metadata_path, index=False)
    return expression_path, metadata_path


def _write_config(directory: Path, expression_path: Path, metadata_path: Path) -> Path:
    config = {
        "name": "custom_csv_test",
        "seed": 3,
        "data_source": "custom_csv",
        "outdir": str(directory / "results"),
        "expression_csv": str(expression_path),
        "metadata_csv": str(metadata_path),
        "abundance_unit": "TPM",
        "n_hvg": 4,
        "min_gene_mean": 0.0,
        "naive_folds": 3,
        "bootstrap_replicates": 10,
        "permutation_replicates": 8,
        "primary_permutation_replicates": 8,
        "stability_top_k": 3,
        "normalizations": ["log2"],
        "batch_methods": ["zscore"],
        "feature_sets": ["immune"],
        "models": ["elasticnet"],
        "primary": {
            "normalization": "log2",
            "batch_method": "zscore",
            "feature_set": "immune",
            "model": "elasticnet",
        },
        "label_rule": "user_supplied",
        "notes": "Synthetic CSV fixture for the custom loader test. Not patient data.",
    }
    path = directory / "custom.yaml"
    path.write_text(yaml.safe_dump(config))
    return path


def test_custom_csv_loader_matches_schema(tmp_path: Path):
    expression_path, metadata_path = _write_custom_csvs(tmp_path)
    dataset = load_custom_csv(expression_path, metadata_path, abundance_unit="TPM")
    assert dataset.source_kind == "custom"
    assert dataset.cohorts == ["CsvA", "CsvB", "CsvC"]
    assert list(dataset.obs.columns[:4])
    assert set(dataset.obs["label"].unique()) == {0, 1}
    assert dataset.expression.index.equals(dataset.obs.index)


def test_custom_csv_cli_benchmark_and_audit(tmp_path: Path, capsys):
    expression_path, metadata_path = _write_custom_csvs(tmp_path)
    config_path = _write_config(tmp_path, expression_path, metadata_path)
    outdir = tmp_path / "results"

    assert main(["audit", "--config", str(config_path)]) == 0
    audit = json.loads(capsys.readouterr().out)
    assert audit["loco_train_transform_unchanged"] is True
    assert audit["loco_fitted_state_unchanged"] is True
    assert audit["naive_global_fit_changed_when_test_mutated"] is True

    assert main(["benchmark", "--config", str(config_path), "--outdir", str(outdir)]) == 0
    summary = json.loads((outdir / "summary.json").read_text())
    assert summary["source_kind"] == "custom"
    assert summary["n_samples"] == 24
    assert (outdir / "metrics.csv").exists()
    assert (outdir / "figures" / "naive_vs_loco_auroc.png").exists()


def test_custom_csv_rejects_mismatched_samples(tmp_path: Path):
    expression_path, metadata_path = _write_custom_csvs(tmp_path)
    metadata = pd.read_csv(metadata_path)
    metadata.loc[0, "sample_id"] = "missing_sample"
    metadata.to_csv(metadata_path, index=False)
    with pytest.raises(ValueError, match="do not match"):
        load_custom_csv(expression_path, metadata_path)


def test_shipped_custom_example_loads():
    root = Path(__file__).resolve().parents[1]
    dataset = load_custom_csv(
        root / "data" / "examples" / "custom_expression.csv",
        root / "data" / "examples" / "custom_metadata.csv",
        abundance_unit="TPM",
    )
    assert dataset.source_kind == "custom"
    assert dataset.obs["cohort"].nunique() >= 2
