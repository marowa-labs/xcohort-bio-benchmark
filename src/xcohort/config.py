"""YAML configuration loading and validation."""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml


@dataclass
class BenchmarkConfig:
    name: str
    seed: int
    data_source: str
    outdir: Path
    raw_dir: Path
    cohorts: list[str]
    n_hvg: int
    min_gene_mean: float
    naive_folds: int
    bootstrap_replicates: int
    permutation_replicates: int
    primary_permutation_replicates: int
    stability_top_k: int
    normalizations: list[str]
    batch_methods: list[str]
    feature_sets: list[str]
    models: list[str]
    primary: dict[str, str]
    label_rule: str
    notes: str = ""
    extra: dict[str, Any] = field(default_factory=dict)

    @property
    def source_kind(self) -> str:
        if self.data_source in {"real", "geo"}:
            return "real"
        if self.data_source == "synthetic":
            return "synthetic"
        if self.data_source == "fixture":
            return "fixture"
        if self.data_source in {"custom", "custom_csv"}:
            return "custom"
        raise ValueError(f"Unknown data_source: {self.data_source}")


def load_config(path: str | Path) -> BenchmarkConfig:
    path = Path(path)
    with path.open() as handle:
        raw = yaml.safe_load(handle)
    required = [
        "name",
        "seed",
        "data_source",
        "outdir",
        "normalizations",
        "batch_methods",
        "feature_sets",
        "models",
        "primary",
    ]
    missing = [key for key in required if key not in raw]
    if missing:
        raise ValueError(f"Config {path} is missing keys: {missing}")
    return BenchmarkConfig(
        name=str(raw["name"]),
        seed=int(raw["seed"]),
        data_source=str(raw["data_source"]),
        outdir=Path(raw["outdir"]),
        raw_dir=Path(raw.get("raw_dir", "data/raw")),
        cohorts=list(raw.get("cohorts", [])),
        n_hvg=int(raw.get("n_hvg", 300)),
        min_gene_mean=float(raw.get("min_gene_mean", 0.1)),
        naive_folds=int(raw.get("naive_folds", 5)),
        bootstrap_replicates=int(raw.get("bootstrap_replicates", 1000)),
        permutation_replicates=int(raw.get("permutation_replicates", 200)),
        primary_permutation_replicates=int(raw.get("primary_permutation_replicates", 100)),
        stability_top_k=int(raw.get("stability_top_k", 20)),
        normalizations=list(raw["normalizations"]),
        batch_methods=list(raw["batch_methods"]),
        feature_sets=list(raw["feature_sets"]),
        models=list(raw["models"]),
        primary=dict(raw["primary"]),
        label_rule=str(raw.get("label_rule", "study_native")),
        notes=str(raw.get("notes", "")),
        extra={k: v for k, v in raw.items() if k not in {
            "name", "seed", "data_source", "outdir", "raw_dir", "cohorts", "n_hvg",
            "min_gene_mean", "naive_folds", "bootstrap_replicates", "permutation_replicates",
            "primary_permutation_replicates", "stability_top_k", "normalizations",
            "batch_methods", "feature_sets", "models", "primary", "label_rule", "notes",
        }},
    )
