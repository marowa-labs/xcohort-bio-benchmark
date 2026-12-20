"""End-to-end benchmark execution."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from xcohort.config import BenchmarkConfig
from xcohort.data.custom import load_custom_csv
from xcohort.data.fetch import load_real_cohorts
from xcohort.data.schema import CohortDataset
from xcohort.data.synthetic import make_fixture, make_synthetic_cohorts
from xcohort.eval.metrics import calibration_curve_table, mean_within_cohort_auroc, within_cohort_auroc
from xcohort.eval.stability import mean_stability, stability_table
from xcohort.eval.uncertainty import bootstrap_auroc_ci, permutation_pvalue
from xcohort.seeds import set_global_seed
from xcohort.validation.harness import leakage_audit, run_loco, run_naive_cv
from xcohort.viz.figures import (
    plot_ablation_heatmap,
    plot_calibration,
    plot_cohort_loco,
    plot_protocol_gap,
    plot_stability,
    plot_within_vs_pooled,
)


def load_dataset(config: BenchmarkConfig) -> CohortDataset:
    if config.data_source == "fixture":
        return make_fixture(seed=config.seed)
    if config.data_source == "synthetic":
        extra = config.extra
        return make_synthetic_cohorts(
            seed=config.seed,
            n_per_cohort=int(extra.get("n_per_cohort", 36)),
            n_background=int(extra.get("n_background", 80)),
        )
    if config.data_source in {"real", "geo"}:
        return load_real_cohorts(config.raw_dir, config.cohorts or None)
    if config.data_source in {"custom", "custom_csv"}:
        extra = config.extra
        if "expression_csv" not in extra or "metadata_csv" not in extra:
            raise ValueError("custom_csv configs need expression_csv and metadata_csv")
        dataset = load_custom_csv(
            extra["expression_csv"],
            extra["metadata_csv"],
            abundance_unit=str(extra.get("abundance_unit", "unspecified")),
        )
        if config.cohorts:
            keep = dataset.obs.index[dataset.obs["cohort"].isin(config.cohorts)]
            missing = sorted(set(config.cohorts) - set(dataset.obs["cohort"]))
            if missing:
                raise ValueError(f"config cohorts not found in metadata: {missing}")
            dataset = dataset.subset_samples(keep)
        return dataset
    raise ValueError(f"unknown data_source: {config.data_source}")


def _config_grid(config: BenchmarkConfig) -> list[dict[str, str]]:
    grid = []
    for normalization in config.normalizations:
        for batch in config.batch_methods:
            for feature_set in config.feature_sets:
                for model in config.models:
                    grid.append(
                        {
                            "normalization": normalization,
                            "batch_method": batch,
                            "feature_set": feature_set,
                            "model": model,
                        }
                    )
    return grid


def _is_primary(spec: dict[str, str], primary: dict[str, str]) -> bool:
    return all(spec[key] == primary[key] for key in ("normalization", "batch_method", "feature_set", "model"))


def run_benchmark(config: BenchmarkConfig) -> dict:
    set_global_seed(config.seed)
    outdir = Path(config.outdir)
    figdir = outdir / "figures"
    outdir.mkdir(parents=True, exist_ok=True)
    figdir.mkdir(parents=True, exist_ok=True)

    dataset = load_dataset(config)
    dataset.summary_table().to_csv(outdir / "cohort_summary.csv", index=False)
    dataset.obs.to_csv(outdir / "sample_metadata.csv")
    audit = leakage_audit(dataset, seed=config.seed)

    metric_rows = []
    prediction_frames = []
    stability_frames = []
    calibration_frames = []
    within_rows = []
    primary_payload = {}

    for spec in _config_grid(config):
        common = dict(
            normalization=spec["normalization"],
            batch_method=spec["batch_method"],
            feature_set=spec["feature_set"],
            model_name=spec["model"],
            n_hvg=config.n_hvg,
            min_gene_mean=config.min_gene_mean,
            seed=config.seed,
        )
        naive = run_naive_cv(dataset, n_folds=config.naive_folds, **common)
        loco = run_loco(dataset, **common)
        primary = _is_primary(spec, config.primary)
        for result in (naive, loco):
            boot = bootstrap_auroc_ci(
                result.predictions["label"],
                result.predictions["score"],
                replicates=config.bootstrap_replicates,
                seed=config.seed,
            )
            perm_replicates = (
                config.primary_permutation_replicates if primary else config.permutation_replicates
            )
            perm = permutation_pvalue(
                result.predictions["label"],
                result.predictions["score"],
                replicates=perm_replicates,
                seed=config.seed + 17,
            )
            row = {
                **spec,
                "protocol": result.protocol,
                "is_primary": primary,
                "source_kind": dataset.source_kind,
                **{k: result.metrics[k] for k in ("auroc", "pr_auc", "brier", "n", "prevalence")},
                **boot,
                "permutation_p_frozen_scores": perm["permutation_p"],
                "mean_within_cohort_auroc": mean_within_cohort_auroc(result.predictions),
            }
            metric_rows.append(row)
            for cohort_row in within_cohort_auroc(result.predictions):
                within_rows.append({**spec, "protocol": result.protocol, "is_primary": primary, **cohort_row})
            prediction_frames.append(result.predictions.assign(**spec, source_kind=dataset.source_kind))
            if primary:
                curve = pd.DataFrame(
                    calibration_curve_table(result.predictions["label"], result.predictions["score"])
                )
                if not curve.empty:
                    curve["protocol"] = result.protocol
                    calibration_frames.append(curve)
                primary_payload[result.protocol] = {
                    "metrics": row,
                    "per_cohort": result.metrics.get("per_cohort", []),
                }
        stab = stability_table(loco.fold_importance, config.stability_top_k)
        if not stab.empty:
            stab = stab.assign(**spec, source_kind=dataset.source_kind, is_primary=primary)
            stability_frames.append(stab)
            if primary:
                primary_payload["stability"] = mean_stability(stab)
                primary_payload["selected_genes"] = loco.selected_genes

    metrics = pd.DataFrame(metric_rows)
    predictions = pd.concat(prediction_frames, ignore_index=True)
    stability = pd.concat(stability_frames, ignore_index=True) if stability_frames else pd.DataFrame()
    calibration = pd.concat(calibration_frames, ignore_index=True) if calibration_frames else pd.DataFrame()

    metrics.to_csv(outdir / "metrics.csv", index=False)
    pd.DataFrame(within_rows).to_csv(outdir / "within_cohort_auroc.csv", index=False)
    predictions.to_csv(outdir / "predictions.csv", index=False)
    stability.to_csv(outdir / "stability.csv", index=False)
    calibration.to_csv(outdir / "calibration.csv", index=False)

    gap = _gap_table(metrics)
    gap.to_csv(outdir / "protocol_gap.csv", index=False)

    source_label = {
        "real": "real public cohorts",
        "synthetic": "synthetic benchmark (not patient data)",
        "fixture": "offline fixture (not patient data)",
        "custom": "user-provided local CSV files",
    }[dataset.source_kind]
    plot_protocol_gap(metrics, figdir / "naive_vs_loco_auroc.png", f"Primary model: {source_label}")
    plot_ablation_heatmap(metrics, figdir / "ablation_loco_auroc.png", f"LOCO AUROC ablation: {source_label}")
    plot_within_vs_pooled(metrics, figdir / "pooled_vs_within_cohort.png", f"Pooled vs within-cohort: {source_label}")
    if not calibration.empty:
        plot_calibration(calibration, figdir / "calibration_primary.png", f"Calibration: {source_label}")
    primary_stab = stability[stability["is_primary"]] if not stability.empty else stability
    plot_stability(primary_stab, figdir / "biomarker_stability.png", f"LOCO importance stability: {source_label}")
    per_cohort = pd.DataFrame(primary_payload.get("loco", {}).get("per_cohort", []))
    if not per_cohort.empty:
        per_cohort.to_csv(outdir / "loco_per_cohort.csv", index=False)
        plot_cohort_loco(per_cohort, figdir / "loco_per_cohort.png", f"Held-out cohort AUROC: {source_label}")

    summary = {
        "config_name": config.name,
        "source_kind": dataset.source_kind,
        "source_label": source_label,
        "n_samples": int(len(dataset.obs)),
        "n_genes": int(dataset.expression.shape[1]),
        "cohorts": dataset.summary_table().to_dict(orient="records"),
        "provenance": dataset.provenance,
        "leakage_audit": audit,
        "primary": config.primary,
        "primary_results": _jsonable(primary_payload),
        "notes": config.notes,
        "label_rule": config.label_rule,
    }
    (outdir / "summary.json").write_text(json.dumps(summary, indent=2, default=str))
    return summary


def _gap_table(metrics: pd.DataFrame) -> pd.DataFrame:
    keys = ["normalization", "batch_method", "feature_set", "model", "is_primary", "source_kind"]
    naive = metrics[metrics["protocol"] == "naive_cv"][keys + ["auroc", "pr_auc", "brier"]].rename(
        columns={"auroc": "naive_auroc", "pr_auc": "naive_pr_auc", "brier": "naive_brier"}
    )
    loco = metrics[metrics["protocol"] == "loco"][keys + ["auroc", "pr_auc", "brier"]].rename(
        columns={"auroc": "loco_auroc", "pr_auc": "loco_pr_auc", "brier": "loco_brier"}
    )
    merged = naive.merge(loco, on=keys)
    merged["auroc_gap_naive_minus_loco"] = merged["naive_auroc"] - merged["loco_auroc"]
    return merged.sort_values("auroc_gap_naive_minus_loco", ascending=False)


def _jsonable(obj):
    if isinstance(obj, dict):
        return {k: _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, (np.floating,)):
        return float(obj)
    if isinstance(obj, (np.integer,)):
        return int(obj)
    return obj
