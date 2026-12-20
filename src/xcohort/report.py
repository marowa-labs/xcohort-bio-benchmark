"""Write a factual technical report from saved benchmark outputs.

The generator only restates computed tables. It labels real, synthetic, and
fixture runs explicitly and never describes simulated metrics as patient results.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd


def write_report(results_dir: Path, report_path: Path, extra_results: list[Path] | None = None) -> Path:
    results_dir = Path(results_dir)
    summary = json.loads((results_dir / "summary.json").read_text())
    metrics = pd.read_csv(results_dir / "metrics.csv")
    gap = pd.read_csv(results_dir / "protocol_gap.csv")
    cohort = pd.read_csv(results_dir / "cohort_summary.csv")
    stability_path = results_dir / "stability.csv"
    stability = pd.read_csv(stability_path) if stability_path.exists() else pd.DataFrame()
    per_cohort_path = results_dir / "loco_per_cohort.csv"
    per_cohort = pd.read_csv(per_cohort_path) if per_cohort_path.exists() else pd.DataFrame()

    lines = []
    lines.append("# Cross-cohort generalisation and leakage benchmark")
    lines.append("")
    lines.append(f"Run: `{summary['config_name']}`  ")
    lines.append(f"Source kind: **{summary['source_kind']}** — {summary['source_label']}")
    lines.append("")
    if summary["source_kind"] == "custom":
        lines.append(
            "> This report describes user-provided local CSV files. "
            "It is not the verified public-cohort benchmark."
        )
        lines.append("")
    elif summary["source_kind"] != "real":
        lines.append(
            "> This report describes a simulated or fixture run. "
            "The numbers are not estimates of performance on patient cohorts."
        )
        lines.append("")
    lines.append("## Research question")
    lines.append("")
    lines.append(
        "How much of the apparent performance of transcriptome models of "
        "immunotherapy response comes from batch structure and preprocessing "
        "leakage, and which normalisation, batch-handling, feature, and model "
        "choices transfer to a held-out cohort?"
    )
    lines.append("")
    lines.append("## Datasets")
    lines.append("")
    lines.append(_markdown_table(cohort))
    lines.append("")
    lines.append(f"Samples: {summary['n_samples']}. Genes after harmonisation: {summary['n_genes']}.")
    lines.append("")
    lines.append(f"Label rule: `{summary.get('label_rule', '')}`.")
    lines.append("")
    lines.append(summary.get("notes", ""))
    lines.append("")
    lines.append("## Validation design")
    lines.append("")
    lines.append(
        "Naive cross-validation fits gene filters, quantile references, scaling, "
        "batch moments, and highly variable gene selection on the pooled matrix "
        "before the split. Leave-one-cohort-out validation fits those steps on "
        "training cohorts only. The held-out cohort is transformed with frozen "
        "training statistics. The inductive ComBat-style adjustment does not "
        "estimate a new batch mean from the held-out cohort."
    )
    lines.append("")
    audit = summary.get("leakage_audit", {})
    lines.append("Runtime leakage audit:")
    lines.append("")
    lines.append(f"- Held-out cohort used in the audit: `{audit.get('held_out_cohort')}`")
    lines.append(
        f"- LOCO training transform unchanged after mutating held-out values: "
        f"`{audit.get('loco_train_transform_unchanged')}`"
    )
    lines.append(
        f"- LOCO fitted state unchanged after mutating held-out values: "
        f"`{audit.get('loco_fitted_state_unchanged')}`"
    )
    lines.append(
        f"- Naive global fit changed after mutating held-out values: "
        f"`{audit.get('naive_global_fit_changed_when_test_mutated')}`"
    )
    lines.append("")
    lines.append("## Primary comparison")
    lines.append("")
    primary = metrics[metrics["is_primary"]].copy()
    lines.append(_markdown_table(primary[
        [
            "protocol",
            "normalization",
            "batch_method",
            "feature_set",
            "model",
            "auroc",
            "mean_within_cohort_auroc",
            "auroc_ci_low",
            "auroc_ci_high",
            "pr_auc",
            "brier",
            "permutation_p_frozen_scores",
        ]
    ]))
    lines.append("")
    if not gap.empty:
        primary_gap = gap[gap["is_primary"]]
        if not primary_gap.empty:
            row = primary_gap.iloc[0]
            lines.append(
                f"Primary pooled AUROC gap (naive CV minus LOCO): "
                f"{row['auroc_gap_naive_minus_loco']:.3f} "
                f"(naive {row['naive_auroc']:.3f}, LOCO {row['loco_auroc']:.3f})."
            )
            lines.append("")
    if "mean_within_cohort_auroc" in metrics.columns:
        lines.append("## Within-cohort discrimination")
        lines.append("")
        lines.append(
            "Pooled AUROC mixes patients from cohorts whose score distributions differ. "
            "Mean within-cohort AUROC asks only whether patients inside one cohort are ranked correctly."
        )
        lines.append("")
        primary_within = metrics[metrics["is_primary"]][
            ["protocol", "auroc", "mean_within_cohort_auroc"]
        ]
        lines.append(_markdown_table(primary_within))
        lines.append("")
        loco = metrics[metrics["protocol"] == "loco"]
        lines.append(
            f"Across the ablation grid, median pooled LOCO AUROC is {loco['auroc'].median():.3f} "
            f"and median mean-within-cohort LOCO AUROC is {loco['mean_within_cohort_auroc'].median():.3f}."
        )
        lines.append("")
    lines.append("## Ablation")
    lines.append("")
    loco = metrics[metrics["protocol"] == "loco"].sort_values("auroc", ascending=False)
    lines.append("Highest LOCO AUROC settings:")
    lines.append("")
    lines.append(_markdown_table(loco.head(8)[
        ["normalization", "batch_method", "feature_set", "model", "auroc", "pr_auc", "brier"]
    ]))
    lines.append("")
    lines.append(
        f"Median LOCO AUROC across the ablation grid: {loco['auroc'].median():.3f}. "
        f"Median naive-minus-LOCO AUROC gap: {gap['auroc_gap_naive_minus_loco'].median():.3f}."
    )
    lines.append("")
    if not per_cohort.empty:
        lines.append("## Held-out cohort performance")
        lines.append("")
        lines.append(_markdown_table(per_cohort))
        lines.append("")
    if not stability.empty:
        primary_stab = stability[stability["is_primary"]] if "is_primary" in stability.columns else stability
        lines.append("## Cross-cohort importance stability")
        lines.append("")
        if not primary_stab.empty:
            lines.append(
                f"Primary mean top-k Jaccard: {primary_stab['jaccard_topk'].mean():.3f}. "
                f"Primary mean Spearman correlation of importance: {primary_stab['spearman'].mean():.3f}."
            )
            lines.append("")
            lines.append(_markdown_table(primary_stab[
                ["fold_a", "fold_b", "jaccard_topk", "spearman", "n_shared"]
            ]))
            lines.append("")
    lines.append("## Interpretation constraints")
    lines.append("")
    lines.append(
        "AUROC near 0.5 on a held-out cohort is a negative result, not a failed run. "
        "A positive naive-minus-LOCO gap is evidence that pooled preprocessing or "
        "cohort structure inflated the random cross-validation estimate. "
        "Bootstrap intervals and permutation p-values quantify uncertainty; they "
        "do not convert a small cohort into a clinical claim."
    )
    lines.append("")
    if extra_results:
        lines.append("## Companion runs")
        lines.append("")
        for extra in extra_results:
            extra = Path(extra)
            if not (extra / "summary.json").exists():
                continue
            other = json.loads((extra / "summary.json").read_text())
            other_metrics = pd.read_csv(extra / "metrics.csv")
            other_primary = other_metrics[other_metrics["is_primary"]]
            lines.append(
                f"- `{other['config_name']}` ({other['source_kind']}): "
                + ", ".join(
                    f"{row.protocol} AUROC {row.auroc:.3f}"
                    for row in other_primary.itertuples()
                )
            )
        lines.append("")
    lines.append("## Limitations")
    lines.append("")
    lines.append(
        "- Public cohorts differ in library preparation, abundance units, biopsy "
        "site, prior therapy, and the exact definition of response."
    )
    lines.append(
        "- Count matrices were converted to CPM within each sample; the Hugo "
        "matrix was used as deposited FPKM. Rank and training-fitted transforms "
        "are included because those units are not identical."
    )
    lines.append(
        "- Sample sizes are small. Held-out AUROC intervals are wide, and "
        "feature rankings are unstable when the biological signal is weak."
    )
    lines.append(
        "- The ComBat-style correction implemented here is a transparent "
        "location-and-scale adjustment, not the full empirical-Bayes ComBat model."
    )
    lines.append(
        "- Single-sample pathway scores are rank-based enrichment scores, not a "
        "full running-sum ssGSEA implementation."
    )
    lines.append(
        "- Frozen-score permutation tests ask whether the held-out predictions "
        "rank labels better than chance. They do not repeat model selection."
    )
    lines.append("")
    report_path = Path(report_path)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text("\n".join(lines) + "\n")
    return report_path


def _markdown_table(frame: pd.DataFrame) -> str:
    if frame.empty:
        return "_No rows._"
    show = frame.copy()
    for col in show.columns:
        if pd.api.types.is_float_dtype(show[col]):
            show[col] = show[col].map(lambda x: "" if pd.isna(x) else f"{x:.3f}")
    headers = list(show.columns)
    out = ["| " + " | ".join(headers) + " |", "| " + " | ".join(["---"] * len(headers)) + " |"]
    for row in show.itertuples(index=False):
        out.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(out)
