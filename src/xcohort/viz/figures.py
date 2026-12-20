"""Publication-style figures from benchmark tables."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

sns.set_theme(style="ticks", context="paper")


def _save(fig: plt.Figure, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def plot_protocol_gap(metrics: pd.DataFrame, path: Path, title: str) -> None:
    primary = metrics[metrics["is_primary"]].copy()
    if primary.empty:
        primary = metrics.copy()
    long = primary.melt(
        id_vars=["protocol"],
        value_vars=["auroc"],
        var_name="metric",
        value_name="value",
    )
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    sns.barplot(data=long, x="protocol", y="value", ax=ax, color="#3c6e71")
    ax.set_ylim(0.0, 1.0)
    ax.axhline(0.5, color="0.4", ls="--", lw=0.8)
    ax.set_ylabel("AUROC")
    ax.set_xlabel("")
    ax.set_title(title)
    _save(fig, path)


def plot_ablation_heatmap(metrics: pd.DataFrame, path: Path, title: str) -> None:
    loco = metrics[metrics["protocol"] == "loco"].copy()
    loco["setting"] = loco["normalization"] + " | " + loco["batch_method"]
    loco["model_features"] = loco["model"] + " | " + loco["feature_set"]
    pivot = loco.pivot_table(index="setting", columns="model_features", values="auroc", aggfunc="mean")
    fig, ax = plt.subplots(figsize=(10.5, 4.8))
    sns.heatmap(pivot, annot=True, fmt=".2f", cmap="vlag", vmin=0.35, vmax=0.85, ax=ax)
    ax.set_title(title)
    ax.set_xlabel("")
    ax.set_ylabel("")
    _save(fig, path)


def plot_calibration(curves: pd.DataFrame, path: Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(4.8, 4.4))
    ax.plot([0, 1], [0, 1], color="0.5", ls="--", lw=0.8)
    for protocol, frame in curves.groupby("protocol"):
        ax.plot(frame["mean_predicted"], frame["fraction_positive"], marker="o", label=protocol)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Mean predicted probability")
    ax.set_ylabel("Observed responder fraction")
    ax.set_title(title)
    ax.legend(frameon=False)
    _save(fig, path)


def plot_stability(stability: pd.DataFrame, path: Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    if stability.empty:
        ax.text(0.5, 0.5, "No stability pairs", ha="center")
    else:
        plot_df = stability.copy()
        plot_df["pair"] = plot_df["fold_a"] + " vs " + plot_df["fold_b"]
        sns.barplot(data=plot_df, x="pair", y="jaccard_topk", ax=ax, color="#284b63")
        ax.set_ylim(0, 1)
        ax.tick_params(axis="x", rotation=30)
    ax.set_ylabel("Top-k Jaccard overlap")
    ax.set_xlabel("")
    ax.set_title(title)
    _save(fig, path)


def plot_within_vs_pooled(metrics: pd.DataFrame, path: Path, title: str) -> None:
    loco = metrics[metrics["protocol"] == "loco"].copy()
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    ax.scatter(loco["auroc"], loco["mean_within_cohort_auroc"], s=18, alpha=0.75, color="#3c6e71")
    ax.plot([0.2, 0.9], [0.2, 0.9], color="0.5", ls="--", lw=0.8)
    ax.set_xlim(0.2, 0.9)
    ax.set_ylim(0.2, 0.9)
    ax.set_xlabel("Pooled LOCO AUROC")
    ax.set_ylabel("Mean within-cohort LOCO AUROC")
    ax.set_title(title)
    _save(fig, path)


def plot_cohort_loco(per_cohort: pd.DataFrame, path: Path, title: str) -> None:
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    sns.barplot(data=per_cohort, x="cohort", y="auroc", ax=ax, color="#d9a566")
    ax.axhline(0.5, color="0.4", ls="--", lw=0.8)
    ax.set_ylim(0, 1)
    ax.set_ylabel("LOCO AUROC")
    ax.set_xlabel("")
    ax.set_title(title)
    _save(fig, path)
