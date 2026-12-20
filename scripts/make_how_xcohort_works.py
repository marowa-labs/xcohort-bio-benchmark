"""Draw the README diagram that contrasts naive CV with leak-free LOCO."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "docs" / "figures" / "how_xcohort_works.png"

INK = "#1c2430"
MUTED = "#4d5968"
NAIVE = "#9a3f2f"
NAIVE_FILL = "#f8ece8"
LOCO = "#1d5f5a"
LOCO_FILL = "#e7f3f1"
CARD = "#ffffff"
LINE = "#d5dbe3"
BG = "#f4f6f8"


def _card(ax, x, y, w, h, facecolor, edgecolor):
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.012,rounding_size=0.02",
        linewidth=1.4,
        facecolor=facecolor,
        edgecolor=edgecolor,
        mutation_aspect=0.6,
    )
    ax.add_patch(patch)


def _text(ax, x, y, text, *, size=12, weight="regular", color=INK, ha="left", va="center"):
    ax.text(
        x,
        y,
        text,
        fontsize=size,
        fontweight=weight,
        color=color,
        ha=ha,
        va=va,
        fontname="Inter",
        linespacing=1.35,
    )


def main() -> None:
    fig, ax = plt.subplots(figsize=(16.2, 9.2), dpi=200)
    fig.patch.set_facecolor(BG)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")

    _text(ax, 0.035, 0.945, "How xcohort separates leakage from transferable ranking", size=22, weight="bold")
    _text(
        ax,
        0.035,
        0.895,
        "Primary model on four public melanoma cohorts: log2 abundance, training z-score, immune genes, elastic net.",
        size=12,
        color=MUTED,
    )

    # Left panel: naive CV
    _card(ax, 0.03, 0.08, 0.455, 0.77, CARD, NAIVE)
    _text(ax, 0.055, 0.805, "Naive global CV", size=18, weight="bold", color=NAIVE)
    _text(ax, 0.055, 0.762, "Preprocessing sees the samples that later become the test fold.", size=11, color=MUTED)

    naive_steps = [
        ("1", "Pool every cohort into one matrix"),
        ("2", "Fit gene filters, scaling, and feature selection\non the pooled matrix"),
        ("3", "Draw random patient folds from the already\ntransformed features"),
        ("4", "Held-out patients have already influenced\ntheir own preprocessing"),
    ]
    y = 0.69
    for number, label in naive_steps:
        _card(ax, 0.055, y - 0.055, 0.405, 0.095, NAIVE_FILL, "#e4c8c0")
        _text(ax, 0.078, y - 0.008, number, size=14, weight="bold", color=NAIVE, ha="center")
        _text(ax, 0.105, y - 0.008, label, size=11.5)
        y -= 0.112

    _card(ax, 0.055, 0.115, 0.405, 0.145, "#fff8f6", NAIVE)
    _text(ax, 0.075, 0.222, "Reported pooled AUROC", size=11, color=MUTED)
    _text(ax, 0.075, 0.175, "0.717", size=28, weight="bold", color=NAIVE)
    _text(ax, 0.20, 0.168, "Naive CV can look useful\nbecause the split is not leak-free.", size=11, color=INK)

    # Right panel: LOCO
    _card(ax, 0.515, 0.08, 0.455, 0.77, CARD, LOCO)
    _text(ax, 0.54, 0.805, "Leak-free LOCO validation", size=18, weight="bold", color=LOCO)
    _text(ax, 0.54, 0.762, "An entire cohort is held out before any fitted transform.", size=11, color=MUTED)

    loco_steps = [
        ("1", "Hold out one clinical cohort"),
        ("2", "Fit normalisation, scaling, gene filters,\nand feature selection on training cohorts only"),
        ("3", "Apply the frozen training statistics\nto the held-out cohort"),
        ("4", "Repeat until every cohort has been held out"),
    ]
    y = 0.69
    for number, label in loco_steps:
        _card(ax, 0.54, y - 0.055, 0.405, 0.095, LOCO_FILL, "#c5ddd9")
        _text(ax, 0.563, y - 0.008, number, size=14, weight="bold", color=LOCO, ha="center")
        _text(ax, 0.59, y - 0.008, label, size=11.5)
        y -= 0.112

    _card(ax, 0.54, 0.115, 0.405, 0.145, "#f4fbfa", LOCO)
    _text(ax, 0.56, 0.228, "Honest held-out result", size=11, color=MUTED)
    _text(ax, 0.56, 0.182, "0.440", size=24, weight="bold", color=LOCO)
    _text(ax, 0.655, 0.188, "pooled LOCO AUROC", size=11, color=INK)
    _text(ax, 0.56, 0.142, "0.577", size=24, weight="bold", color=LOCO)
    _text(ax, 0.655, 0.148, "mean within-cohort AUROC", size=11, color=INK)

    _text(
        ax,
        0.035,
        0.038,
        "xcohort audit mutates held-out expression: the LOCO training fit stays unchanged, and the naive global fit changes.",
        size=11,
        color=MUTED,
    )

    OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT, dpi=200, bbox_inches="tight", facecolor=fig.get_facecolor())
    plt.close(fig)
    print(OUT)


if __name__ == "__main__":
    main()
