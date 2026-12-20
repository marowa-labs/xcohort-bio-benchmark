"""Local viewer for saved benchmark results.

Run from the repository root:

    streamlit run app/streamlit_app.py

This app is for local inspection only.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st

ROOT = Path(__file__).resolve().parents[1]
CANDIDATES = [
    ROOT / "results" / "real",
    ROOT / "results" / "synthetic",
    ROOT / "results" / "demo",
    ROOT / "results" / "fixture",
    ROOT / "results" / "custom",
]


def _available() -> list[Path]:
    return [path for path in CANDIDATES if (path / "summary.json").exists()]


def main() -> None:
    st.set_page_config(page_title="xcohort results", layout="wide")
    st.title("Cross-cohort benchmark viewer")
    st.caption("Local inspection of saved metrics. Real and simulated runs are labelled separately.")
    runs = _available()
    if not runs:
        st.warning("No results found. Run `xcohort demo` or `xcohort benchmark --config configs/real.yaml`.")
        return
    choice = st.selectbox("Results directory", runs, format_func=lambda p: p.name)
    summary = json.loads((choice / "summary.json").read_text())
    st.subheader(summary["source_label"])
    if summary["source_kind"] == "custom":
        st.info("This run used user-provided local CSV files.")
    elif summary["source_kind"] != "real":
        st.info("This run is simulated or a fixture. It is not a patient-cohort result.")
    st.write(
        {
            "samples": summary["n_samples"],
            "genes": summary["n_genes"],
            "source_kind": summary["source_kind"],
        }
    )
    cohort = pd.read_csv(choice / "cohort_summary.csv")
    st.dataframe(cohort, use_container_width=True)

    metrics = pd.read_csv(choice / "metrics.csv")
    protocol = st.selectbox("Protocol", sorted(metrics["protocol"].unique()))
    view = metrics[metrics["protocol"] == protocol]
    st.dataframe(view, use_container_width=True)

    figdir = choice / "figures"
    cols = st.columns(2)
    images = [
        "naive_vs_loco_auroc.png",
        "ablation_loco_auroc.png",
        "calibration_primary.png",
        "biomarker_stability.png",
        "loco_per_cohort.png",
    ]
    for i, name in enumerate(images):
        path = figdir / name
        if path.exists():
            cols[i % 2].image(str(path), caption=name)

    per_cohort = choice / "loco_per_cohort.csv"
    if per_cohort.exists():
        st.subheader("Primary LOCO metrics by held-out cohort")
        st.dataframe(pd.read_csv(per_cohort), use_container_width=True)

    stability = choice / "stability.csv"
    if stability.exists():
        st.subheader("Importance stability")
        stab = pd.read_csv(stability)
        if "is_primary" in stab.columns:
            stab = stab[stab["is_primary"]]
        st.dataframe(stab, use_container_width=True)

    st.subheader("Leakage audit")
    st.json(summary.get("leakage_audit", {}))


if __name__ == "__main__":
    main()
