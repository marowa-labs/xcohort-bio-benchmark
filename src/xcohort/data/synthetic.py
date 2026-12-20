"""Synthetic multi-cohort transcriptomes with known biological and batch structure.

These matrices are simulated. They are not patient data and must not be
reported as clinical cohort results.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from xcohort.data.schema import CohortDataset
from xcohort.data.signatures import immune_genes, pathway_sets


def _gene_universe(n_background: int) -> list[str]:
    genes = []
    for geneset in [immune_genes(), *pathway_sets().values()]:
        for gene in geneset:
            if gene not in genes:
                genes.append(gene)
    background = [f"BG{i:03d}" for i in range(n_background)]
    confounders = [f"CONF{i:02d}" for i in range(12)]
    return genes + background + confounders


def make_synthetic_cohorts(
    seed: int = 7,
    n_per_cohort: int = 36,
    n_background: int = 80,
    cohorts: tuple[str, ...] = ("SynthA", "SynthB", "SynthC", "SynthD"),
) -> CohortDataset:
    """Simulate cohort batch shifts, a shared IFN/immune signal, and confounders.

    The immune module raises the responder probability in every cohort.
    The confounder module is correlated with response in SynthA and SynthB,
    uncorrelated in SynthC, and reversed in SynthD. A model that latches onto
    the confounder can look strong in pooled random cross-validation and fail
    on the reversed cohort.
    """
    rng = np.random.default_rng(seed)
    genes = _gene_universe(n_background)
    immune = [g for g in genes if g in set(immune_genes()) or g in set(sum(pathway_sets().values(), []))]
    confounders = [g for g in genes if g.startswith("CONF")]
    rows = []
    obs_rows = []
    for c_idx, cohort in enumerate(cohorts):
        batch = rng.normal(loc=0.4 * c_idx, scale=0.35, size=len(genes))
        # Cohort-specific library-size scale, analogous to a depth batch effect.
        depth = 1.0 + 0.25 * c_idx
        for i in range(n_per_cohort):
            immune_score = rng.normal()
            conf_score = rng.normal()
            logit = 1.15 * immune_score
            if cohort in {"SynthA", "SynthB"}:
                logit += 1.05 * conf_score
            elif cohort == "SynthD":
                logit -= 1.05 * conf_score
            prob = 1.0 / (1.0 + np.exp(-logit))
            label = int(rng.random() < prob)
            expr = rng.lognormal(mean=1.2, sigma=0.55, size=len(genes))
            for j, gene in enumerate(genes):
                if gene in immune:
                    expr[j] *= np.exp(0.55 * immune_score)
                if gene in confounders:
                    expr[j] *= np.exp(0.85 * conf_score)
                expr[j] *= np.exp(batch[j]) * depth
            sample_id = f"{cohort}::{i:03d}"
            rows.append(expr)
            obs_rows.append(
                {
                    "sample_id": sample_id,
                    "patient_id": sample_id,
                    "cohort": cohort,
                    "label": label,
                    "response_raw": "responder" if label == 1 else "nonresponder",
                    "biopsy": "pre",
                    "therapy": "simulated",
                    "immune_score": immune_score,
                    "confounder_score": conf_score,
                }
            )
    expression = pd.DataFrame(rows, index=[r["sample_id"] for r in obs_rows], columns=genes)
    obs = pd.DataFrame(obs_rows).set_index("sample_id")
    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit="synthetic_abundance",
        source_kind="synthetic",
        provenance={
            "generator": "xcohort.data.synthetic.make_synthetic_cohorts",
            "seed": seed,
            "note": "Synthetic benchmark only. Not derived from patient RNA-seq.",
        },
    )


def make_fixture(seed: int = 11) -> CohortDataset:
    """Small deterministic fixture for offline tests and the CLI demo."""
    dataset = make_synthetic_cohorts(
        seed=seed,
        n_per_cohort=12,
        n_background=24,
        cohorts=("FixA", "FixB", "FixC"),
    )
    dataset.source_kind = "fixture"
    dataset.provenance["note"] = "Deterministic offline fixture. Not patient data."
    dataset.provenance["generator"] = "xcohort.data.synthetic.make_fixture"
    return dataset
