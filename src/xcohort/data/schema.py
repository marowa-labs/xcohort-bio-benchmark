"""Core dataset containers."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import pandas as pd

REQUIRED_OBS = ("patient_id", "cohort", "label", "response_raw")


@dataclass
class CohortDataset:
    """Sample-by-gene abundance matrix with harmonised clinical labels.

    ``expression`` rows are samples and columns are HGNC gene symbols.
    ``label`` is 1 for responder and 0 for non-responder.
    ``source_kind`` is one of ``real``, ``synthetic``, ``fixture``, or ``custom``.
    """

    expression: pd.DataFrame
    obs: pd.DataFrame
    abundance_unit: str
    source_kind: str
    provenance: dict[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        if not self.expression.index.equals(self.obs.index):
            raise ValueError("expression and obs must share the same sample index")
        missing = [col for col in REQUIRED_OBS if col not in self.obs.columns]
        if missing:
            raise ValueError(f"obs is missing columns: {missing}")
        if (self.expression.fillna(0) < 0).any().any():
            raise ValueError("expression contains negative values")
        labels = set(self.obs["label"].unique())
        if not labels.issubset({0, 1}):
            raise ValueError(f"labels must be binary 0/1, got {labels}")
        if self.source_kind not in {"real", "synthetic", "fixture", "custom"}:
            raise ValueError(f"invalid source_kind: {self.source_kind}")

    @property
    def cohorts(self) -> list[str]:
        return sorted(self.obs["cohort"].unique())

    def subset_samples(self, sample_ids: list[str] | pd.Index) -> "CohortDataset":
        idx = pd.Index(sample_ids)
        return CohortDataset(
            expression=self.expression.loc[idx].copy(),
            obs=self.obs.loc[idx].copy(),
            abundance_unit=self.abundance_unit,
            source_kind=self.source_kind,
            provenance=dict(self.provenance),
        )

    def summary_table(self) -> pd.DataFrame:
        rows = []
        for cohort, frame in self.obs.groupby("cohort"):
            rows.append(
                {
                    "cohort": cohort,
                    "n_samples": int(len(frame)),
                    "n_patients": int(frame["patient_id"].nunique()),
                    "n_responder": int((frame["label"] == 1).sum()),
                    "n_nonresponder": int((frame["label"] == 0).sum()),
                    "source_kind": self.source_kind,
                    "abundance_unit": self.abundance_unit,
                }
            )
        return pd.DataFrame(rows)
