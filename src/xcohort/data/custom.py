"""Load user-provided cohort matrices from local CSV files."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from xcohort.data.schema import CohortDataset

RESPONSE_MAP = {
    "1": 1,
    "0": 0,
    "1.0": 1,
    "0.0": 0,
    "responder": 1,
    "response": 1,
    "r": 1,
    "true": 1,
    "yes": 1,
    "nonresponder": 0,
    "non-responder": 0,
    "non_responder": 0,
    "nr": 0,
    "false": 0,
    "no": 0,
}


def resolve_input_path(path: str | Path, config_path: str | Path | None = None) -> Path:
    """Resolve a CSV path from the working directory, then the config directory."""
    candidate = Path(path)
    if candidate.is_absolute():
        return candidate
    cwd_path = Path.cwd() / candidate
    if cwd_path.exists():
        return cwd_path
    if config_path is not None:
        config_relative = Path(config_path).resolve().parent / candidate
        if config_relative.exists():
            return config_relative
    return cwd_path


def _parse_response(value) -> int:
    if pd.isna(value):
        raise ValueError("response contains missing values")
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        if float(value) in {0.0, 1.0}:
            return int(value)
        raise ValueError(f"response must be binary 0/1, got {value!r}")
    key = str(value).strip().lower()
    if key not in RESPONSE_MAP:
        raise ValueError(
            "response must be 0/1 or one of responder/nonresponder, R/NR. "
            f"Got {value!r}"
        )
    return RESPONSE_MAP[key]


def _read_expression(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    if frame.empty:
        raise ValueError(f"{path} is empty")
    first = str(frame.columns[0])
    if first == "sample_id" or first.startswith("Unnamed"):
        frame = frame.rename(columns={frame.columns[0]: "sample_id"})
        frame["sample_id"] = frame["sample_id"].astype(str)
        if frame["sample_id"].duplicated().any():
            raise ValueError("expression CSV has duplicate sample_id values")
        frame = frame.set_index("sample_id")
    else:
        raise ValueError(
            "expression CSV must have samples as rows and a first column named sample_id. "
            "Remaining columns are gene symbols."
        )
    if frame.columns.duplicated().any():
        duplicated = sorted(set(frame.columns[frame.columns.duplicated()]))
        raise ValueError(f"expression CSV has duplicate gene columns: {duplicated}")
    numeric = frame.apply(pd.to_numeric, errors="coerce")
    if numeric.isna().all(axis=None) and not frame.isna().all(axis=None):
        raise ValueError("expression CSV contains non-numeric abundance values")
    # Preserve intentional missing values, but reject values that failed numeric conversion.
    failed = numeric.isna() & frame.notna()
    if failed.any().any():
        raise ValueError("expression CSV contains non-numeric abundance values")
    if (numeric.fillna(0) < 0).any().any():
        raise ValueError("expression CSV contains negative values")
    numeric.index = numeric.index.astype(str)
    numeric.columns = [str(col) for col in numeric.columns]
    return numeric


def _read_metadata(path: Path) -> pd.DataFrame:
    frame = pd.read_csv(path)
    required = ["sample_id", "cohort", "response"]
    missing = [col for col in required if col not in frame.columns]
    if missing:
        raise ValueError(f"metadata CSV is missing columns: {missing}")
    frame = frame.copy()
    frame["sample_id"] = frame["sample_id"].astype(str)
    if frame["sample_id"].duplicated().any():
        raise ValueError("metadata CSV has duplicate sample_id values")
    if frame["cohort"].isna().any() or (frame["cohort"].astype(str).str.strip() == "").any():
        raise ValueError("metadata CSV has empty cohort values")
    frame["cohort"] = frame["cohort"].astype(str)
    frame["label"] = frame["response"].map(_parse_response).astype(int)
    if "patient_id" not in frame.columns:
        frame["patient_id"] = frame["sample_id"]
    else:
        frame["patient_id"] = frame["patient_id"].astype(str)
    if "response_raw" not in frame.columns:
        frame["response_raw"] = frame["response"].astype(str)
    else:
        frame["response_raw"] = frame["response_raw"].astype(str)
    return frame.set_index("sample_id")


def load_custom_csv(
    expression_csv: str | Path,
    metadata_csv: str | Path,
    *,
    abundance_unit: str = "unspecified",
    config_path: str | Path | None = None,
) -> CohortDataset:
    """Build a CohortDataset from a local expression CSV and sample metadata CSV."""
    expression_path = resolve_input_path(expression_csv, config_path)
    metadata_path = resolve_input_path(metadata_csv, config_path)
    if not expression_path.exists():
        raise FileNotFoundError(f"expression CSV not found: {expression_path}")
    if not metadata_path.exists():
        raise FileNotFoundError(f"metadata CSV not found: {metadata_path}")

    expression = _read_expression(expression_path)
    obs = _read_metadata(metadata_path)
    expression_ids = set(expression.index)
    metadata_ids = set(obs.index)
    if expression_ids != metadata_ids:
        only_expression = sorted(expression_ids - metadata_ids)[:5]
        only_metadata = sorted(metadata_ids - expression_ids)[:5]
        raise ValueError(
            "expression and metadata sample_id values do not match. "
            f"Only in expression: {only_expression}. Only in metadata: {only_metadata}."
        )
    obs = obs.loc[expression.index]
    if obs["cohort"].nunique() < 2:
        raise ValueError("custom CSV benchmarks need at least two cohorts")
    if obs["label"].nunique() < 2:
        raise ValueError("custom CSV benchmarks need both responders and non-responders")

    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit=abundance_unit,
        source_kind="custom",
        provenance={
            "expression_csv": str(expression_path),
            "metadata_csv": str(metadata_path),
            "note": "User-provided local CSV files. Not the verified public-cohort benchmark.",
        },
    )
