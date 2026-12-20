"""Minimal GEO series-matrix parsers."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd


def _split_geo_row(line: str) -> list[str]:
    parts = line.rstrip("\n").split("\t")
    return [part.strip().strip('"') for part in parts]


def parse_series_matrix(path: Path) -> pd.DataFrame:
    """Return one row per sample with parsed characteristics columns."""
    opener = gzip.open if str(path).endswith(".gz") else open
    titles: list[str] = []
    accessions: list[str] = []
    characteristics: list[list[str]] = []
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith("!Sample_title"):
                titles = _split_geo_row(line)[1:]
            elif line.startswith("!Sample_geo_accession"):
                accessions = _split_geo_row(line)[1:]
            elif line.startswith("!Sample_characteristics_ch1"):
                characteristics.append(_split_geo_row(line)[1:])
            elif line.startswith("!series_matrix_table_begin"):
                break
    if not accessions:
        raise ValueError(f"No sample accessions found in {path}")
    frame = pd.DataFrame({"sample_title": titles, "geo_accession": accessions})
    for row in characteristics:
        if len(row) != len(frame):
            continue
        key = row[0].split(":", 1)[0].strip().lower()
        values = [item.split(":", 1)[1].strip() if ":" in item else item for item in row]
        # Repeated keys are rare; keep the first occurrence.
        if key not in frame.columns:
            frame[key] = values
    return frame


def parse_multi_platform_series(paths: list[Path]) -> pd.DataFrame:
    frames = [parse_series_matrix(path) for path in paths]
    return pd.concat(frames, ignore_index=True)
