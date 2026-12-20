"""Gene identifier harmonisation."""

from __future__ import annotations

import gzip
from pathlib import Path

import pandas as pd

# Small non-coding RNAs dominate some FPKM matrices and are not the biological
# target of this benchmark. The filter is annotation-based and label-free.
_DROP_PREFIXES = ("MIR", "SNOR", "RNY", "RNA5S", "SCARNA")


def clean_symbol(symbol: object) -> str | None:
    if symbol is None or (isinstance(symbol, float) and pd.isna(symbol)):
        return None
    text = str(symbol).strip().upper()
    if not text or text in {"NA", "NAN", "NONE", "-"}:
        return None
    return text


def drop_small_rna(symbol: str) -> bool:
    return symbol.startswith(_DROP_PREFIXES)


def collapse_duplicate_genes(expression: pd.DataFrame, how: str = "mean") -> pd.DataFrame:
    """Collapse duplicate gene symbols. ``expression`` is genes x samples."""
    if not expression.index.duplicated().any():
        return expression
    if how == "sum":
        return expression.groupby(level=0).sum()
    return expression.groupby(level=0).mean()


def load_entrez_symbol_map(gene_info_gz: Path) -> dict[str, str]:
    mapping: dict[str, str] = {}
    with gzip.open(gene_info_gz, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        gene_idx = header.index("GeneID")
        symbol_idx = header.index("Symbol")
        tax_idx = header.index("#tax_id")
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if parts[tax_idx] != "9606":
                continue
            symbol = clean_symbol(parts[symbol_idx])
            if symbol:
                mapping[parts[gene_idx]] = symbol
    return mapping


def map_index_to_symbols(index: pd.Index, mapping: dict[str, str]) -> list[str | None]:
    out: list[str | None] = []
    for item in index:
        key = str(item).strip()
        if key in mapping:
            out.append(mapping[key])
        else:
            out.append(clean_symbol(key))
    return out
