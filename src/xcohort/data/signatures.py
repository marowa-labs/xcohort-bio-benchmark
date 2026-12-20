"""Load curated gene signatures bundled with the package."""

from __future__ import annotations

from functools import lru_cache
from importlib.resources import files

import yaml


@lru_cache(maxsize=1)
def load_signatures() -> dict:
    path = files("xcohort.resources").joinpath("signatures.yaml")
    with path.open() as handle:
        return yaml.safe_load(handle)


def immune_genes() -> list[str]:
    return list(load_signatures()["immune_signature"])


def pathway_sets() -> dict[str, list[str]]:
    return {name: list(genes) for name, genes in load_signatures()["pathways"].items()}
