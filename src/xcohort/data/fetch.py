"""Fetch public melanoma immunotherapy cohorts and harmonise them.

Real sources
------------
- Hugo et al. 2016, GEO GSE78220, FPKM workbook plus series-matrix labels.
- Riaz et al. 2017, GEO GSE91061, raw counts plus series-matrix labels.
- Gide et al. 2019, ENA PRJEB23709 counts released by the authors and
  Cancer Cell Tables S1/S2 for RECIST and progression-free survival.
- Auslander et al. 2018, GEO GSE115821, MGH counts plus series-matrix labels.

No controlled-access dbGaP files are required.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from xcohort.data.download import download, sha256_file
from xcohort.data.genes import (
    clean_symbol,
    collapse_duplicate_genes,
    drop_small_rna,
    load_entrez_symbol_map,
)
from xcohort.data.geo import parse_multi_platform_series, parse_series_matrix
from xcohort.data.labels import auslander_label, gide_label, hugo_label, riaz_label
from xcohort.data.schema import CohortDataset

URLS = {
    "hugo_fpkm": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/suppl/GSE78220_PatientFPKM.xlsx",
    "hugo_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE78nnn/GSE78220/matrix/GSE78220_series_matrix.txt.gz",
    "riaz_raw": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/suppl/GSE91061_BMS038109Sample.hg19KnownGene.raw.csv.gz",
    "riaz_matrix": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE91nnn/GSE91061/matrix/GSE91061_series_matrix.txt.gz",
    "gide_counts": "https://raw.githubusercontent.com/miabioinformatics/Gide_Quek_CancerCell2019/master/PD1-IPIPD1_counts.txt",
    "gide_annotation": "https://raw.githubusercontent.com/miabioinformatics/Gide_Quek_CancerCell2019/master/cancercell_normalized_counts_genenames.txt",
    "gide_s1": "https://ars.els-cdn.com/content/image/1-s2.0-S1535610819300376-mmc2.xlsx",
    "gide_s2": "https://ars.els-cdn.com/content/image/1-s2.0-S1535610819300376-mmc3.xlsx",
    "auslander_counts": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115821/suppl/GSE115821_MGH_counts.csv.gz",
    "auslander_gpl11154": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115821/matrix/GSE115821-GPL11154_series_matrix.txt.gz",
    "auslander_gpl18573": "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE115nnn/GSE115821/matrix/GSE115821-GPL18573_series_matrix.txt.gz",
    "gene_info": "https://ftp.ncbi.nlm.nih.gov/gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz",
}


def fetch_raw(raw_dir: Path) -> dict[str, Path]:
    raw_dir = Path(raw_dir)
    paths = {}
    for key, url in URLS.items():
        suffix = Path(url.split("?")[0]).name
        paths[key] = download(url, raw_dir / suffix)
    manifest = {
        key: {"path": str(path), "sha256": sha256_file(path), "url": URLS[key]}
        for key, path in paths.items()
    }
    (raw_dir / "manifest.json").write_text(json.dumps(manifest, indent=2))
    return paths


def _finalize_gene_matrix(genes_by_samples: pd.DataFrame, how: str) -> pd.DataFrame:
    symbols = [clean_symbol(idx) for idx in genes_by_samples.index]
    keep = [sym is not None and not drop_small_rna(sym) for sym in symbols]
    frame = genes_by_samples.loc[keep].copy()
    frame.index = [sym for sym, flag in zip(symbols, keep) if flag]
    frame = collapse_duplicate_genes(frame, how=how)
    frame = frame.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    frame = frame.clip(lower=0.0)
    return frame.T


def _counts_to_cpm(samples_by_genes: pd.DataFrame) -> pd.DataFrame:
    lib = samples_by_genes.sum(axis=1).replace(0, np.nan)
    cpm = samples_by_genes.div(lib, axis=0) * 1_000_000.0
    return cpm.fillna(0.0)


def load_hugo(paths: dict[str, Path]) -> CohortDataset:
    meta = parse_series_matrix(paths["hugo_matrix"])
    fpkm = pd.read_excel(paths["hugo_fpkm"])
    fpkm = fpkm.set_index("Gene")
    # Map workbook columns such as Pt1.baseline onto GEO titles.
    col_for_title = {}
    for col in fpkm.columns:
        title = str(col).split(".")[0]
        if str(col).endswith(".baseline") or str(col).endswith(".OnTx"):
            col_for_title[title] = col
    rows = []
    selected_cols = []
    sample_ids = []
    for _, rec in meta.iterrows():
        title = rec["sample_title"]
        biopsy = str(rec.get("biopsy time", "")).lower()
        if "on" in biopsy or str(col_for_title.get(title, "")).endswith(".OnTx"):
            continue
        label = hugo_label(str(rec["anti-pd-1 response"]))
        if label is None or title not in col_for_title:
            continue
        patient = str(rec["patient id"])
        sample_id = f"Hugo::{title}"
        rows.append(
            {
                "sample_id": sample_id,
                "patient_id": f"Hugo::{patient}",
                "cohort": "Hugo2016",
                "label": label,
                "response_raw": str(rec["anti-pd-1 response"]),
                "biopsy": "pre",
                "therapy": "anti-PD-1",
            }
        )
        selected_cols.append(col_for_title[title])
        sample_ids.append(sample_id)
    matrix = fpkm.loc[:, selected_cols]
    matrix.columns = sample_ids
    expression = _finalize_gene_matrix(matrix, how="mean")
    # Average technical/biological baseline replicates from the same patient.
    obs = pd.DataFrame(rows).set_index("sample_id")
    expression, obs = _average_patients(expression, obs)
    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit="fpkm",
        source_kind="real",
        provenance={"cohort": "Hugo2016", "accession": "GSE78220", "citation": "Hugo et al., Cell 2016"},
    )


def load_riaz(paths: dict[str, Path]) -> CohortDataset:
    meta = parse_series_matrix(paths["riaz_matrix"])
    entrez = load_entrez_symbol_map(paths["gene_info"])
    raw = pd.read_csv(paths["riaz_raw"], index_col=0)
    raw.index = [entrez.get(str(idx), None) for idx in raw.index]
    raw = raw.loc[[idx is not None for idx in raw.index]]
    rows = []
    cols = []
    for _, rec in meta.iterrows():
        visit = str(rec["visit (pre or on treatment)"]).strip().lower()
        if visit != "pre":
            continue
        label = riaz_label(str(rec["response"]))
        title = rec["sample_title"]
        if label is None or title not in raw.columns:
            continue
        patient = title.split("_")[0]
        sample_id = f"Riaz::{title}"
        rows.append(
            {
                "sample_id": sample_id,
                "patient_id": f"Riaz::{patient}",
                "cohort": "Riaz2017",
                "label": label,
                "response_raw": str(rec["response"]),
                "biopsy": "pre",
                "therapy": "nivolumab",
            }
        )
        cols.append(title)
    matrix = raw.loc[:, cols]
    matrix.columns = [f"Riaz::{c}" for c in cols]
    expression = _finalize_gene_matrix(matrix, how="sum")
    expression = _counts_to_cpm(expression)
    obs = pd.DataFrame(rows).set_index("sample_id").loc[expression.index]
    expression, obs = _average_patients(expression, obs)
    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit="cpm",
        source_kind="real",
        provenance={"cohort": "Riaz2017", "accession": "GSE91061", "citation": "Riaz et al., Cell 2017"},
    )


def _read_gide_clinical(path: Path) -> pd.DataFrame:
    frame = pd.read_excel(path, header=2)
    frame.columns = [str(c).strip() for c in frame.columns]
    frame["Patient no."] = frame["Patient no."].astype(int)
    frame["Best RECIST response"] = frame["Best RECIST response"].astype(str).str.strip()
    frame["RNA Sequencing"] = frame["RNA Sequencing"].astype(str).str.strip()
    frame["Progression Free Survival (Days)"] = pd.to_numeric(
        frame["Progression Free Survival (Days)"], errors="coerce"
    )
    return frame


def load_gide(paths: dict[str, Path]) -> CohortDataset:
    """Load Gide anti-PD-1 monotherapy pre-treatment RNA-seq samples."""
    counts = pd.read_csv(paths["gide_counts"], sep="\t")
    annot = pd.read_csv(paths["gide_annotation"], sep="\t", usecols=["ID", "Gene"])
    symbol = annot.drop_duplicates("ID").set_index("ID")["Gene"]
    counts = counts.set_index("ID")
    counts.index = [symbol.get(idx, None) for idx in counts.index]
    counts = counts.loc[[idx is not None for idx in counts.index]]
    clinical = _read_gide_clinical(paths["gide_s1"])
    clinical = clinical.set_index("Patient no.")
    rows = []
    cols = []
    for col in counts.columns:
        if not (col.startswith("PD1_") and col.endswith("_PRE")):
            continue
        patient_no = int(col.split("_")[1])
        if patient_no not in clinical.index:
            continue
        rec = clinical.loc[patient_no]
        if "PRE" not in str(rec["RNA Sequencing"]):
            continue
        label = gide_label(str(rec["Best RECIST response"]), rec["Progression Free Survival (Days)"])
        if label is None:
            continue
        sample_id = f"Gide::{col}"
        rows.append(
            {
                "sample_id": sample_id,
                "patient_id": f"Gide::PD1_{patient_no}",
                "cohort": "Gide2019",
                "label": label,
                "response_raw": str(rec["Best RECIST response"]),
                "biopsy": "pre",
                "therapy": "anti-PD-1",
                "pfs_days": rec["Progression Free Survival (Days)"],
            }
        )
        cols.append(col)
    matrix = counts.loc[:, cols]
    matrix.columns = [f"Gide::{c}" for c in cols]
    expression = _finalize_gene_matrix(matrix, how="sum")
    expression = _counts_to_cpm(expression)
    obs = pd.DataFrame(rows).set_index("sample_id").loc[expression.index]
    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit="cpm",
        source_kind="real",
        provenance={
            "cohort": "Gide2019",
            "accession": "PRJEB23709",
            "citation": "Gide et al., Cancer Cell 2019",
            "subset": "anti-PD-1 monotherapy, pre-treatment RNA-seq",
        },
    )


def _norm_title(title: str) -> str:
    text = str(title).strip()
    if text.endswith(".bam"):
        text = text[: -len(".bam")]
    return text


def load_auslander(paths: dict[str, Path]) -> CohortDataset:
    meta = parse_multi_platform_series(
        [paths["auslander_gpl11154"], paths["auslander_gpl18573"]]
    )
    counts = pd.read_csv(paths["auslander_counts"])
    counts.columns = [str(c).replace("\ufeff", "") for c in counts.columns]
    counts = counts.set_index("Geneid")
    sample_cols = [c for c in counts.columns if c not in {"Chr", "Start", "End", "Strand", "Length"}]
    rename = {_norm_title(c): c for c in sample_cols}
    rows = []
    chosen = []
    sample_ids = []
    for _, rec in meta.iterrows():
        state = str(rec["treatment state"]).lower()
        antibody = str(rec["antibody"]).lower()
        if not state.startswith("pre"):
            continue
        if "pd-1" not in antibody:
            continue
        label = auslander_label(str(rec["response"]))
        key = _norm_title(rec["sample_title"])
        if label is None or key not in rename:
            continue
        patient = str(rec["patient id"])
        sample_id = f"Auslander::{rec['geo_accession']}"
        rows.append(
            {
                "sample_id": sample_id,
                "patient_id": f"Auslander::{patient}",
                "cohort": "Auslander2018",
                "label": label,
                "response_raw": str(rec["response"]),
                "biopsy": "pre",
                "therapy": str(rec["antibody"]),
            }
        )
        chosen.append(rename[key])
        sample_ids.append(sample_id)
    matrix = counts.loc[:, chosen]
    matrix.columns = sample_ids
    expression = _finalize_gene_matrix(matrix, how="sum")
    expression = _counts_to_cpm(expression)
    obs = pd.DataFrame(rows).set_index("sample_id")
    expression, obs = _average_patients(expression, obs)
    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit="cpm",
        source_kind="real",
        provenance={
            "cohort": "Auslander2018",
            "accession": "GSE115821",
            "citation": "Auslander et al., Nature Medicine 2018",
            "subset": "pre-treatment samples whose regimen includes anti-PD-1",
        },
    )


def _average_patients(expression: pd.DataFrame, obs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Average multiple pre-treatment biopsies from the same patient."""
    if obs["patient_id"].is_unique:
        return expression, obs
    pieces = []
    meta_rows = []
    for patient, frame in obs.groupby("patient_id"):
        sample_ids = list(frame.index)
        pieces.append(expression.loc[sample_ids].mean(axis=0).rename(patient))
        row = frame.iloc[0].copy()
        row.name = patient
        meta_rows.append(row)
    new_expr = pd.DataFrame(pieces)
    new_obs = pd.DataFrame(meta_rows)
    new_obs.index.name = "sample_id"
    return new_expr, new_obs


def load_real_cohorts(raw_dir: Path, cohorts: list[str] | None = None) -> CohortDataset:
    paths = fetch_raw(raw_dir)
    loaders = {
        "Hugo2016": load_hugo,
        "Riaz2017": load_riaz,
        "Gide2019": load_gide,
        "Auslander2018": load_auslander,
    }
    wanted = cohorts or list(loaders)
    datasets = [loaders[name](paths) for name in wanted]
    return combine_cohorts(datasets, source_kind="real")


def combine_cohorts(datasets: list[CohortDataset], source_kind: str) -> CohortDataset:
    if not datasets:
        raise ValueError("no cohorts to combine")
    genes = sorted(set().union(*[set(ds.expression.columns) for ds in datasets]))
    if len(genes) < 10:
        raise ValueError(f"gene union too small: {len(genes)}")
    expression = pd.concat([ds.expression.reindex(columns=genes) for ds in datasets], axis=0)
    obs = pd.concat([ds.obs for ds in datasets], axis=0)
    units = sorted({ds.abundance_unit for ds in datasets})
    shared = int(expression.notna().all(axis=0).sum())
    provenance = {
        "cohorts": [ds.provenance for ds in datasets],
        "n_genes_union": len(genes),
        "n_genes_observed_in_every_cohort": shared,
        "abundance_units": units,
        "note": (
            "Cohorts start from different public abundance units. "
            "Count matrices are converted to CPM within each sample before combination. "
            "FPKM matrices are used as deposited. Downstream rank and training-fitted "
            "transforms are evaluated because these units are not identical."
        ),
    }
    return CohortDataset(
        expression=expression,
        obs=obs,
        abundance_unit="+".join(units),
        source_kind=source_kind,
        provenance=provenance,
    )
