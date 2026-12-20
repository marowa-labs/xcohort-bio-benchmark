# xcohort

Cross-cohort generalisation and leakage benchmark for transcriptome models of melanoma immunotherapy response.

The package asks how much of a reported AUROC comes from batch structure and preprocessing leakage, and which normalisation, batch-handling, feature, and model choices still work when an entire clinical cohort is held out.

![How xcohort contrasts naive cross-validation with leak-free leave-one-cohort-out validation](docs/figures/how_xcohort_works.png)

On the four public melanoma cohorts, the pre-specified immune elastic-net model reached pooled AUROC 0.717 under naive cross-validation and 0.440 under leave-one-cohort-out validation. Mean within-cohort LOCO AUROC was 0.577.

![Primary model naive CV versus LOCO AUROC on the real public cohorts](results/real/figures/naive_vs_loco_auroc.png)

Naive cross-validation AUROC 0.717 versus leave-one-cohort-out AUROC 0.440 for the pre-specified model. The dashed line marks AUROC 0.5.

![Pooled versus within-cohort LOCO AUROC across the real-cohort ablation grid](results/real/figures/pooled_vs_within_cohort.png)

Each point is one ablation setting. Mean within-cohort LOCO AUROC is often higher than pooled LOCO AUROC, because score scales differ across cohorts.

## What is real and what is simulated

- `configs/real.yaml` runs on public cohorts: Hugo 2016 (GSE78220), Riaz 2017 (GSE91061), Gide 2019 (PRJEB23709, anti-PD-1 monotherapy pre-treatment RNA-seq), and Auslander 2018 (GSE115821, pre-treatment samples whose regimen includes anti-PD-1).
- `configs/synthetic.yaml` runs a simulated multi-cohort benchmark with a shared immune signal, cohort batch shifts, and a cohort-specific confounder. Those numbers are not patient results.
- `configs/demo.yaml` and `configs/fixture.yaml` run a small deterministic fixture so tests and the demo work offline.
- `configs/custom_csv.yaml` runs on local expression and metadata CSV files. The schema, units note, and commands are in [`docs/custom_cohorts.md`](docs/custom_cohorts.md).

## Install

```bash
pip install -e ".[dev,app]"
```

## Offline demo

```bash
xcohort demo
pytest -q
```

## Current verified run

The real-cohort benchmark was executed on the four public cohorts listed below. The pre-specified model reached naive-CV AUROC 0.717 and LOCO pooled AUROC 0.440. Mean within-cohort LOCO AUROC was 0.577. Details, including the synthetic control, are in `reports/technical_report.md`. Synthetic and fixture numbers are not patient results.

## Real cohorts

```bash
xcohort fetch --raw-dir data/raw
xcohort benchmark --config configs/real.yaml
xcohort report --results results/real --output reports/real_generated.md --companion results/synthetic
```

The narrative write-up is `reports/technical_report.md`. `xcohort report` writes a generated summary from saved tables and does not replace that narrative.

## Custom cohort CSVs

Use your own matrices by supplying an expression CSV and a sample metadata CSV.

- Expression: rows are samples, the first column is `sample_id`, and the other columns are gene symbols. Values must be non-negative abundances in one unit, such as TPM, FPKM, or CPM.
- Metadata: required columns are `sample_id`, `cohort`, and binary `response`. `patient_id` is optional and defaults to `sample_id`.

```bash
xcohort audit --config configs/custom_csv.yaml
xcohort benchmark --config configs/custom_csv.yaml
```

The full column rules, accepted response labels, YAML fields, and path rules are in [`docs/custom_cohorts.md`](docs/custom_cohorts.md). The files under `data/examples/` are a synthetic schema example, not patient data.

## Local viewer

```bash
streamlit run app/streamlit_app.py
```

The viewer reads saved result tables. It is not a deployed service.

## Validation

Naive cross-validation fits preprocessing on the pooled matrix, including samples that later land in test folds. Leave-one-cohort-out validation fits gene filtering, scaling, quantile references, and batch adjustment on training cohorts only.

## Workflow and container

```bash
snakemake -j 1
docker build -t xcohort .
docker run --rm xcohort
```

The container installs the package from `pyproject.toml` and runs `xcohort demo` by default. Use `docker run --rm xcohort pytest -q` to run the test suite inside the image.
