# xcohort

Cross-cohort generalisation and leakage benchmark for transcriptome models of melanoma immunotherapy response.

The package asks how much of a reported AUROC comes from batch structure and preprocessing leakage, and which normalisation, batch-handling, feature, and model choices still work when an entire clinical cohort is held out.

## What is real and what is simulated

- `configs/real.yaml` runs on public cohorts: Hugo 2016 (GSE78220), Riaz 2017 (GSE91061), Gide 2019 (PRJEB23709, anti-PD-1 monotherapy pre-treatment RNA-seq), and Auslander 2018 (GSE115821, pre-treatment samples whose regimen includes anti-PD-1).
- `configs/synthetic.yaml` runs a simulated multi-cohort benchmark with a shared immune signal, cohort batch shifts, and a cohort-specific confounder. Those numbers are not patient results.
- `configs/demo.yaml` and `configs/fixture.yaml` run a small deterministic fixture so tests and the demo work offline.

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
