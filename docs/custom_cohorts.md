# Custom cohort CSVs

`xcohort benchmark` and `xcohort audit` can run on local CSV files. The loader builds the same sample-by-gene dataset used by the public-cohort benchmark.

These commands expect to be run from the repository root. Absolute paths also work.

## Files

Provide two CSV files.

### Expression matrix

Rows are samples. The first column must be named `sample_id`. Every other column is a gene symbol.

```csv
sample_id,CD8A,GZMB,PRF1,IFNG
ExampleA_01,18.2,11.4,9.8,6.1
ExampleA_02,4.1,3.0,2.7,1.8
```

Rules:

- `sample_id` values must be unique.
- Gene columns must be unique.
- Abundance values must be numeric and non-negative.
- Missing values are allowed and are treated as unobserved.

### Sample metadata

Required columns:

| Column | Meaning |
| --- | --- |
| `sample_id` | Must match the expression matrix exactly |
| `cohort` | Cohort name used for leave-one-cohort-out splits |
| `response` | Binary outcome |

Accepted `response` values are `0`/`1`, `responder`/`nonresponder`, and `R`/`NR`.

Optional columns:

| Column | Meaning |
| --- | --- |
| `patient_id` | Defaults to `sample_id` when omitted |
| `response_raw` | Original label text. Defaults to the `response` value |

```csv
sample_id,cohort,response
ExampleA_01,ExampleA,1
ExampleA_02,ExampleA,0
```

The benchmark needs at least two cohorts and both response classes. Each cohort should contain both responders and non-responders so held-out AUROC is defined.

## Units

Supply one non-negative abundance unit for the whole matrix, such as TPM, FPKM, or CPM. Record it in the config as `abundance_unit`. `xcohort` does not convert units and does not library-size normalise the uploaded matrix. The benchmark then applies the configured transform, such as `log2`, rank, or quantile mapping.

Do not mix TPM and raw counts in the same file.

## Config

Copy `configs/custom_csv.yaml` and point it at your files:

```yaml
name: my_cohorts
seed: 11
data_source: custom_csv
outdir: results/custom
expression_csv: data/examples/custom_expression.csv
metadata_csv: data/examples/custom_metadata.csv
abundance_unit: TPM
n_hvg: 8
min_gene_mean: 0.0
naive_folds: 3
bootstrap_replicates: 40
permutation_replicates: 20
primary_permutation_replicates: 20
stability_top_k: 5
normalizations: [log2]
batch_methods: [zscore]
feature_sets: [immune]
models: [elasticnet]
primary:
  normalization: log2
  batch_method: zscore
  feature_set: immune
  model: elasticnet
label_rule: user_supplied
notes: User-provided local CSV files.
```

Relative CSV paths are resolved from the current working directory. If a relative path is not found there, it is resolved from the directory that contains the YAML file.

The shipped files in `data/examples/` are a small synthetic illustration of this schema. They are not patient RNA-seq.

## Commands

```bash
xcohort audit --config configs/custom_csv.yaml
xcohort benchmark --config configs/custom_csv.yaml
xcohort report --results results/custom --output reports/custom_generated.md
```

`xcohort audit` without `--config` still audits the offline fixture.

A custom run is labelled `source_kind: custom`. It is not reported as one of the verified public melanoma cohorts.
