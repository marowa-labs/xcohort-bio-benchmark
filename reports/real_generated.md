# Cross-cohort generalisation and leakage benchmark

Run: `real_public_cohorts`  
Source kind: **real** — real public cohorts

## Research question

How much of the apparent performance of transcriptome models of immunotherapy response comes from batch structure and preprocessing leakage, and which normalisation, batch-handling, feature, and model choices transfer to a held-out cohort?

## Datasets

| cohort | n_samples | n_patients | n_responder | n_nonresponder | source_kind | abundance_unit |
| --- | --- | --- | --- | --- | --- | --- |
| Auslander2018 | 6 | 6 | 2 | 4 | real | cpm+fpkm |
| Gide2019 | 41 | 41 | 22 | 19 | real | cpm+fpkm |
| Hugo2016 | 26 | 26 | 14 | 12 | real | cpm+fpkm |
| Riaz2017 | 49 | 49 | 10 | 39 | real | cpm+fpkm |

Samples: 122. Genes after harmonisation: 83572.

Label rule: `study_native`.

Real public melanoma cohorts. Hugo GSE78220, Riaz GSE91061, Gide PRJEB23709 anti-PD-1 monotherapy pre-treatment RNA-seq, and Auslander GSE115821 pre-treatment samples whose regimen includes anti-PD-1. Labels follow each study deposit, documented in the technical report.


## Validation design

Naive cross-validation fits gene filters, quantile references, scaling, batch moments, and highly variable gene selection on the pooled matrix before the split. Leave-one-cohort-out validation fits those steps on training cohorts only. The held-out cohort is transformed with frozen training statistics. The inductive ComBat-style adjustment does not estimate a new batch mean from the held-out cohort.

Runtime leakage audit:

- Held-out cohort used in the audit: `Riaz2017`
- LOCO training transform unchanged after mutating held-out values: `True`
- LOCO fitted state unchanged after mutating held-out values: `True`
- Naive global fit changed after mutating held-out values: `True`

## Primary comparison

| protocol | normalization | batch_method | feature_set | model | auroc | mean_within_cohort_auroc | auroc_ci_low | auroc_ci_high | pr_auc | brier | permutation_p_frozen_scores |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| naive_cv | log2 | zscore | immune | elasticnet | 0.717 | 0.629 | 0.618 | 0.804 | 0.576 | 0.217 | 0.002 |
| loco | log2 | zscore | immune | elasticnet | 0.440 | 0.577 | 0.337 | 0.548 | 0.373 | 0.291 | 0.880 |

Primary pooled AUROC gap (naive CV minus LOCO): 0.277 (naive 0.717, LOCO 0.440).

## Within-cohort discrimination

Pooled AUROC mixes patients from cohorts whose score distributions differ. Mean within-cohort AUROC asks only whether patients inside one cohort are ranked correctly.

| protocol | auroc | mean_within_cohort_auroc |
| --- | --- | --- |
| naive_cv | 0.717 | 0.629 |
| loco | 0.440 | 0.577 |

Across the ablation grid, median pooled LOCO AUROC is 0.444 and median mean-within-cohort LOCO AUROC is 0.576.

## Ablation

Highest LOCO AUROC settings:

| normalization | batch_method | feature_set | model | auroc | pr_auc | brier |
| --- | --- | --- | --- | --- | --- | --- |
| quantile | none | hvg | hist_gb | 0.709 | 0.583 | 0.228 |
| quantile | zscore | ssgsea | mlp | 0.691 | 0.578 | 0.219 |
| quantile | none | hvg | random_forest | 0.652 | 0.573 | 0.227 |
| quantile | combat_inductive | hvg | hist_gb | 0.645 | 0.550 | 0.231 |
| rank | zscore | ssgsea | random_forest | 0.631 | 0.542 | 0.260 |
| quantile | zscore | ssgsea | random_forest | 0.623 | 0.519 | 0.261 |
| quantile | zscore | ssgsea | elasticnet | 0.622 | 0.484 | 0.259 |
| log2 | zscore | ssgsea | elasticnet | 0.615 | 0.503 | 0.247 |

Median LOCO AUROC across the ablation grid: 0.444. Median naive-minus-LOCO AUROC gap: 0.170.

## Held-out cohort performance

| auroc | pr_auc | brier | n | prevalence | cohort |
| --- | --- | --- | --- | --- | --- |
| 0.625 | 0.700 | 0.194 | 6 | 0.333 | Auslander2018 |
| 0.706 | 0.733 | 0.328 | 41 | 0.537 | Gide2019 |
| 0.411 | 0.538 | 0.375 | 26 | 0.538 | Hugo2016 |
| 0.567 | 0.316 | 0.227 | 49 | 0.204 | Riaz2017 |

## Cross-cohort importance stability

Primary mean top-k Jaccard: 0.767. Primary mean Spearman correlation of importance: 0.561.

| fold_a | fold_b | jaccard_topk | spearman | n_shared |
| --- | --- | --- | --- | --- |
| Auslander2018 | Gide2019 | 0.667 | 0.575 | 24 |
| Auslander2018 | Hugo2016 | 0.818 | 0.809 | 24 |
| Auslander2018 | Riaz2017 | 0.739 | 0.700 | 24 |
| Gide2019 | Hugo2016 | 0.739 | 0.427 | 24 |
| Gide2019 | Riaz2017 | 0.818 | 0.449 | 24 |
| Hugo2016 | Riaz2017 | 0.818 | 0.407 | 24 |

## Interpretation constraints

AUROC near 0.5 on a held-out cohort is a negative result, not a failed run. A positive naive-minus-LOCO gap is evidence that pooled preprocessing or cohort structure inflated the random cross-validation estimate. Bootstrap intervals and permutation p-values quantify uncertainty; they do not convert a small cohort into a clinical claim.

## Companion runs

- `synthetic_multicohort` (synthetic): naive_cv AUROC 0.492, loco AUROC 0.444

## Limitations

- Public cohorts differ in library preparation, abundance units, biopsy site, prior therapy, and the exact definition of response.
- Count matrices were converted to CPM within each sample; the Hugo matrix was used as deposited FPKM. Rank and training-fitted transforms are included because those units are not identical.
- Sample sizes are small. Held-out AUROC intervals are wide, and feature rankings are unstable when the biological signal is weak.
- The ComBat-style correction implemented here is a transparent location-and-scale adjustment, not the full empirical-Bayes ComBat model.
- Single-sample pathway scores are rank-based enrichment scores, not a full running-sum ssGSEA implementation.
- Frozen-score permutation tests ask whether the held-out predictions rank labels better than chance. They do not repeat model selection.

