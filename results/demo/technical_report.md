# Cross-cohort generalisation and leakage benchmark

Run: `fixture_demo`  
Source kind: **fixture** — offline fixture (not patient data)

> This report describes a simulated or fixture run. The numbers are not estimates of performance on patient cohorts.

## Research question

How much of the apparent performance of transcriptome models of immunotherapy response comes from batch structure and preprocessing leakage, and which normalisation, batch-handling, feature, and model choices transfer to a held-out cohort?

## Datasets

| cohort | n_samples | n_patients | n_responder | n_nonresponder | source_kind | abundance_unit |
| --- | --- | --- | --- | --- | --- | --- |
| FixA | 12 | 12 | 6 | 6 | fixture | synthetic_abundance |
| FixB | 12 | 12 | 4 | 8 | fixture | synthetic_abundance |
| FixC | 12 | 12 | 7 | 5 | fixture | synthetic_abundance |

Samples: 36. Genes after harmonisation: 72.

Label rule: `simulated`.

One-command offline demo on the deterministic fixture. Not patient data.

## Validation design

Naive cross-validation fits gene filters, quantile references, scaling, batch moments, and highly variable gene selection on the pooled matrix before the split. Leave-one-cohort-out validation fits those steps on training cohorts only. The held-out cohort is transformed with frozen training statistics. The inductive ComBat-style adjustment does not estimate a new batch mean from the held-out cohort.

Runtime leakage audit:

- Held-out cohort used in the audit: `FixC`
- LOCO training transform unchanged after mutating held-out values: `True`
- LOCO fitted state unchanged after mutating held-out values: `True`
- Naive global fit changed after mutating held-out values: `True`

## Primary comparison

| protocol | normalization | batch_method | feature_set | model | auroc | mean_within_cohort_auroc | auroc_ci_low | auroc_ci_high | pr_auc | brier | permutation_p_frozen_scores |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| naive_cv | log2 | zscore | immune | elasticnet | 0.647 | 0.580 | 0.421 | 0.809 | 0.585 | 0.246 | 0.129 |
| loco | log2 | zscore | immune | elasticnet | 0.588 | 0.641 | 0.407 | 0.755 | 0.602 | 0.296 | 0.194 |

Primary pooled AUROC gap (naive CV minus LOCO): 0.059 (naive 0.647, LOCO 0.588).

## Within-cohort discrimination

Pooled AUROC mixes patients from cohorts whose score distributions differ. Mean within-cohort AUROC asks only whether patients inside one cohort are ranked correctly.

| protocol | auroc | mean_within_cohort_auroc |
| --- | --- | --- |
| naive_cv | 0.647 | 0.580 |
| loco | 0.588 | 0.641 |

Across the ablation grid, median pooled LOCO AUROC is 0.599 and median mean-within-cohort LOCO AUROC is 0.627.

## Ablation

Highest LOCO AUROC settings:

| normalization | batch_method | feature_set | model | auroc | pr_auc | brier |
| --- | --- | --- | --- | --- | --- | --- |
| rank | zscore | immune | elasticnet | 0.610 | 0.617 | 0.265 |
| rank | none | immune | elasticnet | 0.610 | 0.617 | 0.265 |
| log2 | zscore | immune | elasticnet | 0.588 | 0.602 | 0.296 |
| log2 | none | immune | elasticnet | 0.588 | 0.602 | 0.296 |

Median LOCO AUROC across the ablation grid: 0.599. Median naive-minus-LOCO AUROC gap: 0.048.

## Held-out cohort performance

| auroc | pr_auc | brier | n | prevalence | cohort |
| --- | --- | --- | --- | --- | --- |
| 0.722 | 0.668 | 0.339 | 12 | 0.500 | FixA |
| 0.688 | 0.658 | 0.198 | 12 | 0.333 | FixB |
| 0.514 | 0.717 | 0.352 | 12 | 0.583 | FixC |

## Cross-cohort importance stability

Primary mean top-k Jaccard: 0.201. Primary mean Spearman correlation of importance: 0.396.

| fold_a | fold_b | jaccard_topk | spearman | n_shared |
| --- | --- | --- | --- | --- |
| FixA | FixB | 0.231 | 0.454 | 24 |
| FixA | FixC | 0.231 | 0.339 | 24 |
| FixB | FixC | 0.143 | 0.393 | 24 |

## Interpretation constraints

AUROC near 0.5 on a held-out cohort is a negative result, not a failed run. A positive naive-minus-LOCO gap is evidence that pooled preprocessing or cohort structure inflated the random cross-validation estimate. Bootstrap intervals and permutation p-values quantify uncertainty; they do not convert a small cohort into a clinical claim.

## Limitations

- Public cohorts differ in library preparation, abundance units, biopsy site, prior therapy, and the exact definition of response.
- Count matrices were converted to CPM within each sample; the Hugo matrix was used as deposited FPKM. Rank and training-fitted transforms are included because those units are not identical.
- Sample sizes are small. Held-out AUROC intervals are wide, and feature rankings are unstable when the biological signal is weak.
- The ComBat-style correction implemented here is a transparent location-and-scale adjustment, not the full empirical-Bayes ComBat model.
- Single-sample pathway scores are rank-based enrichment scores, not a full running-sum ssGSEA implementation.
- Frozen-score permutation tests ask whether the held-out predictions rank labels better than chance. They do not repeat model selection.

