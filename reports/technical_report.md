# Cross-cohort generalisation and leakage benchmark for transcriptomic response models

**Primary analysis:** real public melanoma cohorts.  
**Companion analysis:** synthetic multi-cohort benchmark, reported separately and not used as patient evidence.

## 1. Research question

Published transcriptome models of anti-PD-1 response are often scored by random cross-validation after the expression matrix has already been normalised, filtered, or batch-adjusted. That workflow can reward cohort structure and preprocessing leakage as if they were transferable biology.

This benchmark asks two questions.

1. How large is the gap between naive random cross-validation with global preprocessing and leave-one-cohort-out (LOCO) validation in which normalisation, gene filtering, scaling, and batch handling are fit on training cohorts only?
2. Which normalisation, batch, feature, and model choices still rank responders above non-responders inside a held-out cohort?

The primary model was fixed before the real-cohort run: log2 abundance, training-set z-scoring, a curated immune/checkpoint/interferon gene set, and elastic-net logistic regression. Other settings are ablations, not a second primary analysis.

## 2. Datasets

Four public melanoma cohorts were downloaded and harmonised in this environment. No controlled-access dbGaP files were used. Samples are pre-treatment biopsies, collapsed to one expression profile per patient when a patient had more than one pre-treatment library.

| Cohort | Source | Patients | Responders | Non-responders | Label rule used here |
| --- | --- | ---: | ---: | ---: | --- |
| Hugo 2016 | GEO GSE78220 | 26 | 14 | 12 | Complete or partial response vs progressive disease |
| Riaz 2017 | GEO GSE91061 | 49 | 10 | 39 | PRCR vs stable or progressive disease; unknown response excluded |
| Gide 2019 | ENA PRJEB23709; Cancer Cell Tables S1 | 41 | 22 | 19 | Paper rule: CR/PR or SD with PFS > 182.5 days vs PD or SD with PFS ≤ 182.5 days |
| Auslander 2018 | GEO GSE115821 | 6 | 2 | 4 | GEO response R vs NR; pre-treatment samples whose regimen includes anti-PD-1 |

Total: 122 patients. The combined matrix contains 83,572 gene symbols in the union and 15,957 symbols observed in every cohort. LOCO gene availability is decided from training cohorts only. A training gene absent from the held-out cohort is filled with zero after that choice.

Abundance units are not identical. Hugo values are the deposited FPKM matrix. Riaz, Gide, and Auslander count matrices were converted to counts per million within each sample. Rank, quantile, and training-fitted scaling are included because CPM and FPKM are not the same measurement.

Gide combination-therapy samples were excluded so that the Gide cohort matches the anti-PD-1 monotherapy question. Auslander is retained as a fourth public cohort, but six patients and two responders cannot support a stable AUROC. Its held-out scores are reported and not treated as a decisive external validation.

A deterministic fixture and a synthetic four-cohort generator are included for offline tests. Those matrices are simulated. They are not patient RNA-seq.

## 3. Methods

### 3.1 Validation protocols

**Naive cross-validation.** Gene availability, the abundance transform, scaling or batch moments, and highly variable gene selection are fit on the pooled matrix. Patient-stratified folds are then drawn from the already transformed features. Held-out patients therefore influence the preprocessing of their own test fold.

**LOCO.** One cohort is held out. The transformer, gene filter, and feature selection are fit on the other cohorts. The held-out cohort is transformed with frozen training statistics. The inductive batch adjustment does not estimate a mean or variance from the held-out cohort.

A runtime audit mutates held-out expression and checks the fitted state. On the real matrix, the LOCO training transform and fitted state were unchanged, and the naive global fit changed. The same pattern is enforced by unit tests.

### 3.2 Ablation matrix

- Normalisation: log2(x+1), within-sample rank percentile, quantile mapping to a training reference.
- Batch handling: none; gene-wise z-scoring fit on training samples; a ComBat-style location-and-scale adjustment fit on training cohorts only.
- Features: highly variable genes selected on the training fold; a fixed immune signature; rank-based single-sample pathway scores for interferon response, cytolytic activity, antigen presentation, checkpoint genes, and a T-cell-inflamed set.
- Models: elastic-net logistic regression, random forest, histogram gradient boosting, and a one-hidden-layer multilayer perceptron. The MLP inputs are standardised on the training fold, and the network is fit with L-BFGS until the optimiser converges.

The pathway score is a within-sample rank enrichment score. It is not a full running-sum ssGSEA implementation. The batch adjustment is a transparent location-and-scale correction, not empirical-Bayes ComBat.

### 3.3 Metrics

Pooled AUROC, PR-AUC, and Brier score are computed on out-of-fold predictions. Bootstrap percentile intervals use 1,000 resamples. Frozen-score permutation p-values use 500 label permutations and test whether the saved scores rank the observed labels better than chance. They do not repeat model selection.

Pooled LOCO AUROC can fall even when each held-out cohort is ranked reasonably well, because score distributions differ across cohorts. Mean within-cohort AUROC is therefore reported beside pooled AUROC. Within-cohort AUROC asks whether patients inside one held-out cohort are ordered correctly. It does not ask whether a single probability threshold transfers.

Cross-cohort stability uses the top 20 features by absolute importance in each LOCO training fit. Pairwise Jaccard overlap and Spearman correlation of the importance vectors are averaged across held-out cohorts.

## 4. Real-cohort results

### 4.1 Primary model

| Protocol | Pooled AUROC | 95% bootstrap CI | Mean within-cohort AUROC | PR-AUC | Brier | Permutation p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Naive CV | 0.717 | 0.618–0.804 | 0.629 | 0.576 | 0.217 | 0.002 |
| LOCO | 0.440 | 0.337–0.548 | 0.577 | 0.373 | 0.291 | 0.880 |

The pre-specified model looks useful under naive cross-validation and fails the pooled LOCO test. The pooled LOCO AUROC is below 0.5, the bootstrap interval includes 0.5, and the permutation test does not reject chance ranking of the pooled scores (p = 0.880). The naive-minus-LOCO pooled gap is 0.277.

Within-cohort LOCO AUROC is less extreme than the pooled number:

| Held-out cohort | n | LOCO AUROC |
| --- | ---: | ---: |
| Gide 2019 | 41 | 0.706 |
| Auslander 2018 | 6 | 0.625 |
| Riaz 2017 | 49 | 0.567 |
| Hugo 2016 | 26 | 0.411 |

Mean within-cohort LOCO AUROC is 0.577. The same model under naive CV has mean within-cohort AUROC 0.629, a gap of 0.052. Hugo is the failure cohort: the primary model ranks Hugo patients poorly even inside that cohort. Gide is the only held-out cohort on which the primary model ranks patients clearly above chance. Auslander AUROC is unstable at n = 6.

The calibration curve for the primary LOCO scores does not follow the diagonal. Brier score worsens from 0.217 under naive CV to 0.291 under LOCO. A model can retain some within-cohort ranking and still be unusable as a transported probability.

![Primary naive versus LOCO AUROC](../results/real/figures/naive_vs_loco_auroc.png)

![Primary calibration](../results/real/figures/calibration_primary.png)

![Primary held-out cohort AUROC](../results/real/figures/loco_per_cohort.png)

### 4.2 What the pooled gap does and does not show

Across the 108-setting ablation grid, median pooled AUROC was 0.630 under naive CV and 0.441 under LOCO. The median pooled gap was 0.173, and 91% of settings had a positive pooled gap.

The within-cohort comparison is different. Median mean-within-cohort AUROC was 0.555 under naive CV and 0.574 under LOCO. The median within-cohort gap was −0.002. On these cohorts, global preprocessing inflates the pooled random-split AUROC much more than it inflates ranking inside a cohort.

That distinction matters for interpretation. A large pooled gap is evidence that scores from different cohorts are not on a common scale, and that naive cross-validation hides the problem by mixing cohorts inside every fold. It is not, by itself, proof that every within-cohort ranking was created by leakage. Both numbers are required.

![Pooled versus within-cohort LOCO AUROC](../results/real/figures/pooled_vs_within_cohort.png)

### 4.3 Ablation

Median mean-within-cohort LOCO AUROC by factor:

| Factor | Level | Median within-cohort LOCO AUROC |
| --- | --- | ---: |
| Feature set | Pathway scores | 0.590 |
| Feature set | Highly variable genes | 0.578 |
| Feature set | Curated immune genes | 0.493 |
| Batch handling | Inductive location-scale | 0.582 |
| Batch handling | None | 0.579 |
| Batch handling | Training z-score | 0.541 |
| Normalisation | log2 | 0.578 |
| Normalisation | Rank | 0.571 |
| Normalisation | Quantile | 0.558 |
| Model | Elastic net | 0.583 |
| Model | Histogram gradient boosting | 0.574 |
| Model | Random forest | 0.555 |
| Model | MLP | 0.543 |

The curated immune signature, which was the primary feature set, had the weakest median transfer. Pathway scores were the most stable feature representation on the within-cohort metric. Several log2 immune-gene tree models had pooled LOCO AUROC near 0.31–0.34, worse than chance ranking of the pooled scores.

The highest pooled LOCO AUROC was 0.709 for quantile normalisation, no batch adjustment, highly variable genes, and histogram gradient boosting. Its mean within-cohort AUROC was 0.685, and its Brier score was 0.228. The highest mean within-cohort LOCO AUROC was 0.739 for log2 normalisation, inductive location-scale adjustment, highly variable genes, and histogram gradient boosting. That setting's pooled AUROC was only 0.416, and its Brier score was 0.402. Its held-out AUROCs were Auslander 1.000, Riaz 0.697, Hugo 0.631, and Gide 0.629. The Auslander value is not interpretable at n = 6, and it raises the mean within-cohort score. The strongest converged MLP setting was rank normalisation, training z-scoring, pathway scores, and an MLP, with mean within-cohort AUROC 0.737 and pooled AUROC 0.634. Its held-out AUROCs were Riaz 0.821, Gide 0.715, Auslander 0.875, and Hugo 0.539.

These top settings were identified after the ablation was run. They are descriptive. They are not a new pre-registered primary result, and the grid is large relative to 122 patients.

![LOCO ablation heatmap](../results/real/figures/ablation_loco_auroc.png)

### 4.4 Feature stability

For the primary elastic-net immune model, mean top-20 Jaccard overlap across LOCO training fits was 0.767 and mean Spearman correlation of coefficients was 0.561. Overlap of the selected immune genes is partly built in, because the candidate list is fixed. The moderate Spearman correlation says the coefficient ranking is only partly preserved when the training cohorts change. Hugo and Riaz importance vectors had Spearman correlation 0.407.

![Primary importance stability](../results/real/figures/biomarker_stability.png)

## 5. Synthetic companion run

The synthetic benchmark contains four cohorts of 36 samples, a shared immune signal, cohort batch shifts, and a confounder module whose association with response is positive in two cohorts, absent in one, and reversed in one. It is a software and design control.

On that simulated matrix, the same primary model again failed to transfer: naive pooled AUROC 0.492 and LOCO pooled AUROC 0.444. Pathway-score models did better. The highest synthetic pooled LOCO AUROC was 0.692 for quantile normalisation, training z-scoring, pathway scores, and a random forest. The synthetic run shows that the pipeline can recover a rank-based signal when that signal is present, and that the pre-specified elastic-net immune model is not guaranteed to do so. It does not estimate clinical performance.

## 6. Failure modes

1. **Pooled optimism.** Naive CV AUROC of 0.717 for the primary model did not survive pooled LOCO evaluation.
2. **Score shift across cohorts.** Mean within-cohort LOCO AUROC was 0.577 while pooled LOCO AUROC was 0.440. Transporting a probability cutoff is a harder problem than ranking patients inside one cohort.
3. **Cohort-specific failure.** Hugo 2016 was poorly ranked by the primary model (AUROC 0.411). The highest within-cohort ablation ranked Hugo at 0.631, but that setting's pooled LOCO AUROC was 0.416.
4. **Signature transfer failure.** The curated immune gene set had median within-cohort LOCO AUROC 0.493 across the grid.
5. **Small external cohort.** Auslander contributes six pre-treatment anti-PD-1 patients after replicate collapse. Any AUROC on that fold is descriptive only.
6. **Label heterogeneity.** Stable disease is absent from Hugo, treated as non-response in Riaz, and split by progression-free survival in Gide. Harmonisation cannot remove that clinical difference.

## 7. Limitations

- The cohorts differ in assay, abundance unit, prior therapy, biopsy site, and response definition.
- Count matrices were converted to CPM; Hugo was analysed from deposited FPKM. Residual unit effects can remain after the tested transforms.
- 122 patients and four cohorts are enough to expose a validation failure. They are not enough to nominate a clinical biomarker.
- Ablation maxima are selected on the same LOCO scores used to describe them.
- Permutation tests use frozen scores.
- The batch correction and pathway scores are simplified, auditable versions of ComBat and ssGSEA.
- No claim is made that these models predict immunotherapy benefit for a new patient.

## 8. Reproducibility

```bash
pip install -e ".[dev,app]"
pytest -q
xcohort demo
xcohort fetch --raw-dir data/raw
xcohort benchmark --config configs/real.yaml
xcohort benchmark --config configs/synthetic.yaml
```

Real-cohort tables and figures are in `results/real/`. Synthetic tables and figures are in `results/synthetic/`. The local viewer is `streamlit run app/streamlit_app.py`. `xcohort report` writes a generated table summary; this narrative report is maintained separately in `reports/technical_report.md`.

## 9. Conclusion

On these public melanoma cohorts, the pre-specified immune elastic-net model achieved naive cross-validation AUROC 0.717 and LOCO pooled AUROC 0.440. The pooled drop is large. Part of that drop is loss of a common score scale across cohorts: mean within-cohort LOCO AUROC was 0.577, and Hugo remained poorly ranked by the primary model. Pathway scores transferred better than the curated immune gene list. The highest within-cohort ablation still had pooled LOCO AUROC 0.416, so within-cohort ranking did not produce a transported score. The practical conclusion is methodological. Random cross-validation after global preprocessing is not evidence that a transcriptomic response model will rank or calibrate patients in an unseen cohort.
