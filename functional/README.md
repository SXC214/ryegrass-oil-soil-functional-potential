# Predicted functional abundance across 71 contrasts

The analysis covers 71 contrasts for 83 KEGG Orthology groups (KOs) and 19 MetaCyc pathways in 36 pots sampled on days 60 and 150. Each planting × amendment combination has three independent pots. Each day corresponds to a separate sequencing run, so time effects may include run effects.

## Check Tables S1–S3

Run all commands from `functional/`. Verification requires **data.table**, **readxl** and **digest**. See [environment.tsv](environment.tsv) for package versions and sources.

```sh
Rscript verify.R
```

This read-only check parses the scripts, verifies nine file hashes and reconstructs normalization and filtering without fitting models.

| Workbook | What the script checks |
|---|---|
| [Table S1](../tables/TableS1_sample_metadata_NSTI.xlsx) | Sample metadata, pot pairs and sample-weighted nearest sequenced taxon index (NSTI) for all 72 samples |
| [Table S2](../tables/TableS2_candidate_mapping.xlsx) | Screening statistics, filter membership and selection decisions for 151 KOs and 43 pathways |
| [Table S3](../tables/TableS3_all71_functional_results.xlsx) | Signed coefficients for all 71 contrasts and 25 fields in all 7,242 rows of `All71_results`, matched by feature type, feature ID and contrast ID |

The script also checks the candidate CPM matrices in `../metadata/` when present. Identifiers and status labels must match exactly. The numerical tolerance for archived results is 10⁻¹⁰ × max(1, |reference value|).

**Table S3 correction.** The MetaCyc within-pot correlation is **0.0437904618034322** in the [model summary](reference/model_run_summary.tsv) and all 1,349 pathway rows. The workbook overview (README, cell B2) incorrectly reports 0.1235.

## Refit the models

The reference analysis used R 4.4.3 on 64-bit Windows. Fitting requires **data.table**, **limma**, **statmod**, **nlme** and **emmeans**.

```sh
Rscript run_analysis.R
Rscript verify.R --results
```

[run_analysis.R](run_analysis.R) rebuilds the model using all background features from four prediction matrices. The original analysis reused a cached fit. The script stops if `results/` already exists. It writes the complete table to `results/tables/complete_main_results_7242.tsv`, intermediate data and candidate CPM matrices to `results/data/`, and diagnostics, warnings and session information to `results/qa/`.

The second command repeats the archive checks and compares the new table with Table S3 at 10⁻⁷ × max(1, |reference value|). Software versions and convergence tolerances can affect estimates and break ties between influential pots. The reconstructed matrices, denominators, feature sets and contrast coefficients matched the original inputs exactly. The full model, sensitivity analyses and leave-one-pot-out fits have not been independently rerun.

## Inputs and normalization

| File | Contents |
|---|---|
| [sample_metadata.tsv](inputs/sample_metadata.tsv) | Planting status (0 unplanted, 1 planted), dose in mg per pot and treatment. `none` denotes the unamended control. |
| [sample_NSTI.tsv](inputs/sample_NSTI.tsv) | Sample-weighted NSTI from the prediction step. No samples were excluded by NSTI. |
| [predicted_matrices.rds](inputs/predicted_matrices.rds) | A gzip-compressed list of four matrices with 36 samples each. `KO_60` and `KO_150` contain 7,766 and 7,788 rows. `MetaCyc_60` and `MetaCyc_150` contain 442 and 443 rows. |
| [KO candidates](inputs/KO_candidates.tsv) and [pathway candidates](inputs/MetaCyc_candidates.tsv) | Fixed annotations and biological screening decisions. Only `include` entries qualify for testing. Other features can contribute to model estimation. |
| [Contrast registry](inputs/contrast_registry_71.tsv) and [coefficient matrix](inputs/contrast_matrix_71.tsv) | Definitions, exploratory status and 24 × 71 signed coefficients |
| [Reference results](reference/complete_main_results_7242.tsv.gz) | Archived results for verification. Read with `read.delim("reference/complete_main_results_7242.tsv.gz")`. |

[prepare.R](prepare.R) calculates predicted counts per million (CPM) using each sample’s full total for the feature type. It retains rows present in both day-specific matrices without imputing missing rows as zeros. The primary filter requires ≥12 nonzero samples, mean CPM ≥1 and variance of log₂(CPM + 1) > 10⁻¹². The resulting background contains 5,700 KOs and 414 pathways.

Sequence processing, functional prediction, NSTI calculation and pathway–reaction mapping precede this analysis. Predicted relative abundance alone cannot establish gene expression, enzyme activity or substrate assimilation.

## Models and contrast directions

For each feature type, limma fits 24 cell means on the log₂(CPM + 1) scale, blocking by pot. It estimates the consensus within-pot correlation with `duplicateCorrelation(trim = 0.15)` and applies `contrasts.fit` and `eBayes(trend = TRUE, robust = TRUE)`. Confidence intervals are pointwise 95% intervals.

Use **`q`** for Benjamini–Hochberg (BH) adjustment across 5,893 KO tests and 1,349 pathway tests separately. In the raw limma export, `adj.P.Val` duplicates the unadjusted P value because per-contrast adjustment is disabled.

| Contrast | Count | Direction |
|---|---:|---|
| P | 12 | Planted minus unplanted at the same time and amendment condition |
| D | 16 | Higher minus lower dose of the same material |
| T | 12 | Day 150 minus day 60 |
| PD | 8 | P at the higher dose minus P at the lower dose |
| PT | 6 | P on day 150 minus P on day 60 |
| DT | 8 | T at the higher dose minus T at the lower dose |
| PDT | 4 | PT at the higher dose minus PT at the lower dose |
| M | 5 | PT under the amendment minus PT in the unamended control |

The five M contrasts were defined after earlier analyses and are exploratory.

## Sensitivity and robustness

The analysis includes seven sensitivity checks.

- Pseudocounts of 0.1 and 10, and a denominator restricted to shared features.
- Lenient (≥6 nonzero samples, mean CPM ≥0.1) and strict (≥24, mean CPM ≥5) filters. A third filter (≥6 at either time, mean CPM ≥1) selects the same features as the primary filter and reuses its results. All retain the variance threshold.
- Feature-specific generalized least squares with compound symmetry and day-specific residual variances.

Each setting applies BH adjustment to all 71 contrasts across eligible candidates within each feature type. Robust findings require q < 0.05 and consistent directions in the primary analysis and all seven checks, with no sign reversal in 36 leave-one-pot-out fits. Each fit omits both samples from one pot and retains the full-data correlation.

Six KOs fail the strict filter and have only six checks. Read `n_sensitivity_checks`, `robust_significant` and `robustness_status` together. Table S3’s `sensitivity_not_retained` (archived as `sensitivity_missing`) counts available checks with a nonfinite effect or q value.
