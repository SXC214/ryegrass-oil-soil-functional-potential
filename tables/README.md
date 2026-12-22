# Supplementary tables

The six supplementary workbooks contain 36 data sheets. The README sheets and some category labels are in Chinese. See the [bilingual glossary](glossary.tsv) for translations of terms and short phrases. The R scripts use the original worksheet names. Curated English submission versions of Tables S1–S6 (with the Table S3 cell B2 and Table S4 cell B4 README errata below corrected) are provided as Supplementary Material with the manuscript; the original workbooks are retained here unchanged for exact reproducibility with the R scripts and `MANIFEST.tsv`.

## Corrections and interpretation

### Table S3 within-pot correlation

Use **0.0438** for the MetaCyc within-pot correlation. Cell B2 of the README sheet incorrectly reports 0.1235. All 1,349 pathway rows in cells Y5895–Y7243 of `All71_results` and the [model summary](../functional/reference/model_run_summary.tsv) give the full estimate of 0.0437904618034322. The KO estimate is 0.0984877816081707.

### Table S3 sensitivity checks

Six KOs fail the strict filter, leaving six of seven sensitivity checks available for each of their 426 rows. The field `sensitivity_not_retained` counts nonfinite estimates among the checks performed, so it can read zero even when a KO failed the strict filter. Interpret `n_sensitivity_checks`, `robust_significant`, and `robustness_status` together. The [functional analysis guide](../functional/README.md) describes the filters and robustness criteria.

### Table S3 contrasts for Figure 3

Each M contrast compares the planting × time interaction under an amendment with the same interaction in the unamended control. The [Figure 3 script](../figures/figures2_to_4.R) selects all 12 contrasts from `All71_results`. The 11 rows in `Key_M_interactions` omit one reference contrast. Row 3505 of `All71_results` gives K03381 (*catA*), `M_HB150_vs_none`, with q ≈ 0.0687.

### Table S4 source rankings and rounding

Cell B4 of the README sheet calls the selection field `selected`. Its name in `FigS5_source_members` is `top5_selected`. Figure S5 ranks lineages by their mean contribution across eight cells for each KO. Figure S4 panels A–D rank lineages by the absolute value of their arithmetic contribution to M in `HB150_M_4KO_ranked`. These rankings can yield different top five lineages.

The Figure 5 summary rounds contribution differences and the endpoints of the leave-one-pot-out ranges to six decimal places.

## Worksheet index

Row counts exclude the header.

| Table | Sheet | Rows | Columns | Contents |
|---|---|---:|---:|---|
| [S1](TableS1_sample_metadata_NSTI.xlsx) | `Sample_metadata` | 72 | 11 | Treatment coding and sample metadata |
| [S1](TableS1_sample_metadata_NSTI.xlsx) | `Weighted_NSTI_samples` | 72 | 6 | Sample-level weighted NSTI |
| [S1](TableS1_sample_metadata_NSTI.xlsx) | `Weighted_NSTI_summary` | 2 | 6 | Weighted NSTI by sampling day |
| [S1](TableS1_sample_metadata_NSTI.xlsx) | `Weighted_NSTI_cells` | 24 | 13 | Weighted NSTI by treatment and sampling day |
| [S1](TableS1_sample_metadata_NSTI.xlsx) | `Weighted_NSTI_paired` | 36 | 11 | Paired changes in weighted NSTI |
| [S2](TableS2_candidate_mapping.xlsx) | `KO_screening` | 151 | 19 | KO annotation and candidate screening |
| [S2](TableS2_candidate_mapping.xlsx) | `Pathway_screening` | 43 | 19 | MetaCyc pathway annotation and screening |
| [S2](TableS2_candidate_mapping.xlsx) | `Pathway_reaction_KO` | 568 | 14 | Pathway–reaction–EC–KO mapping |
| [S3](TableS3_all71_functional_results.xlsx) | `All71_results` | 7,242 | 39 | Estimates, uncertainty, FDR, and robustness across 71 contrasts |
| [S3](TableS3_all71_functional_results.xlsx) | `Contrast_definitions` | 71 | 10 | Contrast definitions and expressions |
| [S3](TableS3_all71_functional_results.xlsx) | `Planting_counts_by_cond` | 24 | 8 | Number of planting effects by support level |
| [S3](TableS3_all71_functional_results.xlsx) | `Key_M_interactions` | 11 | 39 | Selected M contrasts shown in Fig. 3 |
| [S3](TableS3_all71_functional_results.xlsx) | `Key_dose_contrasts` | 10 | 7 | Selected dose contrasts shown in Fig. 4 |
| [S4](TableS4_genus_source_contributions.xlsx) | `Summary_Figure5_sources` | 23 | 8 | Arithmetic contrasts in predicted contributions and leave-one-pot-out ranges |
| [S4](TableS4_genus_source_contributions.xlsx) | `HB150_M_4KO_ranked` | 3,240 | 34 | Ranked contributions to M for four KOs under HB150 |
| [S4](TableS4_genus_source_contributions.xlsx) | `FigS5_source_members` | 3,240 | 6 | Top five lineages and remaining sources for Fig. S5 |
| [S4](TableS4_genus_source_contributions.xlsx) | `Target_genus_KO_by_treatment` | 816 | 19 | Target genera by treatment and day for 17 core KOs |
| [S4](TableS4_genus_source_contributions.xlsx) | `Target_genus_KO_time_changes` | 64 | 47 | Temporal changes in contributions to K00496 and K05550 |
| [S4](TableS4_genus_source_contributions.xlsx) | `Core17_KO_M_overview` | 9 | 11 | Selected M contrasts and membership in the core set |
| [S4](TableS4_genus_source_contributions.xlsx) | `FigS5_display_cells` | 192 | 15 | Means for display groups in Fig. S5 |
| [S4](TableS4_genus_source_contributions.xlsx) | `FigS5_display_samples` | 576 | 15 | Per-sample contributions by display group in Fig. S5 |
| [S4](TableS4_genus_source_contributions.xlsx) | `FigS5_all_lineage_cells` | 25,920 | 18 | Cell means for all 810 lineages in Fig. S5 |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `Network_context_summary` | 8 | 27 | Target genera in amendment-specific networks on day 150 |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `Candidate80_nodes_key` | 80 | 9 | Candidate lineage identifiers |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `Network_summary` | 96 | 24 | Summary of amendment-specific and pooled networks |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `Target_nodes_metrics` | 96 | 27 | Eligibility and node metrics for target genera |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `Target_edges_BH_guard` | 20 | 17 | Edges passing `BH_guard` in pooled reference networks |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `LOPO_target_nodes` | 480 | 27 | Target-node metrics after omitting one pot at a time |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `LOPO_target_edge_ret` | 2,424 | 14 | Edge retention after omitting one pot at a time |
| [S5](TableS5_cooccurrence_network_summary.xlsx) | `Core_KO_network_coverage` | 8 | 13 | Source coverage for K05550 in HB and K00496 in PHB networks |
| [S6](TableS6_chemistry_associations.xlsx) | `All8_regression_models` | 8 | 18 | Eight adjusted regressions and joint BH correction |
| [S6](TableS6_chemistry_associations.xlsx) | `Sensitivity_analyses` | 40 | 18 | Sensitivity analyses for adjusted slopes |
| [S6](TableS6_chemistry_associations.xlsx) | `Adjusted_scatter_data` | 216 | 7 | Adjusted coordinates for all eight models, including the four plotted in Fig. S7 |
| [S6](TableS6_chemistry_associations.xlsx) | `Influence_diagnostics` | 216 | 16 | Regression and influence diagnostics |
| [S6](TableS6_chemistry_associations.xlsx) | `Leave_one_pot_out` | 216 | 7 | Slopes after each pot omission |
| [S6](TableS6_chemistry_associations.xlsx) | `Leave_one_pot_summary` | 8 | 16 | Ranges and sign changes across pot omissions |
