# Source data for Table 1 and Figures S1–S4 and S7

Install R, **data.table**, and **readxl**, then run the [extraction script](supplement_data.R) from the repository root.

```sh
Rscript figures/supplement_data.R
```

The script writes ten UTF-8 tab-separated files to `generated/supplement/`. It checks identifiers, counts, and panel assignments and preserves the fitted estimates and adjusted P values.

The inputs are [Table S3](../tables/TableS3_all71_functional_results.xlsx), [Table S4](../tables/TableS4_genus_source_contributions.xlsx), [Table S6](../tables/TableS6_chemistry_associations.xlsx), [sample metadata](../metadata/samples.tsv), the [candidate KO matrix](../metadata/KO_candidate_CPM_matrix.tsv), and [sample-level source contributions](../sources/Source_NSTI/inputs/archive_comparison.tsv.gz).

## Output files

| File | Rows | How to read it |
|---|---:|---|
| `Table1.tsv` | 6 | Treatments in display order for days 60 and 150. Each cell gives the total number of robust contrasts followed by the positive and negative counts in parentheses, in that order. |
| `Table1_counts.tsv` | 24 | Counts for all 1,224 planting contrasts by amendment condition, day, and feature type. The script checks these counts against `Planting_counts_by_cond`. A feature can contribute to multiple cells. |
| `FigureS1.tsv` | 240 | Twelve planted-minus-unplanted contrasts for each of 17 KOs and three pathways, regardless of statistical support. The 17 KOs differ from the core set of 17 used in the source analysis. |
| `FigureS2_samples.tsv` | 48 | Observations of K05550 in the control and HB150 and of K00496 in the control and PHB500. Within each panel, lines connect observations with the same `pot_id`. |
| `FigureS2_means.tsv` | 16 | Arithmetic means of predicted CPM across three pots per day and planting status in each panel. The model uses log-transformed values. |
| `FigureS3.tsv` | 101 | Panels A and B show 30 and 60 HB contrasts, respectively. Panel C shows all eight robust PHB planting × dose × time interactions. Panel D shows two direct dose contrasts in planted pots and one planting × dose interaction for K00496. |
| `FigureS3_all_PHB_PDT.tsv` | 102 | All 83 KO and 19 pathway contrasts evaluated for panel C, including those without statistical support. The field `displayed_in_panel_C` identifies the plotted subset. |
| `FigureS4.tsv` | 23 | Panels A–D show the five largest contributions by absolute magnitude to each KO’s interaction contrast. Panel E shows the planting × time contrast within PHB500. Panel F shows HB350 minus HB150 in planted pots on day 60. |
| `FigureS7_models.tsv` | 8 | Slopes, pointwise 95% HC3 confidence intervals, and q values from the four primary TPH models and four primary organic acid models. Slopes have different units in panels A and B. |
| `FigureS7_scatter.tsv` | 90 | Adjusted coordinates for CF01, CF05, CF07, and CF08 in panels C–F, respectively. Each line passes through the origin with the slope from the corresponding model. CF08 includes the high-leverage pot `E1_T1_3`. |

## Reading Figures S1 and S3

The field `sheet_row` gives the Excel row in `All71_results`. Row numbers run from top to bottom and column numbers from left to right. Filled circles indicate support across all checks. Open circles indicate q < 0.05 in the main model with incomplete support across checks. Unmarked cells have q ≥ 0.05 in the main model.

## Interpreting the ranges in Figure S4

Each range spans the smallest and largest contribution differences across 36 leave-one-pot-out calculations. It measures sensitivity to omitting a pot. The analysis includes no genus-level hypothesis tests.

For panels A–D, the script reads the full-precision values from the ranked contributions in Table S4. For panels E and F, it omits both samples from each pot in turn, averages the remaining contributions within each cell, and reapplies the signed contrasts. Every estimate and range endpoint must differ from the six-decimal summary in Table S4 by less than 0.000000501 CPM.
