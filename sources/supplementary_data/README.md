# Figure S5. Lineage contributions to four predicted KOs

Figure S5 shows *benB/xylY* (K05550), *catB* (K01856), *catC* (K03464) and *pcaD* (K01055) in 12 pots sampled on days 60 and 150. The two amendment conditions (unamended and HB150), two planting states (P0, unplanted and P1, planted) and two dates define eight treatment cells with three pots each.

## Rebuild the figure

Run the following command from `sources/`. The [package list](R_packages.tsv) gives the recorded versions. PDF export requires R with Cairo support.

```sh
Rscript --vanilla supplementary_data/redraw_FigureS5.R FigureS5_redraw
```

[redraw_FigureS5.R](redraw_FigureS5.R) calculates the plotted values from sample-level lineage amounts and denominators. It checks them against the archived plotting means and [Table S4](../../tables/TableS4_genus_source_contributions.xlsx). The command writes the following files to `FigureS5_redraw/`. Change the directory argument to preserve earlier results.

| Output | Contents |
|---|---|
| `FigureS5_redraw.pdf` and `FigureS5_redraw.png` | Eight panels in PDF and 600 dpi PNG formats. |
| `FigureS5_rebuilt_cells.tsv` | Means and sample standard deviations for 192 plotted groups. |
| `FigureS5_numeric_QA.tsv` | Maximum absolute differences and tolerances for the numerical checks. |
| `FigureS5_rendered_panels.tsv` | Facet, bar and segment counts for each panel. |
| `sessionInfo.txt` | R version, platform and loaded packages. |

## Source files

| File | Contents |
|---|---|
| [FigS5_all_lineage_samples.tsv.gz](FigS5_all_lineage_samples.tsv.gz) | All 77,760 combinations of 24 samples, four KOs and 810 lineages, including zeros. |
| [FigS5_selected_sources.tsv](FigS5_selected_sources.tsv) | Five lineages per KO, their ranks and their mean contribution CPM across the eight cells. |
| [FigS5_source_colors.tsv](FigS5_source_colors.tsv) | Labels and colors by lineage ID. |
| [FigS5_plot_reference.tsv](FigS5_plot_reference.tsv) | Archived means for both plotted measures in all 192 groups. |
| [FigS5_numerical_checks.tsv](FigS5_numerical_checks.tsv) | Numerical results from the original checks. |
| [validate_categorical_palette.R](validate_categorical_palette.R) | Checks that each displayed category has a unique color. |

## Fields and calculations

`sample_id` identifies each observation. `pot_id` links the two observations from the same pot. `cell_id` combines `day`, `planting` and `condition`. The fields `KO`, `gene` and `role` describe the predicted target and its analysis group. Each `source_id` identifies a six-rank `genus_lineage`, including taxa unresolved at the genus level.

For each sample, `amount` is the predicted contribution of one lineage to a KO. The left panels show the mean within-KO fraction (`amount / total_KO`) as a percentage. The right panels show mean contribution CPM (`10^6 × amount / full_total`), where `full_total` sums the complete KO profile for that sample.

For each KO, the script ranks lineages by mean contribution CPM across all eight cells, checks the top five against the archived selection and displays those five in every cell. The `HB150_M_4KO_ranked` worksheet in Table S4 uses the absolute interaction contrast for its ranking.

The script sums the remaining 805 lineages within each sample to form “Other.” It then calculates means and sample standard deviations across the three pots in each cell.

## Validation

The script checks four worksheets in Table S4. It maps `full_lineage` in the membership worksheet to `genus_lineage` in memory, leaving the workbook unchanged.

| Worksheet | Rows checked |
|---|---:|
| `FigS5_source_members` | 3,240 |
| `FigS5_display_samples` | 576 |
| `FigS5_display_cells` | 192 |
| `FigS5_all_lineage_cells` | 25,920 |

Each of the eight panels contains four facets, eight bars and 48 segments. The script compares each segment height with its archived mean. Font rendering can vary across systems.
