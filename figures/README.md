# Reproducing the figures and Table 1

Follow the [reproduction guide](../docs/REPRODUCTION.md) to install the required software. Run all commands from the repository root.

```sh
Rscript --vanilla figures/render_all.R
```

The [rendering script](render_all.R) prepares the data for Table 1 and exports all 12 figures as PDFs and 600 dpi PNGs in `generated/figures/`. It compares each PNG with its [reference checksum](../metadata/figure_reference.tsv) and records the results in `generated/qa/rendered_png.tsv`.

## Figure and table index

The scripts use supplementary workbooks and archived matrices. They retain the reported P values and show the selected contrasts even when they fall short of the false discovery rate (FDR) threshold. Figure and workbook numbers follow separate sequences.

| Item | Input and calculation | R script |
|---|---|---|
| Table 1 | Counts of robust positive and negative planting effects and the number tested by condition, day, and feature type | [supplement_data.R](supplement_data.R) |
| Figure 1 | Reaction steps and time contrasts from Tables S2 and S3 | [figure1.R](figure1.R) |
| Figure 2 | 288 selected observations, 96 cell summaries, and 48 planting contrasts | [figures2_to_4.R](figures2_to_4.R) |
| Figure 3 | Nine robust M contrasts and three reference contrasts from the full results in Table S3 | [figures2_to_4.R](figures2_to_4.R) |
| Figure 4 | Dose contrasts and sample-level abundances of candidate KOs | [figures2_to_4.R](figures2_to_4.R) |
| Figure 5 | KO totals, mean source contributions by cell, and ranges after omitting both samples from each pot in turn | [figure5.R](figure5.R) |
| Figure S1 | 240 simple planting effects across 20 process nodes | [figuresS1_S3.R](figuresS1_S3.R) |
| Figure S2 | 48 observations paired by pot and 16 arithmetic means for K05550 and K00496 | [figureS2.R](figureS2.R) |
| Figure S3 | 101 dose and interaction contrasts, plus a separate file with all 102 PHB planting × dose × time contrasts | [figuresS1_S3.R](figuresS1_S3.R) |
| Figure S4 | 23 lineage contributions and their leave-one-pot-out ranges | [figureS4.R](figureS4.R) |
| Figure S5 | 77,760 sample-level records, 576 sample-level group summaries, and 192 cell summaries | [redraw_FigureS5.R](../sources/supplementary_data/redraw_FigureS5.R) |
| Figure S6 | Two target genera and 15 direct edges meeting the nominal threshold across four networks on day 150 | [figureS6.R](figureS6.R) |
| Figure S7 | Eight adjusted slopes and 90 observations across four scatterplots | [figureS7.R](figureS7.R) |

## Individual figures

For Table 1 and Figures S1–S4, first prepare the [supplementary source tables](supplement_data.md).

```sh
Rscript --vanilla figures/supplement_data.R
```

Run the script listed in the index with `Rscript --vanilla`, for example `Rscript --vanilla figures/figureS2.R`. A shared script draws all the figures listed for it.

Figure S5 uses a separate output directory.

```sh
Rscript --vanilla sources/supplementary_data/redraw_FigureS5.R generated/FigureS5
```

When you run `render_all.R`, it also copies the Figure S5 PNG and PDF into `generated/figures/`.
