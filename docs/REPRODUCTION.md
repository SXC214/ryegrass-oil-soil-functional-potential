# Reproducing the analyses

Run the commands below from the repository root. The scripts use local files. You can check the archived results and draw all figures without refitting the models.

## R environment

We tested the scripts with R 4.4.3 on 64-bit Windows using UTF-8 and Cairo graphics. See the [software versions](../metadata/software_versions.tsv), [model dependencies](../functional/environment.tsv) and [graphics packages](../sources/supplementary_data/R_packages.tsv).

| Task | R packages |
|---|---|
| Check file integrity and sample pairing | digest |
| Verify the archived results | digest, data.table, readxl, ggplot2, patchwork, scales, ragg |
| Render all figures | Verification packages plus dplyr, tidyr, openxlsx, igraph, ggrepel and cowplot |
| Refit functional models | data.table, limma, statmod, nlme and emmeans |
| Rerun network and chemistry analyses | data.table, coin with libcoin, igraph, sandwich and lmtest |

To install all dependencies from CRAN and Bioconductor, run the following in R. The repositories may supply newer versions than those listed above.

```r
install.packages(c("digest", "data.table", "readxl", "ggplot2", "patchwork",
                   "scales", "ragg", "dplyr", "tidyr", "openxlsx", "igraph",
                   "ggrepel", "cowplot", "statmod", "nlme", "emmeans",
                   "coin", "sandwich", "lmtest", "BiocManager"))
BiocManager::install("limma", ask = FALSE, update = FALSE)
```

If Windows has trouble reading non-ASCII paths, set the locale in PowerShell before starting R.

```powershell
$env:LANG = 'en_US.UTF-8'
$env:LC_ALL = 'en_US.UTF-8'
```

## Check the data and rebuild the figures

```sh
Rscript --vanilla run.R
```

[run.R](../run.R) runs the checks below and then rebuilds Table 1 and the 12 figures. It uses the processed inputs and archived estimates. You can also run each step separately.

## Verify the data

```sh
Rscript --vanilla verify.R
```

The script checks [file sizes and SHA-256 hashes](../MANIFEST.tsv), parses the R scripts and verifies the two samples from each pot. It checks the experimental design across modules and rebuilds the [combined sample table](../metadata/sample_data.tsv) in memory. It compares all 118 columns with the supplied table, including the missing values for organic acids in unplanted pots. Use `Rscript --vanilla verify.R --quick` to stop after these checks. The full run also checks the following results in temporary directories.

| Analysis | Checks |
|---|---|
| [Functional contrasts](../functional/verify.R) | Screening and normalization of four prediction matrices, all 71 contrasts and 25 fields in each of the 7,242 rows of Table S3 |
| [Lineage contributions](../sources/verify.R) | Reconstruction for 20 KOs, 810 lineages and 72 samples, nine NSTI tables and 39 checks for Figure S5 |
| [Networks and chemistry](../context/verify.R) | Network membership, eligible pairs, Figure S6 edges, source coverage, chemistry inputs and selected results in Tables S5–S6 |

## Rebuild Table 1 and the figures

```sh
Rscript --vanilla figures/render_all.R
```

The [figure scripts](../figures/README.md) read the archived estimates, even after a model rerun. They overwrite earlier renders in `generated/`. Table 1 and its counts appear in `generated/supplement/`. The PDFs and PNGs appear in `generated/figures/`.

The file `generated/qa/rendered_png.tsv` compares each PNG with its [reference checksum](../metadata/figure_reference.tsv). The vertical spacing in the 600 dpi PNG for Figure 2 varied between runs with identical data. To check Figure 2, compare the sample values, means, standard deviations and planting contrasts in `generated/data/Figure2_*.tsv`. Fonts and graphics devices can also affect PNG checksums.

## Rerun the analyses

### Functional contrasts

```sh
cd functional
Rscript --vanilla run_analysis.R
Rscript --vanilla verify.R --results
cd ..
```

The [functional workflow](../functional/README.md) fits the main and sensitivity models and repeats the analysis with each pot omitted in turn. It stops if `functional/results/` already exists. The final R command compares the new estimates with Table S3.

### Networks and chemical associations

```sh
cd context
Rscript --vanilla network.R
Rscript --vanilla chemistry.R
Rscript --vanilla verify.R --results
cd ..
```

These commands write to `context/generated/` and compare the results with Tables S5 and S6. The [network workflow](../context/README.md) reuses prior pairwise tests and cached Monte Carlo estimates. It recalculates network-specific adjustments after filtering.

### Lineage contributions and reference distances

```sh
Rscript --vanilla sources/lineage20/reconstruct.R generated/lineages
Rscript --vanilla sources/Source_NSTI/reproduce.R generated/nsti
Rscript --vanilla sources/supplementary_data/redraw_FigureS5.R generated/s5
```

Use separate output directories to retain the full [lineage tables, deletion ranges and NSTI estimates](../sources/README.md).

## Validation

We compared the lineage contributions and model tables with the archived results and regenerated all figures. These checks cover the downstream analyses. They exclude model refitting, a full set of network permutations and sequence processing from raw reads. The [methods](PROVENANCE.md) describe the upstream data and software records.
