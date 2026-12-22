# Taxonomic contributions to predicted functions

The analysis estimates how much each of 810 bacterial lineages contributed to the predicted abundances of 20 KEGG Orthology groups (KOs) in 72 samples from 36 pots sampled twice. It also calculates the [source-specific nearest sequenced taxon index (NSTI)](Source_NSTI/README.md) for Figures 5 and S4 and [rebuilds Figure S5](supplementary_data/README.md).

These descriptive estimates derive from 16S rRNA gene data. Gene expression and substrate assimilation require direct measurement. The analysis starts with processed PICRUSt2 predictions and matched taxonomic assignments. Upstream sequence processing, classification, sequence matching, prediction, statistical model fitting and genus-level significance tests are outside its scope.

## Run the checks

Run `Rscript --vanilla sources/verify.R` from the repository root or the following command from `sources/`.

```sh
Rscript --vanilla verify.R
```

[verify.R](verify.R) runs each script in a separate R process and stores temporary results outside the input folders. It checks the lineage estimates, compares all nine NSTI tables with the archived results and verifies the values plotted in Figure S5.

The analyses were tested with R 4.4.3, Cairo graphics support and six packages (`data.table`, `readxl`, `ggplot2`, `patchwork`, `scales` and `ragg`). See [package versions](supplementary_data/R_packages.tsv). The NSTI script runs with a standard R installation.

To save results, run any of the following commands from `sources/`. Each example writes to a separate directory outside the repository.

```sh
Rscript --vanilla lineage20/reconstruct.R ../../lineage_results
Rscript --vanilla Source_NSTI/reproduce.R ../../nsti_results
Rscript --vanilla supplementary_data/redraw_FigureS5.R ../../s5_results
```

Without an output argument, `reconstruct.R` runs checks only. The other scripts default to `Source_NSTI/checked_results/` and `FigureS5_redraw/`, respectively, when run from `sources/`. Choose a new directory to preserve earlier results.

## Inputs for the 20 KOs

[reconstruct.R](lineage20/reconstruct.R) combines 17 core KOs with three exploratory targets (*catB*, *catC* and *pcaD*). The shared reference *benB/xylY* appears once. The output covers all 71 contrasts for every KO, including combinations beyond those reported in the paper.

| Input | Contents |
|---|---|
| [targets.tsv](lineage20/targets.tsv) | KO identifiers and membership in the core or exploratory set. |
| [lineages.tsv](lineage20/lineages.tsv) | Six-rank taxonomy and stable identifiers for 810 lineages, including those unresolved at the genus level. |
| `lineage20/traits_60.tsv.gz` and `lineage20/traits_150.tsv.gz` | Prediction and feature IDs, sequence SHA-256 hashes, lineage IDs, predicted 16S and KO copy numbers and NSTI for 6,279 and 10,725 features, respectively. |
| `lineage20/abundance_60.tsv.gz` and `lineage20/abundance_150.tsv.gz` | Abundances already corrected for 16S copy number, with one prediction ID column and 36 sample columns per file. |
| [sample_metadata.tsv](Source_NSTI/inputs/sample_metadata.tsv) | Sample and pot IDs, day, planting status, amendment, treatment cell and total abundance across the complete KO profile. |
| [weights.tsv](lineage20/weights.tsv) | Signed weights for 24 cells and 71 contrasts, checked against the [functional analysis definitions](../functional/inputs/contrast_matrix_71.tsv). |
| [reference_totals.tsv](lineage20/reference_totals.tsv) | Unstratified totals for 1,440 sample–KO pairs used to verify the reconstruction against the [complete prediction matrices](../functional/inputs/predicted_matrices.rds). |

The two sampling dates correspond to separate prediction batches. Feature IDs apply only within a batch. The lineage assignments use exact matches between representative sequences and taxonomy records from the same batch. The input tables store sequence hashes. See the [original file hashes](Source_NSTI/inputs/original_input_fingerprints.tsv) and [placement records](Source_NSTI/inputs/placement_provenance.tsv) for provenance and gaps in the upstream PICRUSt2 settings.

## Calculations and outputs

For each sample and KO, the script multiplies each feature’s predicted KO copy number by its normalized abundance and sums the products by lineage. Absent lineages contribute zero. The within-KO fraction divides the lineage contribution by the sample total for that KO and is undefined when that total is zero. Counts per million (CPM) use the sum across the sample’s complete KO profile as the denominator.

The script applies signed contrast weights to arithmetic means across the three pots in each treatment cell. These differences describe contributions on the original scale and cannot decompose log-scale model coefficients.

Each of 36 deletion checks removes both observations from one pot and updates the affected cell means. A sign reversal occurs when the product of the full and reduced contrasts is below −10⁻¹². The ranges measure sensitivity to pot deletion and should not be interpreted as confidence intervals.

| Output | Rows | Contents |
|---|---:|---|
| `lineage_samples.tsv.gz` | 1,166,400 | Amounts, CPM and fractions for each sample, KO and lineage, including zeros. |
| `lineage_contrasts.tsv.gz` | 1,150,200 | Signed differences in amount, CPM and within-KO share (percentage points). |
| `paired_deletions.tsv.gz` | 113,400 | CPM ranges and sign reversal counts for five amendment interactions, `PT_PHB500` and the planted day-60 comparison of HB350 with HB150. |

## Validation

The scripts check all 1,440 sample–KO totals, 1,420 KO-level arithmetic contrasts and 72 sample-wide NSTI values. They also compare 77,760 Figure S5 contributions and 2,160 source CPM values from the NSTI analysis with the archived records.

In [Table S4](../tables/TableS4_genus_source_contributions.xlsx), the scripts check 3,240 rows of `HB150_M_4KO_ranked` and 23 rows of `Summary_Figure5_sources`. The latter worksheet stores six decimal places, so the script rounds the corresponding estimates and deletion limits before comparison. The Figure S5 script checks four additional worksheets, including the `full_lineage` membership field. Each script specifies its numerical tolerances.

A separate comparison matched all 1,166,400 sample–KO–lineage records by ID against the original 17-KO and three-KO archives. Amounts and missing-value patterns agreed exactly. Maximum absolute differences were below 1.1 × 10⁻¹² CPM and 1.2 × 10⁻¹⁵ for fractions. Repeating this comparison requires the two original archives, which are outside the repository.
