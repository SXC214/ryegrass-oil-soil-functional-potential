# Source-specific NSTI for Figures 5 and S4

The nearest sequenced taxon index (NSTI) measures phylogenetic distance to a sequenced reference genome. For each KEGG Orthology group (KO) and bacterial lineage, the analysis weights sequence distances by their contributions to the predicted KO abundance. It includes all 72 observations from 36 pots sampled on days 60 and 150, including zero contributions.

Figure 5A shows seven lineages for each of four aromatic KOs. Figure 5B follows two of the *benB/xylY* sources in planted HB150 pots. Figure 5C adds two *alkB* sources in PHB500 pots. These panels cover 30 distinct KO–lineage pairs. Figure S4 shows 23 contrasts for a subset of those pairs. The NSTI tables exclude the aggregate categories “Other” and “Net.”

## Reproduce the tables

From `sources/Source_NSTI/`, run the following command with a standard R installation. The analysis used R 4.4.3 with `stats` and `utils`.

```sh
Rscript reproduce.R checked_results
```

[reproduce.R](reproduce.R) writes nine tables to `checked_results/`. It checks per-pot amounts and CPM, 32 lineage contrasts in Figure 5, 23 in Figure S4 and 12 cell means in Figures 5B and 5C. The archived maximum absolute differences in source CPM and contrast CPM were both below 6 × 10⁻¹³.

## Results and field definitions

| File | Contents |
|---|---|
| [manuscript_examples.tsv](results/manuscript_examples.tsv) | 44 treatment-cell summaries covering G0667 in HB150 and unamended pots, *benB/xylY* in planted HB150 pots and *alkB* in PHB500 pots. |
| [per_pot.tsv](results/per_pot.tsv) | All 2,160 sample–KO–lineage combinations, including zeros. |
| [per_treatment_cell.tsv](results/per_treatment_cell.tsv) | 720 summaries by KO, lineage and treatment cell. Each cell contains three pots with the same sampling date, amendment and planting status. |
| [per_batch.tsv](results/per_batch.tsv) | Summaries for each of the 30 KO–lineage pairs in each of the two prediction batches. |
| [positive_sequence_contributions.tsv](results/positive_sequence_contributions.tsv) | Positive sequence contributions, NSTI and shares of the lineage contribution in each pot. Join to `inputs/sequence_traits.tsv.gz` on both `day` and `prediction_id`. |
| [batch_matching.tsv](results/batch_matching.tsv) | Numbers of matched sequences, denominators and contribution coverage by batch. |
| [figure5_contrast_check.tsv](results/figure5_contrast_check.tsv) | Archived and reconstructed contrasts. The `figure` field identifies Figure 5 or S4. |
| [figure5_cell_mean_check.tsv](results/figure5_cell_mean_check.tsv) | Archived and reconstructed cell means for Figures 5B and 5C. |
| [reconstruction_check.tsv](results/reconstruction_check.tsv) | Record counts and maximum absolute differences. |

The [lineage dictionary](inputs/lineage_dictionary.tsv) gives the full six-rank taxonomy for the eight lineages. The [data dictionary](data_dictionary.tsv) defines fields, units and missing values.

## Calculation

Prediction IDs are specific to each sampling date. Within each batch, representative sequences in the prediction and taxonomy FASTA files were matched exactly and checked against the sequence hashes and six-rank assignments. The [inputs](inputs/) retain those links, the original `metadata_NSTI`, predicted 16S and five KO copy numbers, sparse sample counts, denominators and comparison values. The script checks that normalized abundance equals the input read count divided by predicted 16S copy number, rounded to two decimal places.

For each sequence in a sample, its contribution to a KO equals its predicted copy number for that KO multiplied by its normalized abundance. The following measures summarize these contributions within each lineage.

- **Source-specific NSTI** is the mean sequence NSTI weighted by each sequence’s contribution to the KO in that pot.
- **Coverage** is the fraction of the lineage contribution associated with a valid NSTI.
- **Source CPM** is the lineage contribution multiplied by one million and divided by the sum of the complete predicted KO profile for that sample.
- **Within-KO share** is the lineage contribution divided by the total for that KO across all lineages in the sample.

A zero lineage contribution gives zero CPM and undefined NSTI and coverage (`NA`). The within-KO share is undefined when the KO total is zero.

Cell and batch means give equal weight to each pot with a defined NSTI. The tables report how many pots contributed to each mean. Cell means for CPM include all three pots, including zeros. To calculate empirical distance percentiles, the script scales matched sequence weights to sum to one within each contributing pot before pooling pots. The minimum and maximum include even the smallest positive contributions.

The sample-wide NSTI weights all retained sequences by normalized abundance. Mean [sample-wide values](inputs/sample_metadata.tsv) were 0.07037 on day 60 and 0.13980 on day 150. An independent calculation using all retained sequences agreed within 8.33 × 10⁻¹⁷. NSTI describes reference coverage. Assessing gene expression, substrate use or reaction rates requires direct measurements. See the [PICRUSt2 output documentation](https://github.com/picrust/picrust2/wiki/Standard-PICRUSt2-Output).

## Selected results

All 6,279 sequences retained on day 60 and 10,725 on day 150 had finite NSTI values. For the 30 selected pairs, all 3,405 positive sequence–sample–KO records on day 60 and 3,621 on day 150 had an NSTI. Coverage reached 100% in every positive sample–KO–lineage combination (877/877 and 959/959, respectively). The remaining 324 combinations had zero contribution.

The unresolved Alcaligenaceae lineage G0667 contributed to all four aromatic KOs in every pot in the HB150 and unamended treatments. At each date, the four KOs, two planting states and two amendment conditions yielded 16 KO–cell combinations. Mean source NSTI ranged from 0.01137 to 0.01372 on day 60 and from 0.01137 to 0.01200 on day 150. The weighted 90th percentile was 0.011391 in all 32 combinations. Individual sequence distances reached 0.380714 and 0.266401, respectively.

| Treatment, KO and lineage | Day 60, contributing pots and mean NSTI | Day 150, contributing pots and mean NSTI |
|---|---|---|
| Planted HB150, *benB/xylY*, *Pseudomonas* (G0728) | 3/3, 0.014684 | 3/3, 0.014368 |
| Planted HB150, *benB/xylY*, *Gordonia* (G0059) | 1/3, 0.000101 | 3/3, 0.000200 |
| Planted PHB500, *alkB*, *Mycobacterium* (G0058) | 1/3, 0.000101 | 3/3, 0.000201 |
| Unplanted PHB500, *alkB*, *Mycobacterium* (G0058) | 1/3, 0.000101 | 3/3, 0.001841 |

In planted PHB500 pots on day 150, 14 distinct *Mycobacterium* sequences contributed to the predicted *alkB* abundance. Pot-level NSTIs ranged from 0.000127 to 0.000258. The mean contribution across the three pots was 147.98 CPM, compared with 0.074 CPM on day 60. Only one pot contributed to the day-60 NSTI estimate.

## Prediction batches and provenance

Each sampling date corresponds to a separate prediction batch, so date and batch effects cannot be separated. Both [EPA-ng placement records](inputs/placement_provenance.tsv) identify the same prokaryotic `pro_ref` tree and model. The embedded reference-tree strings have identical SHA-256 hashes. The reference-alignment files have different [file hashes](inputs/original_input_fingerprints.tsv).

Exact DNA sequence hashes identified 1,296 sequences shared between batches. Local prediction IDs differed for 1,295 of them. Predicted 16S and all five KO copy numbers agreed for every shared sequence. NSTI differed for 349 sequences, with a maximum absolute difference of 0.000005. See the [shared-sequence comparison](inputs/shared_exact_sequence_trait_audit.tsv).

The original marker tables provide sequence labels, 16S copy numbers and NSTI without a separate identifier for the nearest reference genome. The available records do not establish the original PICRUSt2 version, reference database release, full command or upstream filtering settings.
