# Study design and analysis

## Pot experiment

We mixed soil from Guangzhou, China, with SJ10W40 mineral engine oil. The petroleum concentrations in dry oil lakes at the Burgan oilfield in Kuwait informed the target contamination level. The initial total petroleum hydrocarbon (TPH) concentration came from a pooled sample of the homogenized soil. All pots shared this baseline.

The [36 pots](../metadata/paired_pots.tsv) received six amendment treatments with or without perennial ryegrass. All pots contained oil, including the unamended controls. The design therefore estimates effects of planting and amendments under oil contamination. It cannot isolate the effect of adding oil.

On day 60, we pooled six subsamples from each pot. On day 150, we homogenized the remaining soil in each pot at harvest. Sampling method and sequencing run both changed with time.

[Niu et al. (2026)](https://doi.org/10.3390/molecules31213825) reported seven hydrocarbon-related KEGG Orthology (KO) groups from this experiment. The present analysis uses paired observations from the same pots to examine a larger set of functions and their taxonomic sources.

## Sequence processing and functional prediction

| Step | Methods and records |
|---|---|
| Sequencing | Bacterial 16S rRNA gene V4 region, primers 515F/806R, Illumina NovaSeq, 2 × 250 bp. Each run contained 36 libraries. The [sample table](../metadata/samples.tsv) identifies the sampling day for each library. |
| Quality control and denoising | The two runs were processed separately with fastp 0.14.1 and DADA2 in QIIME 2. The day 60 and day 150 tables contained 6,321 and 10,773 amplicon sequence variants (ASVs), respectively. |
| Taxonomy | A naïve Bayes classifier used SILVA release 138 at a confidence threshold of 0.8. Within each run, exact representative sequences linked predictions to taxonomy. ASV labels alone cannot identify the same sequence across runs. |
| Functional prediction | PICRUSt2 used a common prokaryotic reference tree. The weighted nearest sequenced taxon index (NSTI) measures phylogenetic distance to reference genomes. See the [placement records](../sources/Source_NSTI/inputs/placement_provenance.tsv) and [input checksums](../sources/Source_NSTI/inputs/original_input_fingerprints.tsv). |
| Annotation | KEGG entries and EC–KO links were checked on October 12, 2026. The mapping file distributed with PICRUSt2 2.5.1 provided the pathway–reaction–EC relationships used to review [Table S2](../tables/TableS2_candidate_mapping.xlsx). |

The available records lack the full trimming and denoising settings, the complete prediction command, the PICRUSt2 runtime version and the reference database release. The version above identifies the mapping file only. The R workflows start with processed data.

## Functional contrasts

Screening retained 83 of 151 KOs and 19 of 43 pathways. The limma models (R 4.4.3, limma 3.62.2) estimated 24 means across sampling day, planting status and amendment condition, with pot as the blocking factor. The background sets comprised 5,700 KOs and 414 pathways.

The [contrast registry](../functional/inputs/contrast_registry_71.tsv) gives the expression and direction of each comparison. The registry distinguishes the original comparisons from those introduced after earlier analyses.

| Contrast | Number per feature | Definition |
|---|---:|---|
| P | 12 | Planted minus unplanted on the same day under the same condition |
| T | 12 | Day 150 minus day 60 within a treatment |
| D | 16 | Higher minus lower dose of the same material, holding day and planting status constant |
| PD | 8 | D in planted pots minus D in unplanted pots |
| PT | 6 | T in planted pots minus T in unplanted pots within a condition |
| DT | 8 | T at the higher dose minus T at the lower dose |
| PDT | 4 | DT in planted pots minus DT in unplanted pots |
| M | 5 | PT under each amendment condition minus PT in the unamended control |

The five M contrasts were added after earlier analyses. A negative M means that the change in the planting effect was smaller under the amendment than in the control. Either group could have increased or decreased over time.

Benjamini–Hochberg correction covered 5,893 KO tests and 1,349 pathway tests in separate families. Pathways with overlapping profiles retained their individual IDs. The [model guide](../functional/README.md) describes sensitivity analyses and paired deletions. The [workbooks](../tables/README.md) include all contrasts, including those omitted from the figures.

## Lineages, networks and chemistry

**Taxonomic contributions.** After reviewing the functional results, we added *catB*, *catC* and *pcaD* to the 17 core KOs. The 810 lineages include taxa unresolved at genus level. Their contributions sum to the arithmetic change in predicted CPM. The log-scale model coefficient has no equivalent additive decomposition. We did not test individual lineages for significance.

**Co-occurrence.** We calculated relative abundances using the total counts of all 807 non-organelle bacterial lineages in each sample before selecting network candidates. None of the 15 nominal associations in Figure S6 passed either network-wide adjustment. These correlations provide no direct evidence of ecological interactions.

**Chemical associations.** Four TPH tests and four organic acid tests formed one family. None passed the joint Benjamini–Hochberg threshold. Figure S7 retains the high-leverage pot `E1_T1_3`. The chemical measurements alone cannot identify active degraders or establish pathway activity.
