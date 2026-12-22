# Ryegrass and carbon amendments in oil-spiked soil

This repository contains the data and R scripts for a study of how perennial ryegrass and carbon amendments affect predicted bacterial functions in oil-spiked soil. We examined changes in hydrocarbon transformation pathways and estimated the contribution of individual bacterial lineages to 20 KEGG Orthology groups.

We sampled the same **36 pots on days 60 and 150**. Each of six treatments had three planted and three unplanted pots. All pots contained soil spiked with mineral engine oil. Treatments included three doses of β-hydroxybutyric acid (HB), two doses of polyhydroxybutyrate (PHB) and an unamended control.

We compared predictions from 16S rRNA gene data with measured soil chemistry. The two sampling dates correspond to separate sequencing runs, so temporal differences may include batch effects. Gene expression and substrate uptake were not measured.

## Processed data

The [combined sample table](metadata/sample_data.tsv) contains the experimental design, weighted NSTI, soil chemistry and predicted abundances of 83 KEGG Orthology groups and 19 MetaCyc pathways. See the [field definitions](metadata/README.md) for units and missing values. The authors plan to release the raw reads separately upon acceptance.

## Reproduce the results

Install the [R packages](docs/REPRODUCTION.md) and run the following command from the repository root.

```sh
Rscript --vanilla run.R
```

The script checks the data and archived results, then writes Table 1 and its underlying counts to `generated/supplement/` and the 12 figures to `generated/figures/`. It uses the original model estimates. The [reproduction guide](docs/REPRODUCTION.md) gives separate commands for refitting the models.

## Data and analyses

| Analysis | Input data | R scripts | Results |
|---|---|---|---|
| Sample design and measurements | [Samples](metadata/samples.tsv) · [Paired pots](metadata/paired_pots.tsv) · [Soil chemistry](context/data/chemistry.tsv) | [Combine sample data](scripts/sample_data.R) | [Table S1](tables/TableS1_sample_metadata_NSTI.xlsx) · [Sample data](metadata/sample_data.tsv) |
| Functional abundance | [Predictions](functional/inputs/predicted_matrices.rds) · [71 contrasts](functional/inputs/contrast_registry_71.tsv) | [Fit models](functional/run_analysis.R) · [Check estimates](functional/verify.R) | [Table S2](tables/TableS2_candidate_mapping.xlsx) · [Table S3](tables/TableS3_all71_functional_results.xlsx) |
| Taxonomic contributions | [Lineage inputs](sources/lineage20/) · [NSTI inputs](sources/Source_NSTI/inputs/) | [Reconstruct contributions](sources/lineage20/reconstruct.R) · [Calculate NSTI](sources/Source_NSTI/reproduce.R) | [Table S4](tables/TableS4_genus_source_contributions.xlsx) |
| Co-occurrence networks | [Community counts](context/data/counts.rds) | [Build networks](context/network.R) | [Table S5](tables/TableS5_cooccurrence_network_summary.xlsx) |
| Chemical associations | [Measurements and predictors](context/data/) | [Fit regressions](context/chemistry.R) | [Table S6](tables/TableS6_chemistry_associations.xlsx) |

The [workbook index](tables/README.md) links all six tables and explains the [Chinese terms](tables/glossary.tsv). In Table S3, the MetaCyc model gives a within-pot correlation of **0.0438**. The workbook overview incorrectly reports 0.1235.

[Data and code availability](docs/DATA_AND_CODE_AVAILABILITY.md) · [Study design and methods](docs/PROVENANCE.md) · [Figure index](figures/README.md) · [Citation and reuse](CITATION.md)
