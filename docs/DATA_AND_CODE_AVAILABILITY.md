# Data and code

## Data

The [sample table](../metadata/samples.tsv) and [pairing key](../metadata/paired_pots.tsv) link 72 soil samples to 36 pots. [Tables S1–S6](../tables/README.md) report the study design, functional screening, all 7,242 statistical comparisons, lineage contributions, co-occurrence networks and chemical associations.

| Data | Coverage |
|---|---|
| [PICRUSt2 predictions](../functional/inputs/predicted_matrices.rds) | Complete KEGG Orthology (KO) and MetaCyc matrices for each sampling day |
| [Functional analysis inputs](../functional/inputs/) | Candidate lists, contrast weights and the sample-weighted nearest sequenced taxon index (NSTI) |
| [Lineage contributions](../sources/README.md) | Inputs for 20 KOs across 810 lineages, [source-specific NSTI](../sources/Source_NSTI/) and [Figure S5](../sources/supplementary_data/) |
| [Community counts](../context/data/counts.rds) | 807 bacterial lineages after excluding organelles |
| [Soil chemistry](../context/data/chemistry.tsv) | Total petroleum hydrocarbons in all 36 pots and three organic acids in the 18 planted pots |

The [combined table](../metadata/sample_data.tsv) links sample identifiers to weighted NSTI, measured soil chemistry and predicted abundances for 83 KOs and 19 pathways. The [field definitions](../metadata/README.md) give units and explain missing values.

Raw 16S rRNA gene amplicon sequencing reads (72 paired samples) are not stored in this repository and are available from the corresponding author (Ju Wang, `wangju@jlu.edu.cn`) upon reasonable academic request.

## Code

The [R workflows](REPRODUCTION.md) cover functional contrasts, sensitivity analyses, lineage contributions, co-occurrence networks, chemical regressions and all 12 figures. The [software table](../metadata/software_versions.tsv) lists the versions used for verification.

The analyses start with processed predictions, community counts and chemical measurements. The [network analysis](../context/README.md) reuses archived pairwise tests and Monte Carlo results. The [methods](PROVENANCE.md) summarize the available sequencing and prediction records. Rebuilding the predictions from raw reads would also require the original processing commands and reference database release.

[File checksums](../MANIFEST.tsv) · [Citation and reuse](../CITATION.md)
