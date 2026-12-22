# Ryegrass and carbon amendments in oil-spiked soil

Companion data and code repository for: Sun, X., Wang, J., Fang, C., Wang, Z., Xu, S. *Stage-Dependent Effects of Perennial Ryegrass and Exogenous Carbon Amendments on Predicted Bacterial Carbon-Transformation Functions and Taxonomic Sources in Oil-Spiked Soil*.

## Data

The [sample table](metadata/sample_data.tsv) covers 72 soil samples collected from 36 pots on days 60 and 150. It includes treatment assignments, total petroleum hydrocarbon and organic acid concentrations, and predicted abundances of 83 KEGG Orthology groups and 19 MetaCyc pathways.

The repository also contains [bacterial community counts](context/data/counts.rds), [full functional prediction matrices](functional/inputs/predicted_matrices.rds), [lineage contributions](sources/README.md) and [Supplementary Tables S1–S6](tables/README.md).

Curated English versions of Supplementary Tables S1–S6 (with the two README errata noted in [tables/README.md](tables/README.md) corrected) are provided as Supplementary Material with the manuscript; the workbooks archived in `tables/` are preserved unchanged to maintain exact checksum reproducibility with `verify.R`. Raw 16S rRNA gene amplicon sequencing reads (72 paired samples; sample IDs and pot mapping in `metadata/samples.tsv`) are available from the corresponding author (Ju Wang, `wangju@jlu.edu.cn`) upon reasonable academic request.

## Code

The [R scripts](docs/REPRODUCTION.md) compare predicted functional abundances across treatments, estimate contributions from bacterial lineages, construct co-occurrence networks, test associations with soil chemistry and generate tables and figures.
