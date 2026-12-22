# Ryegrass and carbon amendments in oil-spiked soil

## Data

The [sample table](metadata/sample_data.tsv) covers 72 soil samples collected from 36 pots on days 60 and 150. It includes treatment assignments, total petroleum hydrocarbon and organic acid concentrations, and predicted abundances of 83 KEGG Orthology groups and 19 MetaCyc pathways.

The repository also contains [bacterial community counts](context/data/counts.rds), [full functional prediction matrices](functional/inputs/predicted_matrices.rds), [lineage contributions](sources/README.md) and [Supplementary Tables S1–S6](tables/README.md).

## Code

The [R scripts](docs/REPRODUCTION.md) compare predicted functional abundances across treatments, estimate contributions from bacterial lineages, construct co-occurrence networks, test associations with soil chemistry and generate tables and figures.
