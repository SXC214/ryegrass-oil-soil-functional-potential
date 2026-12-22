# Co-occurrence networks and chemical associations

The analyses for [Tables S5 and S6](../tables/) start with processed lineage counts, PICRUSt2 predictions and measured chemistry from 36 pots sampled on days 60 and 150.

## Check the data

Run all commands from `context/`. The read-only check requires **data.table** and **readxl**.

```sh
Rscript --vanilla verify.R
```

This command checks R syntax, paired samples, network eligibility, Figure S6 inputs, normalization and selected workbook fields. It reconstructs KO source summaries without running association tests or fitting models.

## Run the analyses

```sh
Rscript --vanilla network.R
Rscript --vanilla chemistry.R
Rscript --vanilla verify.R --results
```

The [reference environment](../metadata/software_versions.tsv) used R 4.4.3 and data.table 1.17.8. Network analysis used coin 1.4-3, libcoin 1.0-12 and igraph 2.1.4. Regression used sandwich 3.1-1 and lmtest 0.9-40.

The first two commands overwrite files in `generated/S5/` and `generated/S6/`, respectively. Network analysis reuses cached tests and can take considerable time. Preserve row order and R’s default numeric formatting for cache matches and seed assignments. Package versions can affect Monte Carlo estimates.

The final command checks both outputs against the workbooks and compares Figure S6 inputs with the corresponding network results. The tolerance is 10⁻⁹ × max(1, |reference value|). Prior verification used archived outputs without refitting.

## Table S5 — Co-occurrence networks

### Samples and candidates

All inputs are in [data/](data/).

- `metadata.tsv` records pot IDs and planting status (0 unplanted, 1 planted). `inventory.tsv` and `membership.tsv` define 12 networks. The four broader planting strata overlap with the eight material-specific strata.
- `counts.rds` contains sample counts for all 807 bacterial lineages in `taxonomy.tsv`. They form the denominator for relative abundance.
- `candidate80.tsv` lists the original 78 candidates and two additional genera, *Mycobacterium* and *Gordonia*, in node order N01–N80. The script labels `local78` and `local80` correspond to `base78` and `full80` in Table S5.

### Pair tests and network construction

[network.R](network.R) retains candidates with nonzero counts in ≥70% of samples and positive relative-abundance variance within the network. It checks eligibility against `filter.tsv` and calculates Spearman correlations for all eligible pairs.

`inherited_pairs.rds` stores 36,036 tests of the original 78 candidates across 12 strata before filtering. The script reuses these results for eligible pairs and consults `inherited_cache.rds` for matching rank patterns. [correlation_helper.R](correlation_helper.R) handles ties in two-sided tests of uncached pairs. Each new test receives seed 20261030 plus its sequential index. Monte Carlo tests use 99,999 draws.

All edges require Spearman ρ > 0.6. The four network variants also require nominal P, precision-guarded P or the Benjamini–Hochberg (BH) adjustment of either value to be below 0.05. For Monte Carlo tests, the guard uses the upper limit of the 99% confidence interval. BH adjustment covers **all eligible pairs** separately for each network and candidate pool. Leave-one-pot-out analyses of the eight material-specific networks recheck eligibility among nodes retained in the full sample.

[sources.R](sources.R) summarizes contributions to K05550 in HB and K00496 in PHB using `sources.tsv` and `source_key.tsv`. The data retain all positive contributions and zero values for both target genera. Predicted contributions in counts per million (CPM) use the full sample total. Within-KO shares use the sample total for that KO. Network position alone cannot establish ecological interactions or measured function.

Key files in `generated/S5/results/` include `network_summary.tsv`, `network_target_nodes.tsv`, `network_edges_BH_guard.tsv`, `network_lopo_target_nodes.tsv` and `network_lopo_target_edge_retention.tsv`. The workbook sheet `Target_edges_BH_guard` includes retained edges from both candidate pools.

## Figure S6 — Day 150 networks

Draw the figure directly from `data/FigureS6_edges.tsv`, `data/FigureS6_nodes.tsv` and `data/candidate80.tsv` without running the network analysis.

```sh
Rscript --vanilla ../figures/figureS6.R
```

The [plotting script](../figures/figureS6.R) writes a 600 dpi PNG and vector PDF to `../generated/figures/` and a preview to `../generated/qa/`. The first argument can override the output root. The plot used data.table 1.17.8, igraph 2.1.4, ggplot2 4.0.0, ggrepel 0.9.8, cowplot 1.2.0 and ragg 1.5.0. The script sets seed 10 for 2,000 Fruchterman–Reingold iterations and seed 20 for label placement.

| Panel | Network | Pots | Nodes shown | Direct edges |
|---|---|---:|---:|---:|
| A | HB, unplanted | 9 | 4 | 2 |
| B | HB, planted | 9 | 10 | 8 |
| C | PHB, unplanted | 6 | 5 | 3 |
| D | PHB, planted | 6 | 4 | 2 |

Each panel pools doses within a material and shows only nominally significant positive edges involving *Mycobacterium* or *Gordonia* in the 80-candidate pool. **None of the 15 edges passes either network-wide BH criterion.** The node data retain full-network degree and coreness, including the isolated *Mycobacterium* in panel D.

After running `network.R`, use `Rscript --vanilla figureS6_data.R` to extract the plot data into `generated/S5/figure/`. The supplied plot inputs remain unchanged.

## Table S6 — Chemical associations

`data/tests.tsv` defines eight exploratory regressions for seven features in `function.tsv`. `denominators.tsv` gives full and shared-feature totals. `chemistry.tsv` gives total petroleum hydrocarbons (TPH, %) for all pots and organic acid concentrations (mg/kg) for planted pots only. OA01 denotes (R)-3-hydroxybutyric acid, OA23 benzoic acid and OA26 4-hydroxybenzoic acid.

Functional change is day 150 minus day 60 on the log₂(CPM + 1) scale.

| Tests | Pots | Outcome | Predictor | Covariates |
|---|---:|---|---|---|
| CF01–CF04 | 36 | TPH loss in percentage points (day 60 minus day 150) | Functional change | Treatment and day 60 TPH |
| CF05–CF08 | 18 planted | Functional change | log₂(day 150 acid concentration / day 60 concentration) | Amendment condition |

[chemistry.R](chemistry.R) uses HC3 standard errors and adjusts all eight tests together by BH within each setting. S1 and S2 change the pseudocount to 0.1 and 10. S3 uses the shared-feature denominator. S4 adds day 60 functional abundance and, for acid models, day 60 log₂ acid concentration. S5 uses conventional least-squares standard errors. The 216 leave-one-pot-out fits assess slope stability.

`generated/S6/data/` contains `association_primary_all8.tsv`, `association_sensitivity_all8.tsv`, `adjusted_scatter_all8.tsv`, `diagnostic_points.tsv` and `leave_one_pot_out.tsv`. The output columns `effect` and `variant` correspond to `slope` and `model_setting` in Table S6.
