# Sample identifiers and data files

Use `sample_id` to join measurements from the same soil sample and `pot_id` to pair the two sampling days. Replicate numbers repeat across treatments.

| File | Rows | Key or contents |
|---|---:|---|
| [samples.tsv](samples.tsv) | 72 | One row per `sample_id`, with planting status from Table S1 in English |
| [paired_pots.tsv](paired_pots.tsv) | 36 | One row per `pot_id`, with `sample_id_day60` and `sample_id_day150` |
| [sample_data.tsv](sample_data.tsv) | 72 | Sample information, weighted NSTI, soil chemistry and predicted abundances for all 102 candidates |
| [KO_candidate_CPM_matrix.tsv](KO_candidate_CPM_matrix.tsv) | 83 | One KEGG Orthology group per row, one column per sample after `feature` |
| [MetaCyc_candidate_CPM_matrix.tsv](MetaCyc_candidate_CPM_matrix.tsv) | 19 | One pathway per row, with the same 72 sample columns |
| [figure_reference.tsv](figure_reference.tsv) | 12 | PNG filenames and SHA-256 checksums for the manuscript figures |

[software_versions.tsv](software_versions.tsv) lists the R environment used to verify the repository.

## Treatment codes

Each pot received one of six amendment treatments and was either planted with perennial ryegrass (*Lolium perenne* L.) or left unplanted. Three pots represented each combination. All pots contained oil-spiked soil.

| Field | Definition |
|---|---|
| `day` | Days since cultivation began, either 60 or 150. Each day corresponds to a separate sequencing run. |
| `planting`, `planting_status` | 0 for unplanted, 1 for planted, with the corresponding text label |
| `amendment` | `none`, β-hydroxybutyric acid (HB) or polyhydroxybutyrate (PHB) |
| `dose_mg_per_pot` | Mass of material added per pot, in mg. The functional analysis calls this field `dose`. |
| `condition` | `none`, `HB150`, `HB350`, `HB550`, `PHB500` or `PHB1500` |
| `treatment`, `replicate` | One of 12 planting and amendment combinations and the replicate within it (1–3) |
| `cell_id` | Day, planting status and condition. For example, `D60_P1_HB150` denotes a day 60 sample from a planted pot that received 150 mg HB. |

The theoretical carbon doses supplied by HB and PHB did not overlap. Dose contrasts therefore compare levels of the same material.

## Combined sample table

[Sample data](sample_data.tsv) has one row per soil sample. The first 11 columns follow [samples.tsv](samples.tsv). Each remaining column reports a measurement or a prediction for that sample.

| Column | Meaning |
|---|---|
| `weighted_NSTI` | Abundance-weighted nearest sequenced taxon index from PICRUSt2 |
| `TPH_percent` | Total petroleum hydrocarbons (%) |
| `OA01_mg_kg`, `OA23_mg_kg`, `OA26_mg_kg` | (R)-3-hydroxybutyric acid, benzoic acid and 4-hydroxybenzoic acid, respectively (mg/kg). Unplanted pots have `NA` for all three. |
| `KO_CPM_*` | Predicted abundance of each of 83 KEGG Orthology groups, in counts per million |
| `MetaCyc_CPM_*` | Predicted abundance of each of 19 MetaCyc pathways, in counts per million |

The [assembly script](../scripts/sample_data.R) matches the four sample records used by the analyses, joins chemistry by pot and day, and transposes the two candidate matrices. The analysis scripts read their original inputs. To rebuild the combined table in `generated/sample_data.tsv`, run `Rscript --vanilla scripts/sample_data.R` from the repository root.

## Abundance and chemistry

Predicted counts per million (CPM) use the total across the [complete prediction matrix](../functional/inputs/predicted_matrices.rds) for each sample and feature type. Each candidate matrix contains only a subset of features, so its columns need not sum to one million. A feature missing from a prediction table differs from a recorded zero. If a KO total is zero, its lineage shares are undefined. Blank or `NA` fields can also mark contrasts that do not apply.

Join [soil chemistry](../context/data/chemistry.tsv) on `pot_id` and `day`. The `indicator` field distinguishes total petroleum hydrocarbons (%) from the three organic acids (mg/kg). Acid concentrations were measured only in planted pots. Leave unmeasured values missing. The [regression guide](../context/README.md) defines the changes and slope units.
