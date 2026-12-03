# Public Input Datasets

Raw public datasets (~6 GB uncompressed) are **not** redistributed in this Git repository; obtain them directly from their official public archives below. Exact per-model `DepMap_ModelID`, `Cellosaurus_ID` (`RRID`), `Donor_PatientID`, WHO 2021 CNS5 3-group classification (`IDH1/2`, `H3-3A/H3C2`, `TERTp`, `EGFR` amp, `CDKN2A/B` homdel, `+7/-10`), somatic *BRAF* calls, per-sample `GEO GSM` accessions, matched vehicle/baseline control `GSM` IDs, and `CTRPv2` compound IDs are provided in `supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx` and `supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`.

| Source | Accession / DOI | Cohort Role |
| :--- | :--- | :--- |
| **DepMap Public 24Q4** | [Figshare+ release](https://doi.org/10.25452/figshare.plus.27993248.v1) | Basal CRISPR Chronos (66 melanoma, 55 Group 1, 69 Group 1+2, 71 broad diffuse glioma and 1,177 pan-cancer outcome models), matched RNA-seq, somatic calls, segment/gene copy-number profiles, and screen QC |
| **CTRPv2** | [Broad CTD² Data Portal](https://ctd2-data.nci.nih.gov/Public/Broad/CTRPv2.0_2015_ctd2_ExpandedDataset/) and [drevalpy processed release](https://doi.org/10.5281/zenodo.23916090) | Basal AUCs and pan-drug screens across 440 Group 1, 487 Group 1+2, 491 broad glioma and 475 melanoma entries |
| **DEMETER2 Combined RNAi** | [Figshare record 9170975](https://doi.org/10.6084/m9.figshare.6025238.v6) | Orthogonal genome-scale shRNA knockdown (*n* = 711 DepMap-mapped models excl. `LN-464`, 33 Group 1 MolGBM, 44 Melanoma) |
| **cBioPortal Patient Tumors** | `gbm_tcga_pan_can_atlas_2018`, `lgg_tcga_pan_can_atlas_2018`, `skcm_tcga_pan_can_atlas_2018`, `gbm_cptac_2021`, `difg_glass_2019` | External WHO 2021 CNS5 human tumor validation across TCGA (*n* = 1,099 gliomas, 440 SKCM), CPTAC-GBM (*n* = 99 mRNA + MS proteomics), and GLASS (*n* = 222) |
| **Cellosaurus** | Expasy Cellosaurus REST API | Age at sampling, source diagnosis, identity and problematic-line curation. The `LN-464` profile matches `ACN` by STR and SNP profiling. Its outcome rows are excluded from v10. |
| **NCBI GEO** | `GSE75299`, `GSE103687`, `GSE103688` | Human *BRAF* V600E melanoma bulk treatment-response series (`M229`, `M238`, `M249`, `M395`, `M397`, `SKMEL28`: parental, 48 h, DTP, DTPP, SDR) |
| **NCBI GEO** | `GSE249718` (`BT-40`), `GSE287972` (`STN-49`, `SU-aGBM5`) | Human *BRAF* V600E glioma bulk treatment-response RNA-seq and raw counts |
| **NCBI GEO** | `GSE75299` (*n* = 7 pairs), `GSE196434` (*n* = 9 FFPE pairs), `GSE77940` (*n* = 6 relapse pairs) | Paired clinical melanoma bulk baseline vs on-treatment / relapse biopsies |
| **NCBI GEO** | `GSE116237` (Rambow *MEL006* PDX), `GSE72056` (Tirosh patient melanomas), `GSE288791` / `GSM8775515` (murine RCAS-*BRAF* glioma) | Auxiliary single-cell RNA-seq state-resolution and cross-lineage reference cohorts |

## Supplementary Fig. 5d replay inputs

- From DepMap Public 24Q4, place `Model.csv` and `OmicsExpressionProteinCodingGenesTPMLogp1.csv` in the directory supplied as `--depmap-dir`.
- From `CTRPv2.zip` in the drevalpy release, place `CTRPv2.csv` and `cell_line_names.csv` in the directory supplied as `--ctrp-dir`. The response CSV must include `cell_line_name`, `drug_name` and `area_under_curve`. The identity CSV maps `cell_line_name` to `cellosaurus_id`.
- The model classification table, fixed gene sets and S7 reference outputs are included in the repository.
