# Public Input Datasets

Raw public datasets (~6 GB uncompressed) are **not** redistributed in this Git repository; obtain them directly from their official public archives below. Exact per-model `DepMap_ModelID`, `Cellosaurus_ID` (`RRID`), `Donor_PatientID`, WHO 2021 CNS5 3-group classification (`IDH1/2`, `H3-3A/H3C2`, `TERTp`, `EGFR` amp, `CDKN2A/B` homdel, `+7/-10`), somatic *BRAF* calls, per-sample `GEO GSM` accessions, matched vehicle/baseline control `GSM` IDs, and `CTRPv2` compound IDs are provided in `supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx` and `supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`.

| Source | Accession / DOI | Cohort Role |
| :--- | :--- | :--- |
| **DepMap Public 24Q4** | Figshare+ DOI: [`10.25452/figshare.plus.27993248.v1`](https://doi.org/10.25452/figshare.plus.27993248.v1) | Basal CRISPR `Chronos` (`66` melanoma; `55` WHO 2021 Group 1 molecular glioblastoma [`69` Group 1+2, `72` historical diffuse glioma]; `1,178` pan-cancer), `log2(TPM + 1)` RNA-seq (`65` and `50` [`61` / `64`] matched), somatic `MAF` mutations, segment/gene CN & `+7/-10` signatures, and screen QC |
| **CTRPv2** | Broad CTD² Data Portal (`CTRPv2.csv`, `v20.meta.per_compound.txt`, `v20.meta.per_cell_line.txt`) | Basal pharmacogenomic AUCs (`ML210`, `RSL3`, `ML162`, `erastin`, and pan-drug specificity screens across `440` Group 1 molecular glioblastoma [`487` Group 1+2, `491` historical] and `475` melanoma entries) |
| **Cellosaurus** | Expasy Cellosaurus REST API | Age at sampling, original histological diagnosis, donor deduplication, and cross-contamination / problematic cell-line curation across all 78 CNS models (`LN-464` = `ACN` melanoma contaminant excluded) |
| **NCBI GEO** | `GSE75299`, `GSE103687`, `GSE103688` | Human *BRAF* V600E melanoma bulk treatment-response series (`M229`, `M238`, `M249`, `M395`, `M397`, `SKMEL28`: parental, 48 h, DTP, DTPP, SDR) |
| **NCBI GEO** | `GSE249718` (`BT-40`), `GSE287972` (`STN-49`, `SU-aGBM5`) | Human *BRAF* V600E high-grade astrocytic glioma bulk treatment-response RNA-seq and raw counts |
| **NCBI GEO** | `GSE75299` (*n* = 7 pairs), `GSE196434` (*n* = 9 FFPE pairs), `GSE77940` (*n* = 6 relapse pairs) | Paired clinical melanoma bulk baseline vs on-treatment / relapse biopsies |
| **NCBI GEO** | `GSE116237` (Rambow *MEL006* PDX), `GSE72056` (Tirosh patient melanomas), `GSE288791` / `GSM8775515` (murine RCAS-*BRAF* glioma) | Auxiliary single-cell RNA-seq state-resolution and cross-lineage reference cohorts |
