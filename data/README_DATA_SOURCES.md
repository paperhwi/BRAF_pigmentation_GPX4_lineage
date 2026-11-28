# Public Input Datasets

Raw public datasets (~6 GB uncompressed) are **not** redistributed in this Git repository; obtain them directly from their official public archives below. Exact per-model `DepMap_ModelID`, `Cellosaurus_ID` (`RRID`), `Donor_PatientID`, somatic *BRAF* calls, per-sample `GEO GSM` accessions, matched vehicle/baseline control `GSM` IDs, and `CTRPv2` compound IDs (`master_cpd_id`, `PubChem CID`) are provided in `supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx`.

| Source | Accession / DOI | Cohort Role |
| :--- | :--- | :--- |
| **DepMap Public 24Q4** | Figshare+ DOI: [`10.25452/figshare.plus.27993248.v1`](https://doi.org/10.25452/figshare.plus.27993248.v1) | Basal CRISPR `Chronos` (`66` melanoma, `72` diffuse glioma; `1,178` pan-cancer), `log2(TPM + 1)` RNA-seq (`65` and `64` matched), somatic `MAF` mutations, and screen QC |
| **CTRPv2** | Broad CTD² Data Portal (`v20.data.curves_post_qc.txt`, `v20.meta.per_compound.txt`, `v20.meta.per_cell_line.txt`) | Basal pharmacogenomic AUCs (`ML210`, `RSL3`, `ML162`, `erastin`, and pan-drug specificity screens across `491` glioma and `475` melanoma entries) |
| **NCBI GEO** | `GSE75299`, `GSE103687`, `GSE103688` | Human *BRAF* V600E melanoma bulk treatment-response series (`M229`, `M238`, `M249`, `M395`, `M397`, `SKMEL28`: parental, 48 h, DTP, DTPP, SDR) |
| **NCBI GEO** | `GSE249718` (`BT-40`), `GSE287972` (`STN-49`, `SU-aGBM5`) | Human *BRAF* V600E astrocytic glioma bulk treatment-response RNA-seq and raw counts |
| **NCBI GEO** | `GSE75299` (*n* = 7 pairs), `GSE196434` (*n* = 9 FFPE pairs), `GSE77940` (*n* = 6 relapse pairs) | Paired clinical melanoma bulk baseline vs on-treatment / relapse biopsies |
| **NCBI GEO** | `GSE116237` (Rambow *MEL006* PDX), `GSE72056` (Tirosh patient melanomas), `GSE288791` / `GSM8775515` (murine RCAS-*BRAF* glioma) | Auxiliary single-cell RNA-seq state-resolution and cross-lineage reference cohorts |
