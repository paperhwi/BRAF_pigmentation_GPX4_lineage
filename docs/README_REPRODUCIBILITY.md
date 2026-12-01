# Reproducibility Guide (`v9`, 2026-12-01)

## 1. Environment Setup

All Python analyses, WHO 2021 CNS5 reclassifications, and figure builders were executed and verified under **Python 3.12**:

```bash
pip install -r requirements.txt
```

Key libraries: `numpy`, `scipy`, `pandas`, `statsmodels`, `scikit-learn`, `pydeseq2==0.5.4`, `anndata`, `matplotlib`, `pillow`, `openpyxl`, `python-docx`.

## 2. Public Data Retrieval & Expected Layout

Raw multi-gigabyte public matrices are retrieved directly from their official sources (`data/README_DATA_SOURCES.md` and `data/download_public_inputs.py`):

- `reanalysis_20261110/data/depmap24Q4/` — DepMap Public 24Q4 (`CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv`, `AchillesScreenQCReport.csv`, `OmicsDefaultModelProfiles.csv`, `OmicsSomaticMutations.csv`, `OmicsCNSegmentsProfile.csv`, `OmicsAbsoluteCNSegmentsProfile.csv`, `OmicsAbsoluteCNGene.csv`, `OmicsSignatures.csv`)
- `reanalysis_20261110/data/CTRPv2/` — CTRPv2 post-QC dose-response curves (`CTRPv2.csv`) and metadata
- GEO bulk & single-cell inputs (`GSE75299`, `GSE103687`, `GSE103688`, `GSE249718`, `GSE287972`, `GSE196434`, `GSE77940`, `GSE116237`, `GSE72056`, `GSE288791`/`GSM8775515`) — complete sample GSM IDs, durations, regimens, and matched control GSM IDs are cataloged in `supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx` and `supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`.

## 3. Recommended Execution Order

1. **Basal DepMap 24Q4 & CTRPv2 harmonization + fold-fitted donor CV**: `scripts/verification_20261118/`
2. **Treatment-response bulk RNA-seq (`BT-40`, `STN-49`, `SU-aGBM5` vs 6 melanoma lines), `PyDESeq2` 0.5.4, and clinical biopsies**: `scripts/verification_20261118/`
3. **Three-axis mechanistic dissection, persister kinetics, *AIFM2* (FSP1), and scRNA-seq**: `scripts/mechanistic_dissection_20261120/`
4. **CTRPv2 pan-drug specificity & allelic/time-matched sensitivities**: `scripts/revision_20261121_20261128/`
5. **WHO 2021 CNS5 78-record glioma molecular audit (`v8` baseline + `v9` global *LN-464* exclusion & sensitivity suite)**:
   - `scripts/who2021_reanalysis_20261130/` (78-record molecular audit table and WHO 2021 classification)
   - `scripts/v9_global_LN464_exclusion_20261201/01_recompute_v9_all_cohorts_and_pancancer.py`
   - `scripts/v9_global_LN464_exclusion_20261201/02_build_v9_workbooks.py`
   - `scripts/v9_global_LN464_exclusion_20261201/03_build_v9_figures_and_supplements.py`
   - `scripts/v9_global_LN464_exclusion_20261201/04_build_and_verify_v9_docx.py`

## 4. Key WHO 2021 & Global *LN-464* Exclusion Summary (`v9`)

- **Primary CNS cohort — Group 1 (`Molecular Glioblastoma`)**: `n = 60` union (`55` CRISPR [53 donors], `50` RNA-matched, `35–36` CTRPv2).
- **Secondary CNS cohort — Group 1 + Group 2 (`IDH`-wt, `H3`-wt)**: `n = 74` union (`69` CRISPR [67 donors], `61` RNA-matched, `40–42` CTRPv2).
- **Permanent global exclusion of `LN-464` (`ACH-000676`)**: Cellosaurus-confirmed *ACN* melanoma cross-contaminant excluded from EVERY cohort and benchmark in `v9`, including broad diffuse-glioma sensitivity (`n = 71` CRISPR, `63` RNA-matched, `42–44` CTRPv2), pan-cancer *GPX4* (`n = 1,177` total; `1,163` in >=10 lineages; `CNS/Brain n = 89`), co-essentiality (`n = 1,177`), non-skin pan-cancer (`n = 1,029`), pan-cancer *AIFM2* (`n = 1,102`), and cross-lineage OLS (`n = 128`).
- **Additional prespecified sensitivities**: Cellosaurus-clean subsets excluding 8 intra-glioma `Problematic` lines (`n = 49` Group 1, `n = 62` Group 1+2, `n = 64` broad) and epithelioid-GBM/PXA-overlap subsets excluding `AM-38` and `DBTRG-05MG` (`n = 53` Group 1, `n = 67` Group 1+2, `n = 66` with `NMC-G1`).
