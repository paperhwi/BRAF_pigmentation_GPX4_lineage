# Reproducibility guide for v13

## Recalculate the v13 audit tables

Install [requirements.txt](../requirements.txt). The v13 script reads the checked-in figure source tables, DepMap model scores, CTRPv2 AUC joins, and v12 specimen manifest. It requires the following public inputs:

- DepMap Public 24Q4 `Gene.csv`, `Model.csv`, `OmicsDefaultModelProfiles.csv` and `OmicsSomaticMutationsMAFProfile.maf` under `--depmap-dir`.
- The public cBioPortal CPTAC panel responses `gbm_cptac_2021_mrna_panels_v2.json` and `gbm_cptac_2021_prot_panels_v2.json` under `--cbio-cache`. These are JSON arrays from the `gbm_cptac_2021_mrna` and `gbm_cptac_2021_protein_quantification` profiles. The [external-cohort code](../scripts/v11_external_validation_20261203/03_external_patient_cohorts_validation.py) documents the `/api/molecular-profiles/{profile}/molecular-data/fetch` requests, the CPTAC sample selection, and the panel Entrez mapping from S2 and `Gene.csv`.

```bash
python scripts/v13_audit_20261204/recompute_v13_audits.py --depmap-dir path/to/depmap24Q4 --cbio-cache path/to/cbioportal --out replay_v13
```

The script verifies all six audit tables against the [published v13 tables](../results/v13_audit_20261204/). It recalculates TCGA specimen counts and age/primary-tumor sensitivities, the corrected DEMETER2 partial-rank tests, CPTAC complete-case matched-gene correlations, the GLASS ten-comparison BH adjustment, and the CTRPv2 default-DNA-profile sensitivity.

## Recalculate Supplementary Fig. 5d

Install the packages listed in [requirements.txt](../requirements.txt). Obtain the two DepMap Public 24Q4 files and the two processed CTRPv2 files listed in the [input catalog](../data/README_DATA_SOURCES.md). From the repository root, run:

```bash
python scripts/v10_endpoint_exclusion_20261201/recompute_suppfig5d.py --depmap-dir reanalysis_20261110/data/depmap24Q4 --ctrp-dir reanalysis_20261110/data/CTRPv2 --out replay_suppfig5d
```

The script rebuilds the model-to-drug AUC matrix from the response data and calculates expression scores from the DepMap matrix. The public S7 table supplies the cohort/predictor families, entry names and reference values for comparisons. The script verifies the entry sets, per-entry sample counts, unadjusted and adjusted correlations, and BH-adjusted p-values against S7 before writing the recomputed S7 CSV and `SuppFig5d_background_summary.csv`.

The background pools exclude ML162, RSL3, ML210 and erastin and require measurements in at least 30 Group 1 models or at least 35 models in the other cohorts. For each tested entry, the script removes that entry from the background pool when present and averages the remaining available standardized AUCs within each model. BH correction is applied independently for each cohort, predictor and adjustment analysis.

The [v10 audit outputs](../results/v10_endpoint_exclusion_20261201/) include background summary statistics, classification-rule and age/marker sensitivities, and the RNA reference sensitivity for `LN-464`. S7, the S9 workbook and the Supplementary Fig. 5d source CSVs are synchronized with the v10 manuscript.

## Earlier stages

## 1. Environment Setup

The analysis dependencies are listed below:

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
5. **WHO CNS5-informed 78-model classification and earlier sensitivity analyses**:
   - `scripts/who2021_reanalysis_20261130/` (78-record molecular audit table and WHO 2021 classification)
   - `scripts/v9_global_LN464_exclusion_20261201/01_recompute_v9_all_cohorts_and_pancancer.py`
   - `scripts/v9_global_LN464_exclusion_20261201/02_build_v9_workbooks.py`
   - `scripts/v9_global_LN464_exclusion_20261201/03_build_v9_figures_and_supplements.py`
   - `scripts/v9_global_LN464_exclusion_20261201/04_build_and_verify_v9_docx.py`

## Classification and exclusion scope

- Group 1 is a WHO CNS5-informed screening cohort of 60 cell-line models. It includes 55 CRISPR models (53 donors), 50 RNA-matched CRISPR models and 35–36 CTRPv2 models per probe. Group 1+2 includes 74 models, 69 with CRISPR and 61 with matched RNA. Group 2 covers unconfirmed adult status or qualifying molecular marker status. See Methods and S9 for the cutoffs and hotspot no-call definition.
- `LN-464` (`ACH-000676`) matches `ACN` by STR and SNP profiling. It is excluded as an observation from outcome analyses and benchmarks. Its RNA profile is included in the fixed 1,673-model expression standardization reference. The outcome counts after exclusion are 71 CRISPR and 63 RNA-matched models in the broad glioma cohort, and 1,177 models in the pan-cancer GPX4 benchmark.
- Sensitivity subsets exclude eight Cellosaurus-flagged intra-glioma lines or omit `AM-38` and `DBTRG-05MG` to assess epithelioid-GBM/PXA overlap. The additional Group 1+2 exclusion of `NMC-G1` leaves 66 CRISPR models.


## Earlier pan-cancer and external-cohort analyses

- Scripts in `scripts/v11_external_validation_20261203/` document input retrieval and the original external-cohort analyses. Tumor screening criteria depend on cohort-specific annotation and coverage. The v12 tables include the selected specimens, and v13 supplies the corrected DEMETER2 partial-rank inference in the current S10 workbook.


## v12 Audit & Synchronized Release (`v12`, 2026-12-03)

- Scripts in `scripts/v12_audit_and_external_validation_20261203/` (`replay_v11.py`, `recompute_patient_v12.py`, `build_figures_v12.py`, `revise_text_v12.py`, `finalize_v12.py`) and results in `results/v12_external_validation_20261203/` (`01a`–`03f` CSVs) document the audited `v12` numbers (`NMC-G1 −1.632`, `DBTRG-05MG 12.356`), `S7` endpoint-excluded global *z*-AUC replay (0/440, 0/487, 0/491 adjusted *q* < 0.05 in glioma; melanoma GPX4 inhibitors ranked #1–#3 at *q* ≤ 0.00148 / 0.00186), `S9` `v12_Test_Status` (`n < 3` labeled `Descriptive only`), and `S10` specimen selection manifest (`03f_Selected_Specimens`).
