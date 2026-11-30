# Reproducibility Guide

## 1. Environment Setup

All Python analyses, WHO 2021 CNS5 reclassifications, and figure builders were executed and verified under **Python 3.12**:

```bash
pip install -r requirements.txt
```

Key pinned scientific libraries: `numpy`, `scipy`, `pandas`, `statsmodels`, `scikit-learn`, `pydeseq2==0.5.4`, `anndata`, `matplotlib`, `pillow`, `openpyxl`, `python-docx`.

## 2. Public Data Retrieval & Expected Layout

Raw multi-gigabyte public matrices are retrieved directly from their official sources (`data/README_DATA_SOURCES.md` and `data/download_public_inputs.py`) and placed under the relative directories expected by the analysis scripts:

- `reanalysis_20261110/data/depmap24Q4/` — DepMap Public 24Q4 (`CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv`, `AchillesScreenQCReport.csv`, `OmicsDefaultModelProfiles.csv`, `OmicsSomaticMutations.csv`, `OmicsCNSegmentsProfile.csv`, `OmicsAbsoluteCNSegmentsProfile.csv`, `OmicsAbsoluteCNGene.csv`, `OmicsSignatures.csv`)
- `reanalysis_20261110/data/CTRPv2/` — CTRPv2 post-QC dose–response curves (`CTRPv2.csv`) and compound/cell-line metadata
- GEO bulk & single-cell inputs (`GSE75299`, `GSE103687`, `GSE103688`, `GSE249718`, `GSE287972`, `GSE196434`, `GSE77940`, `GSE116237`, `GSE72056`, `GSE288791`/`GSM8775515`) — complete sample GSM IDs, treatment durations, regimens, and matched control GSM IDs are cataloged in `supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx` and `supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`.

All pre-computed intermediate and final statistical tables are archived under `results/`, `supplement/`, and `figures/source_data/` so every manuscript claim and figure panel can be inspected or re-plotted directly without downloading raw matrices.

## 3. Recommended Execution Order

1. **Basal DepMap 24Q4 & CTRPv2 harmonization + fold-fitted donor CV**:
   - `scripts/verification_20261118/audit_dependency.py`
   - `scripts/verification_20261118/full_gene_nested_cv.py`
   - `scripts/verification_20261118/deeper_sensitivities.py`
   - `scripts/verification_20261118/dose_range_sensitivity.py`
   - `scripts/verification_20261118/nc_specificity_sensitivity.py`
2. **Treatment-response bulk RNA-seq (`BT-40`, `STN-49`, `SU-aGBM5` vs 6 melanoma lines), `PyDESeq2` 0.5.4, and paired clinical biopsies**:
   - `scripts/verification_20261118/recalculate_lineage.py`
   - `scripts/verification_20261118/verify_counts_and_clinical.py`
   - `scripts/verification_20261118/verify_secondary_cohorts.py`
3. **Three-axis mechanistic dissection, persister kinetics, *AIFM2* (FSP1), and scRNA-seq**:
   - `scripts/mechanistic_dissection_20261120/01_basal_axis_dissection.py`
   - `scripts/mechanistic_dissection_20261120/02_persister_ladder_and_glioma_control.py`
   - `scripts/mechanistic_dissection_20261120/03_fsp1_aifm2_specificity.py`
   - `scripts/mechanistic_dissection_20261120/04_deep_checks_and_controls.py`
   - `scripts/mechanistic_dissection_20261120/05_scrna_clinical_and_final_tables.py`
4. **CTRPv2 pan-drug specificity & exact allelic/time-matched sensitivities**:
   - `scripts/revision_20261121_20261128/ctrp_glioma_lysosome_specificity.py`
   - `scripts/revision_20261121_20261128/run_v5_new_analyses.py`
   - `scripts/revision_20261121_20261128/run_v6_audit_and_analyses.py`
5. **WHO 2021 CNS5 78-model glioma molecular reclassification, complete reanalysis (`Group 1`, `Group 1+2`, sensitivities), Excel workbooks `S8` & `S9`, and final `v8` figures/manuscript**:
   - `scripts/who2021_reanalysis_20261130/06_build_who2021_table_and_counts.py`
   - `scripts/who2021_reanalysis_20261130/07_recompute_all_requested_figures_and_stats.py`
   - `scripts/who2021_reanalysis_20261130/08_recompute_secondary_glioma_and_tx_models.py`
   - `scripts/who2021_reanalysis_20261130/08b_pan_drug_and_shared_medium_group1.py`
   - `scripts/who2021_reanalysis_20261130/09_build_who2021_and_updated_s8_workbooks.py`
   - `scripts/who2021_reanalysis_20261130/10_build_all_v8_figures_and_supplements.py`
   - `scripts/who2021_reanalysis_20261130/11_build_and_audit_v8_docx.py`
   - `scripts/who2021_reanalysis_20261130/12_verify_v8_all_claims_and_pdf.py`

## 4. Key Harmonization & Classification Notes

- **WHO 2021 CNS5 3-group glioma classification (`supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`)**:
  - **Group 1 (`Molecular Glioblastoma`, primary basal CNS cohort, `n = 60` union / `55` CRISPR / `50` RNA-matched / `35–36` CTRPv2)**: Adult (`>=18Y`), *IDH1/2*-wildtype, *H3-3A/H3C2*-wildtype, non-contaminant glioma with >=1 of *TERT* promoter C228T/C250T, focal *EGFR* amplification, or whole-chromosome `+7 / -10`.
  - **Group 2 (`IDH-wt, H3-wt Unconfirmed`, `n = 14` union / `14` CRISPR / `11` RNA-matched / `4–6` CTRPv2)**: *IDH*-wildtype, *H3*-wildtype models lacking recorded adult age (`NMC-G1`, `MOG-G-UVW`) or lacking confirmed *TERTp* / focal *EGFR* amp / `+7/-10` (`Group 1 + Group 2` combined: `n = 69` CRISPR / `61` RNA-matched / `40–42` CTRPv2).
  - **Group 3 (`Non-GBM Excluded`, `n = 4`)**: `TB096` (*IDH1* p.R132H), `KNS-42` (16Y pediatric *H3-3A* p.G35V), `KG-1-C` (13Y pediatric *BRAF* V600E + *CDKN2A/B* homdel), and `LN-464` (Cellosaurus-confirmed *ACN* melanoma contaminant).
- **Treatment-response glioma terminology**: `BT-40` (14Y juvenile PXA-like / grade 2–3 astrocytoma, *CDKN2A/B* homdel, *IDH/H3* WT), `STN-49` (13Y pediatric *BRAF* V600E high-grade / epithelioid GBM, *TP53/RB1* mut, *CDKN2A/B* expressed), and `SU-aGBM5` (young-patient *BRAF* V600E GBM, RNA-seq *CDKN2A/B* 0–1 reads with intact *MTAP*) are collectively designated ***BRAF* V600E high-grade astrocytic glioma models**.
- **`GBA1` / `GBA` (Entrez Gene ID `2629`, HGNC:4177)**: Harmonizing `GBA1` <-> `GBA` retains `28/28` measured genes in `Lysosome_CLEAR_Broad` and `80/81` in `Lysosome_KEGG_Broad_Curated`.
