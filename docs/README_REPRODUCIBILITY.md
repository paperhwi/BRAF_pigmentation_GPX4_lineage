# Reproducibility Guide

## 1. Environment Setup

All Python analyses and figure builders were executed and verified under **Python 3.12**:

```bash
pip install -r requirements.txt
```

Key pinned scientific libraries: `numpy`, `scipy`, `pandas`, `statsmodels`, `scikit-learn`, `pydeseq2==0.5.4`, `anndata`, `matplotlib`, `pillow`, `openpyxl`, `python-docx`.

## 2. Public Data Retrieval & Expected Layout

Raw multi-gigabyte public matrices are retrieved directly from their official sources (`data/README_DATA_SOURCES.md` and `data/download_public_inputs.py`) and placed under the original relative directories expected by the analysis scripts:

- `reanalysis_20261110/data/depmap24Q4/` — DepMap Public 24Q4 (`CRISPRGeneEffect.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `Model.csv`, `AchillesScreenQCReport.csv`, `OmicsDefaultModelProfiles.csv`, `OmicsSomaticMutationsMAFProfile.maf`)
- `reanalysis_20261110/data/CTRPv2/` — CTRPv2 post-QC dose–response curves and compound/cell-line metadata
- GEO bulk & single-cell inputs (`GSE75299`, `GSE103687`, `GSE103688`, `GSE249718`, `GSE287972`, `GSE196434`, `GSE77940`, `GSE116237`, `GSE72056`, `GSE288791`/`GSM8775515`) — complete sample GSM IDs, treatment durations, regimens, and matched control GSM IDs are cataloged in `supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx`.

All pre-computed intermediate and final statistical tables are archived under `results/`, `supplement/`, and `figures/source_data/` so every manuscript claim and figure panel can also be inspected or re-plotted directly without downloading raw matrices.

## 3. Recommended Execution Order

1. **Basal DepMap 24Q4 & CTRPv2 harmonization + fold-fitted donor CV**:
   - `scripts/verification_20261118/audit_dependency.py`
   - `scripts/verification_20261118/full_gene_nested_cv.py`
   - `scripts/verification_20261118/deeper_sensitivities.py`
   - `scripts/verification_20261118/dose_range_sensitivity.py`
   - `scripts/verification_20261118/nc_specificity_sensitivity.py`
2. **Treatment-response bulk RNA-seq, `PyDESeq2` 0.5.4, and paired clinical biopsies**:
   - `scripts/verification_20261118/recalculate_lineage.py`
   - `scripts/verification_20261118/verify_counts_and_clinical.py`
   - `scripts/verification_20261118/verify_secondary_cohorts.py`
3. **Three-axis mechanistic dissection, persister kinetics, *AIFM2* (FSP1), and scRNA-seq**:
   - `scripts/mechanistic_dissection_20261120/01_basal_axis_dissection.py`
   - `scripts/mechanistic_dissection_20261120/02_persister_ladder_and_glioma_control.py`
   - `scripts/mechanistic_dissection_20261120/03_fsp1_aifm2_specificity.py`
   - `scripts/mechanistic_dissection_20261120/04_deep_checks_and_controls.py`
   - `scripts/mechanistic_dissection_20261120/05_scrna_clinical_and_final_tables.py`
4. **CTRPv2 pan-drug specificity, exact allelic/time-matched sensitivities, Excel workbook `S8`, and final v7 figures/manuscript**:
   - `scripts/revision_20261121_20261128/ctrp_glioma_lysosome_specificity.py`
   - `scripts/revision_20261121_20261128/run_v5_new_analyses.py`
   - `scripts/revision_20261121_20261128/run_v6_audit_and_analyses.py`
   - `scripts/revision_20261121_20261128/build_reproducibility_excel.py`
   - `scripts/revision_20261121_20261128/build_all_f4p_figures_v6.py`
   - `scripts/revision_20261121_20261128/build_fig1_v7_png_tif_svg.py`
   - `scripts/revision_20261121_20261128/build_and_audit_v7_docx.py`
   - `scripts/revision_20261121_20261128/independent_reaudit_v6_all_numbers.py`

## 4. Key Harmonization Notes

- **`GBA1` / `GBA` (Entrez Gene ID `2629`, HGNC:4177)**: DepMap Public 24Q4 (`GBA (2629)`) and bulk GEO matrices store glucosylceramidase beta 1 under legacy symbol `GBA` (distinct from non-lysosomal `GBA2 (57704)`). Harmonizing `GBA1` <-> `GBA` retains `28/28` measured genes in `Lysosome_CLEAR_Broad` and `80/81` in `Lysosome_KEGG_Broad_Curated` (only `HEXDC` absent in DepMap 24Q4).
- **Exact positive-call *BRAF* rank CIs**: Computed via exact dynamic programming over the complete combinatorial Mann–Whitney *U* distribution (matching R `wilcox.test(..., conf.int = TRUE, exact = TRUE)`): melanoma *GPX4* Chronos `V600E` (*n* = 45) vs confirmed `other BRAF` (*n* = 6) Hodges–Lehmann shift `−0.177`, exact 95% rank CI `−0.555` to `+0.026` (exact coverage `95.34%`, *P* = `0.0934`); donor-median (*n* = 38 vs 5) HL `−0.166`, exact 95% rank CI `−0.610` to `+0.107` (exact coverage `95.12%`, *P* = `0.226`).
