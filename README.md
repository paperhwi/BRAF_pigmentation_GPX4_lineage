# Melanocytic state and basal GPX4 dependency across melanoma and glioma models

This repository accompanies the [v11 manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261203_v11.docx) dated 2026-12-03. It includes the [Markdown manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261203_v11.md), Main Figures 1–7 and Supplementary Figures 1–8, statistical source data, WHO 2021 CNS5 model and patient classification manifests, and reproducibility tables (`S0`–`S10`). All analyses use public, de-identified datasets.

## v11 highlights: WHO 2021 parity, Pan-cancer *BRAF* V600E, DEMETER2 RNAi, and Patient Tumor Validation

- **WHO CNS5 glioma audit & global `LN-464` exclusion**: Group 1 covers 60 Molecular GBM models (55 CRISPR, 50 RNA-matched, 35–36 CTRPv2), Group 2 covers 14 unconfirmed *IDH*-wt/*H3*-wt models, and Group 3 excludes *TB096*, *KNS-42*, *KG-1-C*, and *ACN* melanoma contaminant `LN-464` globally across all outcomes (details in [S9](supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx)).
- **Pan-cancer *BRAF* V600E vs lineage (`n = 1,177` CRISPR, `74` V600E; CTRPv2 `n = 768–808`)**: Lineage explains 23.95% of pan-cancer *GPX4* Chronos variance versus 0.87% for *BRAF* V600E alone (added Δ*R*² = 0.000001, *P* = 0.965); within the 74 *BRAF* V600E models alone, lineage explains 32.5% (*P* = 0.00341; CTRPv2 34.4–44.2%).
- **Orthogonal DEMETER2 RNAi (`n = 711` excl. `LN-464`)**: Reproduces pigmentation–*GPX4* correlation in melanoma (*ρ* = +0.429, *P* = 0.0144; *AXL* − *MITF* *ρ* = −0.503, *P* = 0.00338) and pigmentation-stratified separation from Group 1 Molecular GBM (`<5` *P* = 0.336 versus `≥5` *P* = 0.0297; stronger Group 1 *SLC7A11*/*AIFM2* RNAi dependency).
- **External WHO 2021 CNS5 patient tumors (TCGA `n = 1,099`, TCGA-SKCM `n = 440`, CPTAC-GBM `n = 99` mRNA+MS proteomics, GLASS `n = 222`)**: Confirm cross-lineage divergence, CPTAC mRNA–proteome concordance (*ρ* = 0.55–0.81), and *BRAF* V600E Group 1 patient tumors anchored within the non-V600E Molecular GBM state ([S10](supplement/S10_External_Validation_PanCancer_RNAi_TCGA_CPTAC_GLASS.xlsx)).
- **Model terminology & CTRPv2 endpoint-exclusion (`S7`)**: Figures uniformly separate `Molecular GBM` from treated `BRAF V600E HGAG models` (`BT-40`, `STN-49`, `SU-aGBM5`), with `Fig. 1a` plotting `n = 2, not tested` for Group 1 V600E (`AM-38`, `DBTRG-05MG`).

## Materials and reproduction

| Path | Contents |
| --- | --- |
| [docs/](docs/) | v11 Manuscripts (`.docx`/`.md`) and [reproducibility guide](docs/README_REPRODUCIBILITY.md) |
| [figures/](figures/) | Main Figures 1–7 and Supplementary Figures 1–8 (PNG, TIFF, SVG, PDF) with `source_data/` CSVs |
| [supplement/](supplement/) | `S0`–`S10`, including fixed gene sets, manifests, and Excel workbooks `S8`–`S10` |
| [results/](results/) | Precomputed v10 audit tables and `v11_external_validation_20261203/` (`01a`–`03e`) |
| [scripts/](scripts/) | Reproducible analysis scripts including `v11_external_validation_20261203/` |
| [data/](data/) | [Public dataset accessions and input files](data/README_DATA_SOURCES.md) |
