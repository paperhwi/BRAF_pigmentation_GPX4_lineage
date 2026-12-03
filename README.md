# Melanocytic state and basal GPX4 dependency across melanoma and glioma models

This repository accompanies the [v12 manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261203_v12.docx) dated 2026-12-03. It includes the [Markdown manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261203_v12.md), Main Figures 1–7 and Supplementary Figures 1–8, statistical source data, WHO CNS5-informed model and patient classification manifests, and reproducibility tables (`S0`–`S10`). All analyses use public, de-identified datasets.

## v12 highlights: audited data values, `S7` endpoint-excluded replay, `n < 3` descriptive rule, and external validation

- **WHO CNS5-informed glioma audit & global `LN-464` exclusion (`S9`)**: Group 1 covers 60 models from 57 donors (55 CRISPR, 50 RNA-matched, 35–36 CTRPv2; recorded age ≥18, no *IDH*/*H3* hotspot calls, ≥1 of *TERTp*, focal *EGFR* amp, or `+7/−10`), Group 2 covers 14 unconfirmed models (including `NMC-G1` at *GPX4* Chronos `−1.632` and `DBTRG-05MG` ML210 AUC `12.356` in Group 1), and Group 3 excludes *TB096*, *KNS-42*, *KG-1-C*, and *ACN* contaminant `LN-464` as outcome observations (`LN-464` retained only in the fixed RNA reference). All allelic strata with `n < 3` are presented descriptively without formal hypothesis tests (`S9` `v12_Test_Status`).
- **Endpoint-excluded CTRPv2 pan-drug specificity (`S7`, `SuppFig 5d`)**: Adjusting for each entry's endpoint-excluded global mean *z*-AUC yields `0` compounds at BH `q < 0.05` across Group 1 (min `q = 0.951`), Group 1+2 (min `q = 0.963`), and broad glioma (min `q = 0.928`), while melanoma `ML162`, `RSL3`, and `ML210` remain ranked #1–#3 across pigmentation core (`q ≤ 0.00148`) and *MITF* − *AXL* (`q ≤ 0.00186`).
- **Pan-cancer *BRAF* V600E vs lineage (`n = 1,177` CRISPR, `74` V600E; CTRPv2 `n = 768–808`)**: OncoTree lineage explains 23.95% of pan-cancer *GPX4* Chronos variance versus 0.87% for *BRAF* V600E alone (`P = 0.965` added; donor-clustered `P = 0.743`); among the 74 *BRAF* V600E models alone, lineage explains 32.5% (`F`-test `P = 0.00341`; Kruskal–Wallis across 7 lineages `n = 70`, `P = 0.00515`; CTRPv2 17.56–27.65% lineage vs 0.29–0.88% V600E).
- **DEMETER2 Combined RNAi (`n = 711` excl. `LN-464`, `704` pan-cancer)**: Lineage explains 11.31% versus 0.92% for V600E alone (added Δ*R*² = 0.00341, donor-clustered `P = 0.0337`). Within melanoma (`n = 32`), *GPX4* RNAi tracks pigmentation core (*ρ* = +0.429, `P = 0.0144`) and *AXL* − *MITF* (*ρ* = −0.503, `P = 0.00338`); pooled Group 1 vs melanoma (`−0.294` vs `−0.101`, `P = 0.126`) resolves upon `<5` / `≥5` pigmentation stratification (`<5` `P = 0.336` vs `≥5` `P = 0.0297` and `0.0134`), alongside stronger Group 1 *SLC7A11* (`P = 0.00308`) and *AIFM2* (`P = 6.94 × 10⁻⁵`) RNAi dependency.
- **External patient tumor cohorts (`S10`, TCGA `n = 1,099`, TCGA-SKCM `n = 440`, CPTAC-GBM `n = 99`, GLASS `n = 222`)**: Within-pipeline TCGA Group 1 (`n = 179`) diverges sharply from SKCM V600E (`n = 156`, `P = 6.35 × 10⁻⁵³` to `1.44 × 10⁻³³`), remaining significant across all four measures in `StrictAdult` (`n = 138`, max nominal `P = 1.01 × 10⁻³⁰`). CPTAC-GBM (`n = 70` Group 1) shows strong mRNA–MS protein concordance for lysosome core (*ρ* = +0.810, `P = 2.22 × 10⁻¹⁷`), CLEAR lysosome (+0.716), and *AIFM2* (+0.629), versus weaker individual *GPX4* (*ρ* = +0.227, `P = 0.0584`). GLASS primary Group 1 (`n = 12`) exceeds *IDH*-mutant Group 3 (`n = 12`) in *AXL* − *MITF* (`P = 3.08 × 10⁻⁴`) and CLEAR lysosome (`P = 0.0226`). Selected specimen IDs are cataloged in `S10` (`03f_Selected_Specimens`).

## Materials and reproduction

| Path | Contents |
| --- | --- |
| [docs/](docs/) | v12 Manuscripts (`.docx`/`.md`) and [reproducibility guide](docs/README_REPRODUCIBILITY.md) |
| [figures/](figures/) | Main Figures 1–7 and Supplementary Figures 1–8 (PNG, TIFF, SVG, PDF) with `source_data/` CSVs |
| [supplement/](supplement/) | Synchronized `S0`–`S10`, including fixed gene sets, manifests, and Excel workbooks `S8`–`S10` |
| [results/](results/) | Precomputed audit tables and `v12_external_validation_20261203/` (`01a`–`03f`) |
| [scripts/](scripts/) | Reproducible analysis scripts including `v12_audit_and_external_validation_20261203/` |
| [data/](data/) | [Public dataset accessions and input files](data/README_DATA_SOURCES.md) |
