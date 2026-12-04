# Melanocytic state and basal GPX4 dependency across melanoma and glioma models

This repository accompanies the [v13 manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261204_v13.docx) dated 2026-12-04. It includes the [Markdown manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261204_v13.md), [complete Figure ZIP](artifacts/BRAF_Pigmentation_GPX4_Figures_v13_20261204.zip), figure source data, cohort definitions, and reproducibility tables (`S0`–`S10`). All analyses use public, de-identified datasets.

## v13 audit findings

- In DEMETER2, the four-covariate partial-rank test used 26 residual degrees of freedom. The pigmentation-core partial correlation was −.151 (nominal P=.444).
- In Supplementary Fig. 8b, 127 of the 156 TCGA V600E melanomas were metastatic. Restricting both comparison groups to primary tumors of documented adult age (138 gliomas and 29 melanomas) preserved the direction of the four score differences.
- In GLASS, the ten-score BH q values were .00308 for *AXL* − *MITF* and .0753 for CLEAR lysosome. The matched-gene CPTAC sensitivity reproduced the lysosome-core and CLEAR correlations, and the default-DNA-profile CTRPv2 sensitivity yielded a maximum incremental R² of 0.166 percentage points for the recorded *BRAF* V600E term.

The [updated S10 workbook](supplement/S10_External_Validation_PanCancer_RNAi_TCGA_CPTAC_GLASS.xlsx) and [v13 audit tables](results/v13_audit_20261204/) contain the corrected tests and sensitivity results.

## Main findings

- The WHO CNS5-informed Group 1 screening cohort comprised 60 cell-line models, including 55 CRISPR models. Its median *GPX4* Chronos effect was −1.058 versus −0.474 in 66 melanoma models (P=9.28 × 10⁻¹¹). Group 2 comprises 14 models with unconfirmed adult status or qualifying marker status. `LN-464` was excluded as an outcome observation and retained in the fixed RNA reference.
- **Endpoint-excluded CTRPv2 pan-drug specificity (`S7`, `SuppFig 5d`)**: Adjusting for each entry's endpoint-excluded global mean *z*-AUC yields `0` compounds at BH `q < 0.05` across Group 1 (min `q = 0.951`), Group 1+2 (min `q = 0.963`), and broad glioma (min `q = 0.928`), while melanoma `ML162`, `RSL3`, and `ML210` remain ranked #1–#3 across pigmentation core (`q ≤ 0.00148`) and *MITF* − *AXL* (`q ≤ 0.00186`).
- **Pan-cancer *BRAF* V600E vs lineage (`n = 1,177` CRISPR, `74` V600E; CTRPv2 `n = 768–808`)**: OncoTree lineage explains 23.95% of pan-cancer *GPX4* Chronos variance versus 0.87% for *BRAF* V600E alone (`P = 0.965` added; donor-clustered `P = 0.743`); among the 74 *BRAF* V600E models alone, lineage explains 32.5% (`F`-test `P = 0.00341`; Kruskal–Wallis across 7 lineages `n = 70`, `P = 0.00515`; CTRPv2 17.56–27.65% lineage vs 0.29–0.88% V600E).
- Within 32 melanoma models with both RNAi and Chronos measurements, the unadjusted RNAi correlations with pigmentation core and *AXL* − *MITF* were +.429 and −.503. The pooled Group 1 versus melanoma RNAi contrast had P=.126. The patient-tumor data provide expression and protein abundance comparisons.

## Materials and reproduction

| Path | Contents |
| --- | --- |
| [docs/](docs/) | v13 manuscripts (`.docx`/`.md`) and [reproducibility guide](docs/README_REPRODUCIBILITY.md) |
| [artifacts/](artifacts/) | Complete v13 Figure ZIP with analysis CSVs and supplements |
| [figures/](figures/) | Main Figures 1–7 and Supplementary Figures 1–8 (PNG, TIFF, SVG, PDF) with `source_data/` CSVs |
| [supplement/](supplement/) | Synchronized `S0`–`S10`, including fixed gene sets, manifests, and Excel workbooks `S8`–`S10` |
| [results/](results/) | Precomputed analyses and [v13 audit tables](results/v13_audit_20261204/) |
| [scripts/](scripts/) | Analysis scripts, including the [v13 recalculation](scripts/v13_audit_20261204/recompute_v13_audits.py) |
| [data/](data/) | [Public dataset accessions and input files](data/README_DATA_SOURCES.md) |
