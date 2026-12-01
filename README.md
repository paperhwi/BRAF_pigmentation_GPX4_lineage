# Melanocytic state and basal GPX4 dependency across melanoma and glioma models

This repository accompanies the [v10 manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261201_v10.docx) dated 2026-12-01. It includes the [Markdown manuscript](docs/BRAF_Pigmentation_GPX4_Manuscript_20261201_v10.md), publication figures, statistical source data, and reproducibility tables. The analyses use public, de-identified datasets.

## v10 audit and reanalysis

- Group 1 is a WHO CNS5-informed cell-line screening cohort with 60 models (55 CRISPR, 50 RNA-matched, 36 in CTRPv2). The classification rules in Methods and [S9](supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx) describe the cutoffs used to assign these models. Group 2 covers models whose adult status or qualifying molecular feature was unconfirmed.
- `LN-464` is excluded as an outcome observation. Its RNA profile remains in the fixed 1,673-model DepMap expression standardization reference.
- Supplementary Fig. 5d applies endpoint-excluded global mean standardized AUC across all tested cohort–predictor families. The [S7 table](supplement/S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv) contains 3,318 rechecked entries. The [background summary](results/v10_endpoint_exclusion_20261201/SuppFig5d_background_summary.csv) reports adjusted minimum BH q values of .951, .963 and .928 for Group 1, Group 1+2 and broad glioma, respectively.
- Figure 7 summarizes cell-cycle transcript-score declines during MAPK inhibition and basal GPX4 results from independent screening cohorts. Stronger basal GPX4 dependency in Group 1 and the association of GPX4-targeting compound response with melanocytic state were retained.

## Materials and reproduction

| Path | Contents |
| --- | --- |
| [docs/](docs/) | Manuscripts and [reproducibility guide](docs/README_REPRODUCIBILITY.md) |
| [figures/](figures/) | Main Figures 1–7 and Supplementary Figures 1–6 as PNG, TIFF, SVG and PDF, with panel-level source CSVs |
| [supplement/](supplement/) | S0–S9, including gene sets, sample manifests, statistical tables, and S8/S9 workbooks |
| [results/](results/) | Precomputed analyses and v10 audit sensitivity tables |
| [scripts/](scripts/) | Analysis scripts, including the [v10 S7 recalculation](scripts/v10_endpoint_exclusion_20261201/recompute_suppfig5d.py) |
| [data/](data/) | [Public dataset accessions and input files](data/README_DATA_SOURCES.md) |
