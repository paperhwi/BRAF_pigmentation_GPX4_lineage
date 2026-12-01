# Pigmentation-associated expression tracks basal *GPX4* dependency in melanoma: comparison with molecular glioblastoma and high-grade astrocytic glioma

Code, WHO 2021 CNS5 molecular classification tables, statistical source tables, reproducibility manifests (`S0–S9`), and publication figures for the manuscript **`docs/BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.docx`** (Methods, Results, Figures `1–7`, Supplementary Figures `1–6`; synchronized Markdown copy alongside). All analyses use publicly available, de-identified datasets; no new participant data were collected.

## Layout

| Path | Contents |
| :--- | :--- |
| `docs/` | Audited `v9` manuscript (`BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.docx` / `.md`) and step-by-step execution guide (`README_REPRODUCIBILITY.md`) |
| `supplement/` | Reproducibility manifests `S0–S9`, including master index `S0`, frozen 26 developmental (`S1`) and mechanistic/basal (`S2`, documenting `GBA1` / Entrez `2629` harmonization) gene sets, single-cell operational IDs (`S3`), statistical & CTRPv2 pan-drug tables (`S4–S7`), updated multi-sheet model/GEO/CTRPv2 Excel workbook `S8` (`S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx`), and 16-sheet WHO 2021 CNS5 glioma classification & `v9` reanalysis workbook `S9` (`S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`) |
| `figures/main/` | Final Main Figures `1–7` (`600 dpi` `PNG`, `600 dpi` LZW `TIF`, `SVG`, and `PDF`) |
| `figures/supplementary/` | Final Supplementary Figures `1–6` (`600 dpi` `PNG`, `600 dpi` LZW `TIF`, `SVG`, and `PDF`) |
| `figures/source_data/` | Panel-level numerical source data (`*.csv`) underlying Figures `1–7` and Supplementary Figures `1–6` |
| `scripts/` | Python 3.12 analysis, WHO 2021 classification, figure-generation, manuscript-build, and independent audit scripts grouped by stage (`v9` pipeline in `scripts/v9_global_LN464_exclusion_20261201/`) |
| `results/` | Pre-computed statistical tables, WHO 2021 78-record master table, cross-validation metrics, partial correlations, and `v9` global `LN-464`-excluded recomputations (`results/v9_global_LN464_exclusion_20261201/`) |
| `data/` | Public accession catalog (`README_DATA_SOURCES.md`) and endpoint helper (`download_public_inputs.py`) |
| `pyproject.toml`, `requirements.txt` | Python 3.12 package specifications |

## Key WHO 2021 CNS5 & Global `LN-464` Exclusion Updates (`v9`, 2026-12-01)

- **Primary & Secondary Cohorts (`S9`)**: Primary CNS cohort is **WHO 2021 Group 1 (`Molecular Glioblastoma`: `60` union / `55` CRISPR [`53` donors: `2` *BRAF* V600E, `0` other-*BRAF*, `53` no-call] / `50` RNA-matched / `35–36` CTRPv2)**; Secondary CNS cohort is **Group 1 + Group 2 (`IDH`-wt, `H3`-wt: `74` union / `69` CRISPR / `61` RNA-matched / `40–42` CTRPv2)**.
- **Permanent Global Exclusion of `LN-464` (`ACH-000676`)**: Confirmed Cellosaurus *ACN* melanoma cross-contaminant is excluded from **EVERY** analysis, including broad diffuse-glioma sensitivity (`n = 71` CRISPR [`69` donors: `3` V600E, `1` other-*BRAF*, `67` no-call], `63` RNA-matched, `42–44` CTRPv2), pan-cancer *GPX4* (`n = 1,177` total; `1,163` across 24 lineages with `n >= 10`; `CNS/Brain` `#3` `n = 89`), co-essentiality (`n = 1,177`), non-skin pan-cancer (`n = 1,029`), pan-cancer *AIFM2* mRNA (`n = 1,102`), and cross-lineage OLS (`n = 128`).
- **Additional Sensitivity Suites**: Verified across Cellosaurus-clean subsets excluding all eight intra-glioma `Problematic` lines (`U-87 MG`, `SF268`, `SF-172`, `U-118 MG`, `SK-MG-1`, `LN-319`, `LN-443`, `GOS-3`; Group 1 `n = 49`, Group 1+2 `n = 62`, broad `n = 64`) and epithelioid-GBM/PXA-overlap exclusions removing `AM-38` and `DBTRG-05MG` (`n = 53` Group 1, `n = 67` Group 1+2, `n = 66` excluding `NMC-G1`).
- **Treatment-response glioma models (`BT-40`, `STN-49`, `SU-aGBM5`)**: Annotated by source-study diagnoses and *IDH*/*H3*/*CDKN2A/B* status and referred to collectively as ***BRAF* V600E high-grade astrocytic glioma models**.

## Reproducing

Public raw matrices (DepMap Public 24Q4, CTRPv2, and 10 NCBI GEO accessions) are **not** bundled in this repository; retrieve them from the official endpoints listed in `data/README_DATA_SOURCES.md` (`python data/download_public_inputs.py --print-urls`) and follow `docs/README_REPRODUCIBILITY.md`.
