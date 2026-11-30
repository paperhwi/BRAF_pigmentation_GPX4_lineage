# Pigmentation-associated expression tracks basal *GPX4* dependency in melanoma: comparison with molecular glioblastoma and high-grade astrocytic glioma

Code, WHO 2021 CNS5 molecular classification tables, statistical source tables, reproducibility manifests (`S0–S9`), and publication figures for the manuscript **`docs/BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx`** (Methods, Results, Figures `1–7`, Supplementary Figures `1–6`; synchronized Markdown copy alongside). All analyses use publicly available, de-identified datasets; no new participant data were collected.

## Layout

| Path | Contents |
| :--- | :--- |
| `docs/` | Latest WHO 2021 CNS5 audited manuscript (`BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx` / `.md`) and step-by-step execution notes (`README_REPRODUCIBILITY.md`) |
| `supplement/` | Reproducibility manifests `S0–S9`, including master index `S0`, frozen 26 developmental (`S1`) and mechanistic/basal (`S2`, documenting `GBA1` / Entrez `2629` harmonization) gene sets, single-cell operational IDs (`S3`), statistical & CTRPv2 pan-drug tables (`S4–S7`), updated multi-sheet model/GEO/CTRPv2 Excel workbook `S8` (`S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx`), and 13-sheet WHO 2021 CNS5 glioma classification & reanalysis workbook `S9` (`S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx`) |
| `figures/main/` | Final Main Figures `1–7` (`600 dpi` `PNG`, `600 dpi` LZW `TIF`, `SVG`, and `PDF`) |
| `figures/supplementary/` | Final Supplementary Figures `1–6` (`600 dpi` `PNG`, `600 dpi` LZW `TIF`, `SVG`, and `PDF`) |
| `figures/source_data/` | Panel-level numerical source data (`*.csv`) underlying Figures `1–7` and Supplementary Figures `1–6` |
| `scripts/` | All Python 3.12 analysis, WHO 2021 classification, figure-generation, manuscript-build, and independent audit scripts grouped by stage |
| `results/` | Pre-computed statistical tables, WHO 2021 78-model master table, cross-validation metrics, partial correlations, and QA verification logs per stage |
| `data/` | Public accession catalog (`README_DATA_SOURCES.md`) and endpoint helper (`download_public_inputs.py`) |
| `pyproject.toml`, `requirements.txt` | Python 3.12 package specifications |

## Key WHO 2021 CNS5 Updates (`v8`)

- **78-model DepMap 24Q4 & CTRPv2 glioma molecular audit (`S9`)**: Partitioned historical `Diffuse Glioma` lines (`72` CRISPR [`64` RNA-matched], `44` CTRPv2) into **Group 1 (`Molecular Glioblastoma`, primary basal CNS cohort: `60` union / `55` CRISPR / `50` RNA-matched / `35–36` CTRPv2)**, **Group 2 (`IDH-wt, H3-wt Unconfirmed`: `14` union / `14` CRISPR / `11` RNA-matched / `4–6` CTRPv2; `Group 1 + Group 2` = `69` / `61` / `40–42`)**, and **Group 3 (`Non-GBM Excluded`, `n = 4`: `TB096` [*IDH1* p.R132H], `KNS-42` [16Y *H3-3A* p.G35V], `KG-1-C` [13Y *BRAF* V600E + *CDKN2A/B* homdel], and `LN-464` [Cellosaurus-confirmed *ACN* melanoma cross-contaminant])**, retaining the historical `n = 72` catalog plus strict DepMap-only (`n = 47`), Cellosaurus-clean (`n = 49` / `62`), and PXA-stringent (`n = 53` / `66`) checks as sensitivities.
- **Treatment-response glioma models (`BT-40`, `STN-49`, `SU-aGBM5`)**: Annotated by exact source-study diagnoses and *IDH*/*H3*/*CDKN2A/B* status and referred to collectively as ***BRAF* V600E high-grade astrocytic glioma models**.

## Reproducing

Public raw matrices (DepMap Public 24Q4, CTRPv2, and 10 NCBI GEO accessions) are **not** bundled in this repository; retrieve them from the official endpoints listed in `data/README_DATA_SOURCES.md` (`python data/download_public_inputs.py --print-urls`) and follow the execution order in `docs/README_REPRODUCIBILITY.md`. All pre-computed summary tables and figure source data are already included under `results/`, `supplement/`, and `figures/source_data/`.
