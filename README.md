# Pigmentation-associated expression tracks basal *GPX4* dependency in melanoma: comparison with diffuse glioma

Code, statistical source tables, reproducibility manifests (`S0–S8`), and figures for the manuscript **`docs/BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx`** (Methods, Results, Figures `1–7`, Supplementary Figures `1–6`; synchronized Markdown copy alongside). All analyses use publicly available, de-identified datasets; no new participant data were collected.

## Layout

| Path | Contents |
| :--- | :--- |
| `docs/` | Latest audited manuscript (`BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx` / `.md`) and step-by-step execution notes (`README_REPRODUCIBILITY.md`) |
| `supplement/` | Reproducibility manifests `S0–S8`, including master index `S0`, frozen 26 developmental (`S1`) and mechanistic/basal (`S2`, documenting `GBA1` / Entrez `2629` harmonization) gene sets, single-cell operational IDs (`S3`), statistical & CTRPv2 pan-drug tables (`S4–S7`), and multi-sheet Excel workbook `S8` (`S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx`: per-model DepMap IDs, Cellosaurus RRIDs, donor IDs, Oncotree diagnoses, somatic *BRAF* annotations, per-sample GEO GSM IDs/durations/drugs/matched controls, and CTRPv2 compound IDs) |
| `figures/main/` | Final Main Figures `1–7` (`PDF` / `SVG` / `PNG`, plus `600 dpi` LZW `TIF` for Figure 1 with updated panel `1c` *"GPX4-targeting compound response"*) |
| `figures/supplementary/` | Final Supplementary Figures `1–6` (`PDF` / `SVG` / `PNG`) |
| `figures/source_data/` | Panel-level numerical source data (`*.csv`) underlying Figures `1–7` and Supplementary Figures `1–6` |
| `scripts/` | All Python 3.12 analysis, figure-generation, manuscript-build, and independent audit scripts grouped by stage |
| `results/` | Pre-computed statistical tables, cross-validation metrics, partial correlations, and QA verification logs per stage |
| `data/` | Public accession catalog (`README_DATA_SOURCES.md`) and endpoint helper (`download_public_inputs.py`) |
| `pyproject.toml`, `requirements.txt` | Python 3.12 package specifications |

## Script Stages

- `scripts/verification_20261118/`: Primary DepMap Public 24Q4 CRISPR/RNA & CTRPv2 model harmonization, strict fold-fitted leave-one-donor-out Ridge cross-validation (`full_gene_nested_cv.py`), dose-range/library/medium sensitivities, MAPK-inhibitor bulk RNA-seq & `PyDESeq2` 0.5.4 differential expression (`recalculate_lineage.py`), and paired clinical melanoma biopsy analyses.
- `scripts/mechanistic_dissection_20261120/`: Three-axis basal RNA dissection (pigmentation core vs general lysosome vs cysteine/GSH), 18,888-gene melanoma genome-wide rank analysis, Shapley/LMG and donor-clustered OLS models, bulk persister-stage kinetics, *AIFM2* (FSP1) specificity, and auxiliary scRNA-seq analyses.
- `scripts/revision_20261121_20261128/`: Full CTRPv2 pan-drug specificity screens (`491` glioma and `475` melanoma entries across KEGG lysosome, pigmentation core, *AXL*−*MITF*, and pigment-free melanocytic identity), `GBA1` (Entrez `2629`) audit, identical-fold `State` vs `State + BRAF` comparison, positive-call *BRAF* V600E vs confirmed other-*BRAF* exact dynamic-programming rank CIs, `SU-aGBM5` time-matched control sensitivities, Excel workbook `S8` builder, physical-scale figure builders (`Fig. 1–7`, `Supp. Fig. 1–6`), and the 120-check independent raw-data verification suite.

## Reproducing

Public raw matrices (DepMap Public 24Q4, CTRPv2, and 10 NCBI GEO accessions) are **not** bundled in this repository; retrieve them from the official endpoints listed in `data/README_DATA_SOURCES.md` (`python data/download_public_inputs.py --print-urls`) and follow the execution order in `docs/README_REPRODUCIBILITY.md`. All pre-computed summary tables and figure source data are already included under `results/`, `supplement/`, and `figures/source_data/`.

## Not Included

Multi-gigabyte raw public expression/mutation matrices (~6 GB), local virtual environments, intermediate Word/PDF page raster renders, and superseded historical draft documents.
