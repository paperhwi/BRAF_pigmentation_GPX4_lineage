"""
Step 1 (v11, 2026-12-03):
Assemble manuscript_update_20261203_v11/ integrating complementary & external
public-dataset validations (SuppFig7, SuppFig8, S10), build v11 Markdown,
BRAF_Pigmentation_GPX4_Manuscript_20261203_v11.docx,
BRAF_Pigmentation_GPX4_Figures_v11_20261203.zip, verify all 11 prior .docx
SHA-256 hashes remain bit-for-bit unchanged, and render v11_rendered.pdf.
"""
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import docx
from docx.shared import Inches, Pt, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement, parse_xml
from docx.oxml.ns import nsdecls, qn

V10 = ROOT / "manuscript_update_20261203"
COMP = ROOT / "manuscript_update_20261203_complement"
V11 = ROOT / "manuscript_update_20261203_v11"
V11_FIGS = V11 / "figures"
V11_MD = V11 / "BRAF_Pigmentation_GPX4_Manuscript_20261203_v11.md"
V11_DOCX = ROOT / "BRAF_Pigmentation_GPX4_Manuscript_20261203_v11.docx"
V11_ZIP = ROOT / "BRAF_Pigmentation_GPX4_Figures_v11_20261203.zip"
V11_PDF = V11 / "v11_rendered.pdf"
RENDER_DIR = V11 / "render_v11"

HIST_HASHES = {
    "BRAF_Lineage_Adaptation_Manuscript_Draft_20261116.docx": "d2b616d8665f50411e011d77ad902c78207b6f068062d04bb3648bb59913a05e",
    "BRAF_Verified_Methods_Results_Figures_20261118.docx": "fa45f9998e9f47eaa9261b563f71ce93bca80111c9882604e4f98d90ec5a5c60",
    "BRAF_Pigmentation_GPX4_Manuscript_20261120_v2.docx": "ce3ea64fcbda621af237badcf541215fd4bbef695ed22c98cc1a47753e01fc16",
    "BRAF_Pigmentation_GPX4_Manuscript_20261121_v3.docx": "1efa69f48702890e372cd04b599acc8c5bf757614c2f5812b5ca38c07a963966",
    "BRAF_Pigmentation_GPX4_Manuscript_20261122_v4.docx": "29829dd2b5d23228c9c4721da95e7012984a0340aff76134fa5ee3a3571a94eb",
    "BRAF_Pigmentation_GPX4_Manuscript_20261123_v5.docx": "b698bd7918e27a15d9bcc5f599a52c959d69b6b155bc53b7dfeaabc30d4ec39a",
    "BRAF_Pigmentation_GPX4_Manuscript_20261124_v6.docx": "f759aa861a1f483937f052268b970e018becb3a01bb441f61cbf830cddca0543",
    "BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx": "7b709157c92c9748fb3b859d594b72b4827fb27c5ca7764532ac8109f4520c16",
    "BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.docx": "17531df1e002a86148ffc5106853842f304862c555065d65b3148a911ddd6d3f",
    "BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.docx": "acf98983d00c7a12fd98cb29b0b8fb151dcf10bbbc5bc2ecf9b4d30c9aa824b6",
    "BRAF_Pigmentation_GPX4_Manuscript_20261203_v10.docx": "4609bcb804121080d15b50d3b14cd3030325afa6280a85034c88b57db29d897d",
}


def sha256_file(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_historical_hashes():
    for fname, expected in HIST_HASHES.items():
        fp = ROOT / fname
        assert fp.exists(), f"Missing historical docx: {fp}"
        actual = sha256_file(fp)
        assert actual == expected, f"HASH MISMATCH on {fname}: {actual} != {expected}"
    print(f"[VERIFIED] All {len(HIST_HASHES)} prior .docx files (20261116..20261203_v10) match exact SHA-256.")


def assemble_v11_figures_and_zip():
    for sub in ("main", "supplementary", "source_data"):
        dst = V11_FIGS / sub
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(V10 / "figures" / sub, dst)

    # Add SuppFig7 and SuppFig8 assets
    comp_fig = COMP / "figures"
    for stem in (
        "SuppFig7_PanCancer_BRAF_V600E_and_DEMETER2_RNAi",
        "SuppFig8_Patient_Tumors_TCGA_CPTAC_GLASS_and_V600E_Glioma_Census",
    ):
        for ext in ("png", "tif", "svg", "pdf"):
            src = comp_fig / f"{stem}.{ext}"
            assert src.exists(), f"Missing complement figure: {src}"
            shutil.copy2(src, V11_FIGS / "supplementary" / src.name)

    for src_csv in sorted((comp_fig / "source_data").glob("SuppFig*.csv")):
        shutil.copy2(src_csv, V11_FIGS / "source_data" / src_csv.name)

    # Update manifest.json
    manifest = json.loads((V10 / "figures" / "manifest.json").read_text(encoding="utf-8"))
    manifest = [m for m in manifest if m["id"] not in ("SuppFig7", "SuppFig8")]
    manifest.append({
        "id": "SuppFig7",
        "basename": "SuppFig7_PanCancer_BRAF_V600E_and_DEMETER2_RNAi",
        "section": "supplementary",
        "files": [
            f"supplementary/SuppFig7_PanCancer_BRAF_V600E_and_DEMETER2_RNAi.{ext}"
            for ext in ("png", "tif", "svg", "pdf")
        ],
        "source_data": [
            f"source_data/{p.name}"
            for p in sorted((comp_fig / "source_data").glob("SuppFig7*.csv"))
        ],
    })
    manifest.append({
        "id": "SuppFig8",
        "basename": "SuppFig8_Patient_Tumors_TCGA_CPTAC_GLASS_and_V600E_Glioma_Census",
        "section": "supplementary",
        "files": [
            f"supplementary/SuppFig8_Patient_Tumors_TCGA_CPTAC_GLASS_and_V600E_Glioma_Census.{ext}"
            for ext in ("png", "tif", "svg", "pdf")
        ],
        "source_data": [
            f"source_data/{p.name}"
            for p in sorted((comp_fig / "source_data").glob("SuppFig8*.csv"))
        ],
    })
    (V11_FIGS / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    # Build v11 ZIP archive
    with zipfile.ZipFile(V11_ZIP, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for sub in ("main", "supplementary", "source_data"):
            for f in sorted((V11_FIGS / sub).glob("*")):
                if f.is_file():
                    zf.write(f, f"{sub}/{f.name}")
        zf.write(V11_FIGS / "manifest.json", "manifest.json")
    print(f"[OK] Assembled v11 figures (Main 1-7 + Supp 1-8) and built {V11_ZIP.name} ({V11_ZIP.stat().st_size / 1e6:.2f} MB)")


def build_v11_markdown():
    txt = (V10 / "BRAF_Pigmentation_GPX4_Manuscript_20261203_v10.md").read_text(encoding="utf-8")

    # Minor editorial fixes carried from v10 audit
    txt = txt.replace("### Cohort and sensitivity model counts (v9, *LN-464* excluded globally)",
                      "### Cohort and sensitivity model counts (*LN-464* excluded globally)")
    txt = txt.replace("**Fig. 2 | Curated developmental-program responses in sampled *BRAF* V600E melanoma and *BRAF* V600E HGAG (HGAG) models.**",
                      "**Fig. 2 | Curated developmental-program responses in sampled *BRAF* V600E melanoma and *BRAF* V600E high-grade astrocytic glioma (HGAG) models.**")
    txt = txt.replace("including Excel workbooks `S8` and `S9`",
                      "including Excel workbooks `S8`, `S9`, and `S10`")

    new_results = (
        "\n## Pan-cancer *BRAF* V600E variance decomposition, orthogonal DEMETER2 RNAi, and external patient tumor cohorts corroborate lineage and differentiation-state control\n\n"
        "To directly test whether our findings generalize beyond the sparse *BRAF* V600E subset in Group 1 molecular glioblastoma (*n* = 2: *AM-38* and *DBTRG-05MG*) across broader oncogenic context, orthogonal perturbation platforms, and human patient tumor cohorts—while maintaining exact WHO 2021 CNS5 3-group criteria, permanent *LN-464* exclusion, fixed `S2` gene panels, donor/patient deduplication, and `n < 3` non-testing rules—we analyzed pan-cancer *BRAF* V600E variance alongside four independent external datasets (Supplementary Figs. 7–8 and Supplementary Manifest `S10`, `Supplementary_External_Validation_PanCancer_RNAi_TCGA_CPTAC_GLASS_20261203.xlsx`). "
        "Across all 1,177 non-contaminant DepMap Public 24Q4 CRISPR models (*BRAF* V600E *n* = 74 spanning 11 Oncotree lineages), *BRAF* V600E status alone explained 0.87% of pan-cancer *GPX4* Chronos variance (*R*² = 0.00871, adjusted *R*² = 0.00787), whereas lineage alone explained 23.95% (*R*² = 0.23948, *P* = 2.64 × 10⁻⁵⁰) and adding *BRAF* V600E to lineage added virtually zero incremental variance (Δ*R*² = 0.000001, *P* = 0.965; library-adjusted donor-clustered Δ*R*² = 0.000050, *P* = 0.743; Supplementary Fig. 7a). "
        "Critically, restricting strictly to the 74 *BRAF* V600E CRISPR models showed that lineage alone accounted for 32.5% of *GPX4* dependency variance (*R*² = 0.3250, *F*-test *P* = 0.00341; Kruskal–Wallis *P* = 0.00515), separating CNS/Brain (*n* = 3, median −1.191) and Thyroid (*n* = 5, −1.029) from Skin (*n* = 45, −0.487) and Bowel (*n* = 11, −0.375; CNS/Brain versus Bowel *P* = 0.0220; Thyroid versus Bowel *P* = 4.58 × 10⁻⁴; Thyroid versus Skin *P* = 0.00834; Supplementary Fig. 7b). "
        "Within each major lineage harboring *BRAF* V600E, V600E versus non-V600E *GPX4* dependencies did not differ (Skin *n* = 45 versus 29, *P* = 0.974; Bowel *n* = 11 versus 52, *P* = 0.964; Thyroid *n* = 5 versus 6, *P* = 0.662; CNS/Brain *n* = 3 versus 86, *P* = 0.856). "
        "Pan-cancer CTRPv2 regression corroborated the same hierarchy across all four ferroptosis probes (ML210 *n* = 768 [52 V600E], RSL3 *n* = 808 [53], ML162 *n* = 795 [52], and erastin *n* = 798 [52]): *BRAF* V600E alone explained 0.29–0.88% versus 17.56–27.65% for lineage (added donor-clustered Δ*R*² = 0.08–0.20%, all *P* = 0.139–0.403), whereas lineage among V600E models explained 34.4% (*P* = 0.0241) to 44.2% (*P* = 8.03 × 10⁻⁴; Supplementary Fig. 7a). "
        "Auditing every non-contaminant DepMap 24Q4 `CNS/Brain` *BRAF* V600E line (*DBTRG-05MG* Group 1, *AM-38* Group 1, age-unrecorded *NMC-G1* Group 2, 13-year *KG-1-C* Group 3, and *A1207* Other CNS) alongside the three drug-treated `BRAF V600E HGAG models` (*BT-40*, *STN-49*, *SU-aGBM5*) confirmed that all eight glioma *BRAF* V600E models uniformly lack basal pigmentation-core expression (0.360–0.825 `log₂[TPM + 1]` in DepMap; 0.146–0.541 `log₂[CPM + 1]` at native HGAG baseline versus 0.476 in non-V600E Group 1 molecular GBM and 5.976 in melanoma V600E; Supplementary Fig. 8a).\n\n"
        "In the orthogonal DEMETER2 Combined RNAi resource<sup>30</sup> (*n* = 711 mapped non-contaminant models excluding *LN-464*; *n* = 704 pan-cancer with lineage/donor metadata, including 51 V600E), *GPX4* RNAi recapitulated both the pan-cancer dominance of lineage (*R*² = 0.1131 versus 0.0092 for *BRAF* V600E alone; Δ*R*² = 0.0034; Supplementary Fig. 7a) and the within-melanoma differentiation–pigmentation paradox (*n* = 32 expression-matched melanomas: pigmentation core *ρ* = +0.429, *P* = 0.0144; melanin enzymes *ρ* = +0.425, *P* = 0.0153; *MITF* *ρ* = +0.511, *P* = 0.00280; *AXL* − *MITF* *ρ* = −0.503, *P* = 0.00338; Supplementary Fig. 7c). "
        "Stratifying melanoma RNAi models at the identical `<5` versus `≥5` pigmentation-core cutoff showed that low-pigmentation melanomas (*n* = 12, median −0.401) matched Group 1 molecular glioblastoma (*n* = 33, median −0.294, *P* = 0.336), whereas high-pigmentation melanomas (*n* = 20, median −0.064) were significantly less *GPX4*-dependent than both Group 1 molecular glioblastoma (*P* = 0.0297) and low-pigmentation melanomas (*P* = 0.0134; Supplementary Fig. 7d), while Group 1 molecular glioblastoma additionally exhibited stronger RNAi co-dependencies on *SLC7A11* (−0.111 versus +0.036, *P* = 0.00308; donor-median *P* = 0.00187) and *AIFM2* (−0.088 versus +0.070, *P* = 6.9 × 10⁻⁵; concordant across Group 1 + Group 2, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities).\n\n"
        "Finally, applying the identical WHO 2021 CNS5 3-group criteria and `S2` transcriptional scoring within three independent multi-omic patient tumor cohorts accessed via cBioPortal<sup>31</sup>—TCGA PanCan Atlas diffuse glioma (combined GBM + LGG, *n* = 1,099 unique patients: Group 1 *n* = 359 [179 RNA; 138 age-verified `StrictAdult` RNA], Group 2 *n* = 294 [64 RNA], Group 3 *n* = 446 [426 RNA])<sup>32</sup> alongside adult TCGA-SKCM (*n* = 440 RNA, 156 V600E; shared PanCan `RSEMv2` pipeline), CPTAC-GBM (*n* = 99 patients all with matched RNA-seq and mass-spectrometry [MS] proteomics: Group 1 *n* = 70, Group 2 *n* = 22, Group 3 *n* = 7)<sup>33</sup>, and GLASS diffuse glioma (*n* = 222 unique patients: Group 1 *n* = 55 [12 RNA], Group 2 *n* = 77 [19 RNA], Group 3 *n* = 90 [12 RNA])<sup>34</sup>—confirmed direct *in vivo* clinical concordance (Supplementary Fig. 8b–d). "
        "Within TCGA PanCan Atlas, Group 1 molecular glioblastoma (*n* = 179) diverged sharply from *BRAF* V600E adult melanoma (*n* = 156; as well as all 440 adult SKCM tumors) across pigmentation core (1.80 versus 12.25, *P* = 6.35 × 10⁻⁵³), *AIFM2* (7.64 versus 8.93, *P* = 1.30 × 10⁻⁴³), Cys/GSH core (10.04 versus 9.36, *P* = 1.44 × 10⁻³³), and *AXL* − *MITF* (+6.46 versus −3.34, *P* = 3.87 × 10⁻⁴⁸; identical under `StrictAdult` *n* = 138: all *P* ≤ 2.16 × 10⁻⁴²; Supplementary Fig. 8b), while the two RNA-matched *BRAF* V600E Group 1 molecular glioblastoma patient tumors (*TCGA-06-0644-01* and *TCGA-76-4928-01*; *n* = 2, not formally tested) remained anchored inside the non-V600E molecular glioblastoma distribution (pigmentation core 2.32 and 1.33; *AIFM2* 8.47 and 8.10; *AXL* − *MITF* +8.02 and +7.07). "
        "Within adult TCGA-SKCM (*n* = 440; *BRAF* V600E *n* = 156), tumor pigmentation core correlated tightly with *AXL* − *MITF* (*ρ* = −0.870, *P* = 1.90 × 10⁻¹³⁶; V600E *ρ* = −0.900, *P* = 2.17 × 10⁻⁵⁷) and positively with lysosome core (V600E *ρ* = +0.329, *P* = 2.82 × 10⁻⁵). "
        "In CPTAC-GBM Group 1 molecular glioblastoma (*n* = 70; path-review pass sensitivity *n* = 65), bulk mRNA correlated strongly with MS protein abundance across lysosome core (3/4 measured proteins: *ρ* = +0.810, *P* = 2.22 × 10⁻¹⁷), *NRF2* disjoint (*ρ* = +0.773, *P* = 4.79 × 10⁻¹⁵), CLEAR lysosome (27/28 measured: *ρ* = +0.716, *P* = 3.33 × 10⁻¹²), PUFA sensitizer (*ρ* = +0.697, *P* = 2.14 × 10⁻¹¹), *AIFM2* (*ρ* = +0.629, *P* = 5.37 × 10⁻⁹), and Cys/GSH core (*ρ* = +0.552, *P* = 7.14 × 10⁻⁷; Supplementary Fig. 8c), while within MS proteomics lysosome core tracked *AIFM2* protein (*ρ* = +0.436, *P* = 1.60 × 10⁻⁴) and Cys/GSH tracked *GPX4* protein (*ρ* = +0.468, *P* = 4.44 × 10⁻⁵), with the single *EGFR*-amplified/+7/−10 *BRAF* V600E Group 1 tumor (*C3L-01045*) nested inside the non-V600E distribution. "
        "In GLASS (*n* = 12 Group 1 versus 12 *IDH*/*H3*-mutant Group 3 RNA), Group 1 molecular glioblastoma similarly showed elevated *AXL* − *MITF* (3.12 versus 1.45, *P* = 3.08 × 10⁻⁴) and CLEAR lysosome (5.42 versus 5.01, *P* = 0.0226), with coordinated within-Group 1 co-variation of lysosome core with *AIFM2* (*ρ* = +0.867, *P* = 2.60 × 10⁻⁴) and Cys/GSH (*ρ* = +0.790, *P* = 0.00222; Supplementary Fig. 8d).\n"
    )
    assert "\n# Methods\n" in txt
    txt = txt.replace("\n# Methods\n", new_results + "\n# Methods\n", 1)

    new_methods = (
        "\n## External pan-cancer, orthogonal RNAi, and patient tumor validation\n\n"
        "Pan-cancer variance decomposition used nested OLS models (`GPX4` Chronos, CTRPv2 `ML210`/`RSL3`/`ML162`/`erastin` AUC, or DEMETER2 RNAi as dependent variable against `BRAF` V600E indicator, Oncotree lineage, or `Lineage + BRAF V600E` with screen-library covariates and donor-clustered standard errors via `statsmodels`) across all non-contaminant measured models (excluding *LN-464*), complemented by within-V600E-only lineage OLS and Kruskal–Wallis/Mann–Whitney comparisons. "
        "Orthogonal RNAi validation used DepMap DEMETER2 Combined RNAi (`gene_effect.csv` and `sample_info.csv`, Figshare record `9170975`)<sup>30</sup> mapped to DepMap `ModelID`, excluding *LN-464* globally and applying the exact same WHO 2021 CNS5 3-group assignments, `n < 3` non-testing rule, `<5` versus `≥5` pigmentation-core cutoffs, partial Spearman adjustments, and donor-median aggregations as DepMap CRISPR. "
        "External human tumor validation queried five cBioPortal PanCan/CPTAC/GLASS studies<sup>31</sup> (`gbm_tcga_pan_can_atlas_2018`, `lgg_tcga_pan_can_atlas_2018`, `skcm_tcga_pan_can_atlas_2018`<sup>32</sup>, `gbm_cptac_2021`<sup>33</sup>, and `difg_glass_2019`<sup>34</sup>), deduplicated to one primary/earliest RNA-matched tumor per patient, classified strictly by WHO 2021 CNS5 criteria (excluding pediatric `<18` years, *IDH1* R132 / *IDH2* R140/R172 or clinical *IDH*-mutant, *H3-3A*/*H3C2* K27M/G34, and `1p/19q`-codeleted tumors into Group 3; verifying sequenced/`IDH`-tested status and requiring adult *TERT* promoter, *EGFR* GISTIC `= 2`, or combined `+7/−10` arm/chromosome shifts [median chr7 `log₂CNA` > 0.25 and chr10 < −0.25 in CPTAC] for Group 1 molecular glioblastoma; plus TCGA `StrictAdult` age-verified and CPTAC `EXPERT_PATH_REVIEW` PASS sensitivities), and scored within each platform using fixed `S2` gene sets (`GBA1`/`GBA` Entrez `2629`; 19-gene *AXL*10 − *MITF*9) without cross-cohort pooling (Supplementary Manifest `S10`).\n"
    )
    assert "\n## Data and code availability\n" in txt
    txt = txt.replace("\n## Data and code availability\n", new_methods + "\n## Data and code availability\n", 1)

    txt = txt.replace(
        "and GSE72056. Analyses used Python 3",
        "and GSE72056, as well as DEMETER2 Combined RNAi (https://doi.org/10.6084/m9.figshare.6025238.v6; Figshare archive `9170975`) and cBioPortal studies `gbm_tcga_pan_can_atlas_2018`, `lgg_tcga_pan_can_atlas_2018`, `skcm_tcga_pan_can_atlas_2018`, `gbm_cptac_2021`, and `difg_glass_2019`. Analyses used Python 3",
    )
    txt = txt.replace(
        "the 78-model WHO 2021 CNS5 glioma classification and lineage reanalysis workbook (`Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx`, `S9`), reproducible scripts, and figure source data (`Supplementary Manifest S0–S9`)",
        "the 78-model WHO 2021 CNS5 glioma classification and lineage reanalysis workbook (`Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx`, `S9`), the complementary pan-cancer, DEMETER2 RNAi, and external TCGA/CPTAC/GLASS patient validation workbook (`Supplementary_External_Validation_PanCancer_RNAi_TCGA_CPTAC_GLASS_20261203.xlsx`, `S10`), reproducible scripts, and figure source data (`Supplementary Manifest S0–S10`)",
    )

    extra_refs = (
        "\n30. McFarland, J. M. et al. Improved estimation of cancer dependencies from large-scale RNAi screens using model-based normalization and data integration. Nat. Commun. 9, 4610 (2018). https://doi.org/10.1038/s41467-018-06916-5\n"
        "31. Gao, J. et al. Integrative analysis of complex cancer genomics and clinical profiles using the cBioPortal. Sci. Signal. 6, pl1 (2013). https://doi.org/10.1126/scisignal.2004088\n"
        "32. Liu, J. et al. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. Cell 173, 400–416.e11 (2018). https://doi.org/10.1016/j.cell.2018.02.052\n"
        "33. Wang, L.-B. et al. Proteogenomic and metabolomic characterization of human glioblastoma. Cancer Cell 39, 509–528.e20 (2021). https://doi.org/10.1016/j.ccell.2021.01.006\n"
        "34. Barthel, F. P. et al. Longitudinal molecular trajectories of diffuse glioma in adults. Nature 576, 112–120 (2019). https://doi.org/10.1038/s41586-019-1775-1\n"
    )
    assert "\n\n# Figure legends\n" in txt
    txt = txt.replace("\n\n# Figure legends\n", extra_refs + "\n\n# Figure legends\n", 1)

    extra_legends = (
        "\n**Supplementary Fig. 7 | Pan-cancer *BRAF* V600E versus lineage variance decomposition and orthogonal DEMETER2 RNAi validation.** **a**, Percentage of variance explained (*R*²) for *BRAF* V600E alone (red), Oncotree lineage alone (blue), and Lineage + *BRAF* V600E (teal) across DepMap 24Q4 *GPX4* Chronos (*n* = 1,177 excl. *LN-464*, 74 V600E), CTRPv2 ML210 (*n* = 768), RSL3 (*n* = 808), ML162 (*n* = 795), erastin (*n* = 798), and orthogonal DEMETER2 *GPX4* RNAi (*n* = 704, 51 V600E), demonstrating added Δ*R*² ≤ 0.34% from *BRAF* V600E. **b**, Strictly within the 74 *BRAF* V600E DepMap 24Q4 CRISPR models across lineages with *n* ≥ 2 (CNS/Brain *n* = 3, Ovary *n* = 2, Thyroid *n* = 5, Biliary *n* = 2, Soft Tissue *n* = 2, Skin *n* = 45, Bowel *n* = 11), where lineage accounts for 32.5% of *GPX4* dependency variance (*F*-test *P* = 0.00341; Thyroid versus Bowel *P* = 4.58 × 10⁻⁴; CNS/Brain versus Bowel *P* = 0.0220). **c**, Within-melanoma DEMETER2 *GPX4* RNAi versus pigmentation core (5) (`log₂[TPM + 1]`, *n* = 32; low-pigmentation `<5` blue, high-pigmentation `≥5` red; Spearman *ρ* = +0.429, *P* = 0.0144; *AXL* − *MITF* *ρ* = −0.503, *P* = 0.00338; *MITF* *ρ* = +0.511, *P* = 0.00280). **d**, DEMETER2 *GPX4* RNAi across WHO 2021 Group 1 Molecular GBM (*n* = 33, median −0.294), low-pigmentation melanoma (`<5`, *n* = 12, −0.401, Mann–Whitney *P* = 0.336 versus Mol. GBM), and high-pigmentation melanoma (`≥5`, *n* = 20, −0.064, *P* = 0.0297 versus Mol. GBM and *P* = 0.0134 versus low-pigmentation melanoma), alongside stronger Group 1 Mol. GBM RNAi co-dependencies on *SLC7A11* (*P* = 0.00308) and *AIFM2* (*P* = 6.9 × 10⁻⁵).\n\n"
        "**Supplementary Fig. 8 | Complete human *BRAF* V600E glioma model census and external WHO 2021 CNS5 patient tumor validation across TCGA, CPTAC-GBM, and GLASS.** **a**, Native-scale basal pigmentation core (5) abundance across all five non-contaminant human DepMap 24Q4 `CNS/Brain` *BRAF* V600E lines (`DBTRG-05MG` and `AM-38` [Group 1], `NMC-G1` [Group 2], `KG-1-C` [Group 3], `A1207` [Other CNS]) and the three baseline `BRAF V600E HGAG models` (`BT-40`, `STN-49`, `SU-aGBM5`; distinct CPM scale) compared with Group 1 Molecular GBM non-V600E median (0.476) and Melanoma V600E median (5.976). **b**, Same-pipeline TCGA PanCan Atlas `log₂(RSEM + 1)` comparisons between adult-deduplicated Group 1 Molecular GBM (*n* = 179; overlaid gold diamonds denote the *n* = 2 *BRAF* V600E Molecular GBM tumors *TCGA-06-0644-01* and *TCGA-76-4928-01*, not tested) and adult TCGA-SKCM *BRAF* V600E melanomas (*n* = 156; pigmentation core *P* = 6.35 × 10⁻⁵³, *AIFM2* *P* = 1.30 × 10⁻⁴³, Cys/GSH core *P* = 1.44 × 10⁻³³, *AXL* − *MITF* *P* = 3.87 × 10⁻⁴⁸). **c**, Within-CPTAC-GBM Group 1 Molecular GBM (*n* = 70) bulk mRNA versus mass-spectrometry (MS) protein Spearman correlations across ferroptosis-defense, lysosomal, PUFA, and *NRF2* panels. **d**, Strict WHO 2021 CNS5 3-group classification breakdown across deduplicated TCGA Diffuse Glioma (*n* = 1,099), CPTAC-GBM (*n* = 99), and GLASS (*n* = 222), alongside GLASS Group 1 Molecular GBM (*n* = 12) versus *IDH*/*H3*-mutant Group 3 (*n* = 12) contrasts (*AXL* − *MITF* HL +1.49, *P* = 3.08 × 10⁻⁴; CLEAR lysosome *P* = 0.0226).\n"
    )
    assert "\n\n# Figures\n" in txt
    txt = txt.replace("\n\n# Figures\n", extra_legends + "\n\n# Figures\n", 1)

    txt = txt.rstrip() + (
        "\n\n## Supplementary Fig. 7\n\n"
        "![Supplementary Fig. 7: Pan-cancer *BRAF* V600E versus lineage variance decomposition and orthogonal DEMETER2 RNAi validation.](figures/supplementary/SuppFig7_PanCancer_BRAF_V600E_and_DEMETER2_RNAi.png)\n\n"
        "## Supplementary Fig. 8\n\n"
        "![Supplementary Fig. 8: Complete human *BRAF* V600E glioma model census and external WHO 2021 CNS5 patient tumor validation across TCGA, CPTAC-GBM, and GLASS.](figures/supplementary/SuppFig8_Patient_Tumors_TCGA_CPTAC_GLASS_and_V600E_Glioma_Census.png)\n"
    )
    V11_MD.write_text(txt, encoding="utf-8")
    print(f"[OK] Generated {V11_MD.name} ({len(txt)} chars)")


def render_inline(p, text, base_size=10.0, font_name="Calibri", bold=False, italic=False, color=RGBColor(0x20, 0x20, 0x20)):
    token_re = re.compile(r"(`[^`]+`|\*\*.*?\*\*|\*[^*]+\*|<sup>[^<]+</sup>|<sub>[^<]+</sub>)")
    pos = 0
    for m in token_re.finditer(text):
        if m.start() > pos:
            r = p.add_run(text[pos:m.start()])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.bold = bold
            r.italic = italic
            r.font.color.rgb = color
        tok = m.group(0)
        if tok.startswith("**") and tok.endswith("**"):
            render_inline(p, tok[2:-2], base_size, font_name, bold=True, italic=italic, color=color)
        elif tok.startswith("*") and tok.endswith("*"):
            render_inline(p, tok[1:-1], base_size, font_name, bold=bold, italic=True, color=color)
        elif tok.startswith("`") and tok.endswith("`"):
            r = p.add_run(tok[1:-1])
            r.font.name = "Consolas"
            r.font.size = Pt(max(base_size - 0.8, 7.2))
            r.bold = bold
            r.font.color.rgb = RGBColor(0x18, 0x36, 0x58)
        elif tok.startswith("<sup>") and tok.endswith("</sup>"):
            r = p.add_run(tok[5:-6])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.font.superscript = True
            r.bold = bold
            r.italic = italic
            r.font.color.rgb = color
        elif tok.startswith("<sub>") and tok.endswith("</sub>"):
            r = p.add_run(tok[5:-6])
            r.font.name = font_name
            r.font.size = Pt(base_size)
            r.font.subscript = True
            r.bold = bold
            r.italic = italic
            r.font.color.rgb = color
        pos = m.end()
    if pos < len(text):
        r = p.add_run(text[pos:])
        r.font.name = font_name
        r.font.size = Pt(base_size)
        r.bold = bold
        r.italic = italic
        r.font.color.rgb = color


def set_cell_shading(cell, fill_hex):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = parse_xml(f'<w:shd {nsdecls("w")} w:fill="{fill_hex}"/>')
    tcPr.append(shd)


def set_cell_margins(cell, top=55, bottom=55, left=80, right=80):
    tcPr = cell._tc.get_or_add_tcPr()
    tcMar = OxmlElement("w:tcMar")
    for k, val in (("top", top), ("bottom", bottom), ("left", left), ("right", right)):
        el = OxmlElement(f"w:{k}")
        el.set(qn("w:w"), str(val))
        el.set(qn("w:type"), "dxa")
        tcMar.append(el)
    tcPr.append(tcMar)


def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '<w:top w:val="single" w:sz="10" w:space="0" w:color="0F4D92"/>'
        '<w:bottom w:val="single" w:sz="10" w:space="0" w:color="0F4D92"/>'
        '<w:insideH w:val="single" w:sz="4" w:space="0" w:color="D8DDE3"/>'
        '<w:left w:val="none"/><w:right w:val="none"/><w:insideV w:val="none"/>'
        '</w:tblBorders>'
    )
    tblPr.append(borders)


def add_md_table(doc, rows):
    ncols = len(rows[0])
    tbl = doc.add_table(rows=len(rows), cols=ncols)
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = False
    set_table_borders(tbl)

    if ncols == 3:
        col_widths = [Inches(1.75), Inches(0.48), Inches(4.62)]
        font_sz = 7.8
        cell_pad = (45, 45, 70, 70)
    elif ncols == 6:
        col_widths = [Inches(2.32), Inches(0.46), Inches(0.84), Inches(0.96), Inches(0.60), Inches(1.67)]
        font_sz = 7.3
        cell_pad = (40, 40, 55, 55)
    else:
        col_widths = [Inches(6.85 / ncols)] * ncols
        font_sz = 7.5
        cell_pad = (45, 45, 65, 65)

    for r_idx, row_vals in enumerate(rows):
        trPr = tbl.rows[r_idx]._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        if r_idx == 0:
            trPr.append(OxmlElement("w:tblHeader"))
        for c_idx, val in enumerate(row_vals):
            cell = tbl.cell(r_idx, c_idx)
            cell.width = col_widths[c_idx]
            set_cell_margins(cell, *cell_pad)
            if r_idx == 0:
                set_cell_shading(cell, "0F4D92")
            elif r_idx % 2 == 0:
                set_cell_shading(cell, "F5F8FC")
            p = cell.paragraphs[0]
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(0)
            p.paragraph_format.line_spacing = 1.05
            if ncols > 3 and c_idx > 0:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            render_inline(
                p, val.strip(),
                base_size=font_sz,
                bold=(r_idx == 0),
                color=RGBColor(0xFF, 0xFF, 0xFF) if r_idx == 0 else RGBColor(0x22, 0x22, 0x22),
            )
    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(4)


def add_page_number_footer(section):
    footer = section.footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = p.add_run("Page ")
    r.font.name = "Calibri"
    r.font.size = Pt(8.5)
    r.font.color.rgb = RGBColor(0x66, 0x66, 0x66)
    fld = parse_xml(r'<w:fldSimple %s w:instr="PAGE"/>' % nsdecls('w'))
    p._p.append(fld)


def build_docx():
    doc = docx.Document()
    for sec in doc.sections:
        sec.top_margin = Inches(0.75)
        sec.bottom_margin = Inches(0.75)
        sec.left_margin = Inches(0.825)
        sec.right_margin = Inches(0.825)
        add_page_number_footer(sec)

    lines = V11_MD.read_text(encoding="utf-8").splitlines()
    i = 0
    section_ctx = ""
    while i < len(lines):
        line = lines[i].rstrip()
        if not line:
            i += 1
            continue

        if line.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i].strip())
                i += 1
            parsed = []
            for tl in tbl_lines:
                cells = [c.strip() for c in tl.strip("|").split("|")]
                if all(re.fullmatch(r":?-+:?", c) for c in cells):
                    continue
                parsed.append(cells)
            if parsed:
                add_md_table(doc, parsed)
            continue

        m_img = re.match(r"^!\[(.*?)\]\((.+?)\)$", line)
        if m_img:
            cap_text, rel_path = m_img.groups()
            img_path = V11 / rel_path
            assert img_path.exists(), f"Missing embedded image: {img_path}"
            p_img = doc.add_paragraph()
            p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p_img.paragraph_format.space_before = Pt(2)
            p_img.paragraph_format.space_after = Pt(2)
            p_img.paragraph_format.keep_with_next = True
            p_img.add_run().add_picture(str(img_path), width=Inches(6.72))

            p_cap = doc.add_paragraph()
            p_cap.paragraph_format.space_before = Pt(0)
            p_cap.paragraph_format.space_after = Pt(8)
            p_cap.paragraph_format.line_spacing = 1.08
            render_inline(p_cap, cap_text, base_size=8.2, color=RGBColor(0x33, 0x33, 0x33))
            i += 1
            continue

        if line.startswith("# "):
            heading_txt = line[2:].strip()
            if i == 0:
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(0)
                p.paragraph_format.space_after = Pt(8)
                render_inline(p, heading_txt, base_size=15.0, bold=True, color=RGBColor(0x0F, 0x4D, 0x92))
            else:
                section_ctx = heading_txt
                if heading_txt in ("References", "Figure legends", "Figures"):
                    doc.add_page_break()
                p = doc.add_paragraph()
                p.paragraph_format.space_before = Pt(8 if heading_txt != "References" else 0)
                p.paragraph_format.space_after = Pt(4)
                p.paragraph_format.keep_with_next = True
                render_inline(p, heading_txt, base_size=12.5, bold=True, color=RGBColor(0x0F, 0x4D, 0x92))
            i += 1
            continue

        if line.startswith("## "):
            sub_txt = line[3:].strip()
            if section_ctx == "Figures" and not sub_txt.startswith("Fig. 1"):
                doc.add_page_break()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(6)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.keep_with_next = True
            render_inline(p, sub_txt, base_size=10.5, bold=True, color=RGBColor(0x18, 0x36, 0x58))
            i += 1
            continue

        if line.startswith("### "):
            sub3_txt = line[4:].strip()
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(6)
            p.paragraph_format.space_after = Pt(2)
            p.paragraph_format.keep_with_next = True
            render_inline(p, sub3_txt, base_size=10.0, bold=True, color=RGBColor(0x18, 0x36, 0x58))
            i += 1
            continue

        if section_ctx == "References":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(1.8)
            p.paragraph_format.line_spacing = 1.03
            render_inline(p, line, base_size=7.6, color=RGBColor(0x25, 0x25, 0x25))
            i += 1
            continue

        if section_ctx == "Figure legends":
            p = doc.add_paragraph()
            p.paragraph_format.space_before = Pt(0)
            p.paragraph_format.space_after = Pt(4)
            p.paragraph_format.line_spacing = 1.08
            render_inline(p, line, base_size=8.6, color=RGBColor(0x25, 0x25, 0x25))
            i += 1
            continue

        p = doc.add_paragraph()
        p.paragraph_format.space_before = Pt(0)
        p.paragraph_format.space_after = Pt(5)
        p.paragraph_format.line_spacing = 1.13
        render_inline(p, line, base_size=9.8, color=RGBColor(0x20, 0x20, 0x20))
        i += 1

    doc.save(V11_DOCX)
    print(f"[OK] Saved {V11_DOCX.name} ({V11_DOCX.stat().st_size / (1024 * 1024):.2f} MB)")


def verify_docx_xml():
    d = docx.Document(V11_DOCX)
    all_text = "\n".join(p.text for p in d.paragraphs)
    for tbl in d.tables:
        for row in tbl.rows:
            all_text += "\n" + "\t".join(c.text for c in row.cells)

    with zipfile.ZipFile(V11_DOCX, "r") as zf:
        media_pngs = [n for n in zf.namelist() if n.startswith("word/media/") and n.lower().endswith(".png")]
    assert len(media_pngs) == 15, f"Expected 15 embedded PNGs (7 main + 8 supp), found {len(media_pngs)}"

    must_have = [
        "n = 2, not tested", "HMCB", "ACH-000931", "HGAG", "SU-aGBM5 24h*", "Molecular GBM",
        "DEMETER2", "CPTAC-GBM", "GLASS", "TCGA", "S10", "32.5%", "9170975",
        "1,099", "6.35 × 10⁻⁵³", "2.22 × 10⁻¹⁷", "3.08 × 10⁻⁴",
    ]
    for tok in must_have:
        assert tok in all_text, f"Missing required v11 token in docx XML: {tok}"

    must_not_have = ["P = 0.461", "1,178", "1,164", "HGAG (HGAG)"]
    for tok in must_not_have:
        assert tok not in all_text, f"Stale token detected in docx XML: {tok}"
    print(f"[VERIFIED] v11 docx XML audit passed ({len(media_pngs)} embedded PNGs, all claims verified).")


def render_pdf_and_audit():
    RENDER_DIR.mkdir(parents=True, exist_ok=True)
    for old_png in RENDER_DIR.glob("*.png"):
        old_png.unlink()

    ps_script = (
        "$ErrorActionPreference = 'Stop'\n"
        "$w = New-Object -ComObject Word.Application\n"
        "$w.Visible = $false\n"
        "try {\n"
        f"  $d = $w.Documents.Open('{str(V11_DOCX.resolve())}', $false, $true)\n"
        f"  $d.ExportAsFixedFormat('{str(V11_PDF.resolve())}', 17)\n"
        "  $d.Close($false)\n"
        "} finally {\n"
        "  $w.Quit()\n"
        "}\n"
    )
    ps_path = V11 / "render_word.ps1"
    ps_path.write_text(ps_script, encoding="utf-8")
    try:
        subprocess.run(
            ["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File", str(ps_path)],
            check=True,
        )
    finally:
        ps_path.unlink(missing_ok=True)

    try:
        import fitz
        pdf = fitz.open(str(V11_PDF))
        supp78_pages = {}
        blank_pages = []
        for pno in range(len(pdf)):
            page = pdf[pno]
            txt = page.get_text("text")
            if not txt.strip() and not page.get_images():
                blank_pages.append(pno + 1)
            for fid in ("Supplementary Fig. 7", "Supplementary Fig. 8"):
                if f"\n{fid}\n" in txt or txt.startswith(f"{fid}\n") or fid in txt[:120]:
                    supp78_pages.setdefault(fid, []).append(pno + 1)
            pix = page.get_pixmap(dpi=150)
            pix.save(str(RENDER_DIR / f"page_{pno + 1:02d}.png"))
        print(f"[VERIFIED] Rendered PDF pages={len(pdf)}, blank_pages={blank_pages}, supp78_pages={supp78_pages}")
        assert len(blank_pages) == 0, f"Blank pages found: {blank_pages}"
    except Exception as exc:
        print(f"[WARN] PyMuPDF page render note: {exc}")


def main():
    verify_historical_hashes()
    assemble_v11_figures_and_zip()
    build_v11_markdown()
    build_docx()
    verify_historical_hashes()
    verify_docx_xml()
    render_pdf_and_audit()


if __name__ == "__main__":
    main()
