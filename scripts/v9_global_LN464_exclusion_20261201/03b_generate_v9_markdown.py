"""
Helper script (v9, 2026-12-01):
Generate BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.md from v8.md using
exact target-verified replacements, add the Cohort Sample Sizes table before
### Fixed gene sets, and scan for any stale legacy numbers.
"""
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
V8_MD = ROOT / "manuscript_update_20261130/BRAF_Pigmentation_GPX4_Manuscript_20261130_v8.md"
V9_MD = ROOT / "manuscript_update_20261201/BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.md"

txt = V8_MD.read_text(encoding="utf-8")


def sub_once(s: str, old: str, new: str) -> str:
    cnt = s.count(old)
    assert cnt == 1, f"Expected 1 occurrence of:\n  {old[:120]}\nfound {cnt}"
    return s.replace(old, new, 1)


def sub_all(s: str, old: str, new: str) -> str:
    cnt = s.count(old)
    assert cnt >= 1, f"Expected >=1 occurrence of:\n  {old[:120]}"
    return s.replace(old, new)


# 1. WHO 2021 classification intro & LN-464 permanent exclusion (L7)
txt = sub_once(
    txt,
    "(72 CRISPR models [64 RNA-matched] and 44 unique CTRPv2 models [6 CTRPv2-only]) against 2021 World Health Organization CNS5 (WHO CNS5) molecular criteria<sup>1–3,28,29</sup> (Supplementary Manifest `S9`, `Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261130.xlsx`).",
    "(71 non-contaminant CRISPR models [63 RNA-matched] plus Cellosaurus-confirmed melanoma cross-contaminant *LN-464*, and 44 unique CTRPv2 models [6 CTRPv2-only]) against 2021 World Health Organization CNS5 (WHO CNS5) molecular criteria<sup>1–3,28,29</sup> (Supplementary Manifest `S9`, `Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx`).",
)
txt = sub_once(
    txt,
    "and Cellosaurus-confirmed *ACN* melanoma cross-contaminant *LN-464* expressing *TYR*/*DCT*/*TYRP1*/*PMEL*/*MLANA*/*MITF* [CRISPR+RNA]; eight intra-glioma Cellosaurus `Problematic` lines were retained with explicit clean-subset sensitivities).",
    "and Cellosaurus-confirmed *ACN* melanoma cross-contaminant *LN-464* expressing *TYR*/*DCT*/*TYRP1*/*PMEL*/*MLANA*/*MITF* [*LN-464* was permanently excluded from EVERY downstream analysis, including legacy broad sensitivity (*n* = 71 CRISPR, 63 RNA-matched) and pan-cancer benchmarks]; eight intra-glioma Cellosaurus `Problematic` lines (*U-87 MG*, *SF268*, *SF-172*, *U-118 MG*, *SK-MG-1*, *LN-319*, *LN-443*, and *GOS-3*) were retained in primary/secondary cohorts with explicit clean-subset sensitivities alongside epithelioid-GBM/PXA-overlap sensitivity analyses excluding *AM-38* and *DBTRG-05MG*).",
)

# 2. Fig 1a within-lineage & MDE (L9)
txt = sub_once(
    txt,
    "and in the original 72-model broad diffuse-glioma catalog (*n* = 4 versus 68 [including *LN-464*]; −1.028 versus −1.047, *P* = 0.785).",
    "in the broad diffuse-glioma sensitivity cohort excluding *LN-464* (*n* = 71 CRISPR: *n* = 3 V600E versus 68 without a recorded V600E call [1 confirmed other-*BRAF*, 67 no-call]; median −1.191 versus −1.047, *P* = 0.968, Hodges–Lehmann shift −0.026; donor-median *P* = 0.989 across 3 versus 66 donors), in Cellosaurus-clean subsets excluding eight intra-glioma problematic lines (Group 1 *n* = 2 versus 47, *P* = 0.435; Group 1 + Group 2 *n* = 3 versus 59, *P* = 1.000; broad *n* = 3 versus 61, *P* = 1.000), and after excluding *AM-38* and *DBTRG-05MG* (Group 1 *n* = 0 versus 53; Group 1 + Group 2 *n* = 1 versus 66, *P* = 0.388).",
)
txt = sub_once(
    txt,
    "original *n* = 72 sensitivity: 4 versus 1, −1.028 versus −0.981, exact *P* = 1.000; 0 other-*BRAF* models in CTRPv2 glioma). Because normal-approximation 80%-power minimum detectable mean shifts were 1.552 Chronos units in Group 1 molecular glioblastoma (1.217 in Group 1 + Group 2; 1.040 in original *n* = 72) versus 0.281 in melanoma",
    "broad *n* = 71 sensitivity excluding *LN-464*: 3 versus 1, −1.191 versus −0.981, exact *P* = 1.000; 0 other-*BRAF* models in CTRPv2 glioma). Because normal-approximation 80%-power minimum detectable mean shifts were 1.552 Chronos units in Group 1 molecular glioblastoma (1.217 in Group 1 + Group 2; 1.200 in broad *n* = 71) versus 0.281 in melanoma",
)

# 3. Fig 1b between-lineage & Pan-cancer (L11)
txt = sub_once(
    txt,
    "and across all five prespecified cohort sensitivities—Group 1 + Group 2 combined (*n* = 69 versus 66: median −1.036, Hodges–Lehmann −0.567, *P* = 1.18 × 10⁻¹⁰; library-adjusted *β* = −0.380, *P* = 4.04 × 10⁻⁶; shared-medium *P* = 0.0163, 1.57 × 10⁻⁴, and 0.0317), strict DepMap-only Group 1 excluding literature-sourced *TERTp*/*EGFR* calls (*n* = 47: median −1.025, *P* = 1.51 × 10⁻⁹), Cellosaurus-clean Group 1 (*n* = 49: −1.058, *P* = 1.34 × 10⁻¹⁰) and Group 1 + Group 2 (*n* = 62: −1.047, *P* = 7.98 × 10⁻¹¹), PXA-stringent Group 1 excluding *AM-38*/*DBTRG-05MG* (*n* = 53: −1.058, *P* = 7.27 × 10⁻¹¹) and Group 1 + Group 2 (*n* = 66: −1.031, *P* = 1.59 × 10⁻¹⁰), and the original *n* = 72 diffuse-glioma catalog (−1.047, *P* = 4.74 × 10⁻¹¹; *β* = −0.387, *P* = 1.70 × 10⁻⁶)—whereas *SLC7A11* knockout showed no detected lineage difference (+0.087 versus +0.100 in Group 1, *P* = 0.773; +0.106 in Group 1 + Group 2, *P* = 0.655; +0.105 in original *n* = 72, *P* = 0.638; Fig. 1b). Across all 1,178 measured models in DepMap (1,164 models across 24 broad Oncotree lineages with *n* ≥ 10), broad CNS/Brain ranked #3 (*n* = 90, median −1.043) whereas Skin ranked #22 (*n* = 74, median −0.486; Supplementary Fig. 1a)",
    "and across all prespecified cohort sensitivities—Group 1 + Group 2 combined (*n* = 69 versus 66: median −1.036, Hodges–Lehmann −0.567, *P* = 1.18 × 10⁻¹⁰; library-adjusted *β* = −0.380, *P* = 4.04 × 10⁻⁶; shared-medium *P* = 0.0163, 1.57 × 10⁻⁴, and 0.0317), strict DepMap-only Group 1 excluding literature-sourced *TERTp*/*EGFR* calls (*n* = 47: median −1.025, *P* = 1.51 × 10⁻⁹), Cellosaurus-clean subsets excluding all eight intra-glioma problematic lines (Group 1 *n* = 49: −1.058, *P* = 1.34 × 10⁻¹⁰, *β* = −0.460, *P* = 8.38 × 10⁻⁷; Group 1 + Group 2 *n* = 62: −1.047, *P* = 7.98 × 10⁻¹¹, *β* = −0.407, *P* = 1.42 × 10⁻⁶; broad *n* = 64: −1.072, *P* = 3.17 × 10⁻¹¹), epithelioid-GBM/PXA-overlap exclusions removing *AM-38* and *DBTRG-05MG* (Group 1 *n* = 53: −1.058, *P* = 7.27 × 10⁻¹¹, *β* = −0.445, *P* = 7.26 × 10⁻⁷; Group 1 + Group 2 *n* = 67: −1.036, *P* = 9.87 × 10⁻¹¹, and additionally excluding *NMC-G1* *n* = 66: −1.031, *P* = 1.59 × 10⁻¹⁰), and the broad diffuse-glioma sensitivity cohort excluding *LN-464* (*n* = 71 versus 66: −1.058, Hodges–Lehmann −0.579, *P* = 4.98 × 10⁻¹¹; donor-median *P* = 1.24 × 10⁻¹⁰; *β* = −0.389, *P* = 2.07 × 10⁻⁶)—whereas *SLC7A11* knockout showed no detected lineage difference (+0.087 versus +0.100 in Group 1, *P* = 0.773; +0.106 in Group 1 + Group 2, *P* = 0.655; +0.106 in broad *n* = 71, *P* = 0.607; Fig. 1b). Across all 1,177 measured non-contaminant models in DepMap (excluding *LN-464*; 1,163 models across 24 broad Oncotree lineages with *n* ≥ 10), broad CNS/Brain ranked #3 (*n* = 89, median −1.050) whereas Skin ranked #22 (*n* = 74, median −0.486; Supplementary Fig. 1a)",
)

# 4. Fig 1c CTRPv2 (L13)
txt = sub_once(
    txt,
    "in the original *n* = 42–44 diffuse-glioma catalog (ML210 10.495 [*q* = 0.00437], RSL3 7.526 [*q* = 8.93 × 10⁻⁵], ML162 8.936 [*q* = 2.54 × 10⁻⁵], erastin 13.523 [*q* = 0.00269]), and across strict DepMap-only (*n* = 32), Cellosaurus-clean (*n* = 31–32), PXA-stringent (*n* = 34)",
    "in the broad diffuse-glioma catalog excluding *LN-464* (*n* = 42–44; *LN-464* lacked a CTRPv2 profile: ML210 10.495 [*q* = 0.00437], RSL3 7.526 [*q* = 8.93 × 10⁻⁵], ML162 8.936 [*q* = 2.54 × 10⁻⁵], erastin 13.523 [*q* = 0.00269]), and across strict DepMap-only (*n* = 32), Cellosaurus-clean (Group 1 *n* = 31–32: ML210 *q* = 0.00424, RSL3 *q* = 3.89 × 10⁻⁴, ML162 *q* = 3.26 × 10⁻⁴, erastin *q* = 0.00424; Group 1 + Group 2 *n* = 36–38: *q* = 0.0118 to 1.49 × 10⁻⁴), *AM-38*/*DBTRG-05MG*-excluded PXA-overlap sensitivities (Group 1 *n* = 34: ML210 *q* = 0.00238, RSL3 *q* = 2.30 × 10⁻⁴, ML162 *q* = 7.20 × 10⁻⁵, erastin *q* = 0.00336; Group 1 + Group 2 *n* = 38–40: *q* = 0.00552 to 3.60 × 10⁻⁵)",
)

# 5. Fig 5c,d State proxies & Co-essentiality (L37)
txt = sub_once(
    txt,
    "and the original *n* = 64 diffuse-glioma catalog (*ρ* = −0.131 to −0.167, *q* ≥ 0.516)",
    "Cellosaurus-clean Group 1 (*n* = 45: *ρ* = −0.292 to +0.073, all *P* ≥ 0.051), *AM-38*/*DBTRG-05MG*-excluded Group 1 (*n* = 48: *ρ* = −0.171 to −0.016, all *P* ≥ 0.244), and the broad diffuse-glioma catalog excluding *LN-464* (*n* = 63, 62 donors: *ρ* = −0.139 to −0.181, all *P* ≥ 0.155)",
)
txt = sub_once(
    txt,
    "Across all 1,178 DepMap models, Oncotree-centered *GPX4* co-essentiality highlighted canonical selenocysteine biosynthesis and incorporation factors (*EEFSEC* *r* = 0.520, *PSTK* 0.499, *SEPSECS* 0.383, *SEPHS2* 0.365, *SECISBP2* 0.246; Oncotree-plus-library residualized 0.505–0.259; Fig. 5d)",
    "Across all 1,177 non-contaminant DepMap models (excluding *LN-464*), Oncotree-centered *GPX4* co-essentiality highlighted canonical selenocysteine biosynthesis and incorporation factors (*EEFSEC* *r* = 0.520, *PSTK* 0.499, *SEPSECS* 0.382, *SEPHS2* 0.365, *SECISBP2* 0.246; Oncotree-plus-library residualized 0.505–0.259; Fig. 5d)",
)

# 6. Fig 6d & Supp Fig 5a attenuation (L47)
txt = sub_once(
    txt,
    "Group 1 + Group 2 *n* = 61: median 0.458, *P* = 7.99 × 10⁻¹³; original *n* = 64 [excluding *LN-464*]: 0.458, *P* = 2.44 × 10⁻¹²), whereas general lysosome core (6.687 versus 6.784, *P* = 0.980; Group 1 + Group 2 *P* = 0.938; original *P* = 0.849) and *CTNS* (3.807 versus 3.788, *P* = 0.957; Group 1 + Group 2 *P* = 0.745; original *P* = 0.553)",
    "Group 1 + Group 2 *n* = 61: median 0.458, *P* = 7.99 × 10⁻¹³; broad *n* = 63 excluding *LN-464*: 0.458, *P* = 6.38 × 10⁻¹³), whereas general lysosome core (6.687 versus 6.784, *P* = 0.980; Group 1 + Group 2 *P* = 0.938; broad *n* = 63 *P* = 0.916) and *CTNS* (3.807 versus 3.788, *P* = 0.957; Group 1 + Group 2 *P* = 0.745; broad *n* = 63 *P* = 0.559)",
)
txt = sub_once(
    txt,
    "original *n* = 64 / 42–44 sensitivity: drug *P* = 0.198–0.793, *GPX4* *P* = 0.0142). High-score melanoma (*n* = 39; *GPX4* median −0.330, *P* = 1.80 × 10⁻¹² versus Group 1 molecular glioblastoma; *P* = 2.63 × 10⁻¹² versus Group 1 + Group 2; *P* = 1.12 × 10⁻¹² versus original *n* = 64)",
    "Cellosaurus-clean Group 1 *n* = 45 / 31–32: drug *P* = 0.309–0.900, *GPX4* *P* = 0.00442; *AM-38*/*DBTRG-05MG*-excluded Group 1 *n* = 48 / 34: drug *P* = 0.347–0.803, *GPX4* *P* = 0.00525; broad *n* = 63 / 42–44 sensitivity excluding *LN-464*: drug *P* = 0.198–0.793, *GPX4* *P* = 0.0133). High-score melanoma (*n* = 39; *GPX4* median −0.330, *P* = 1.80 × 10⁻¹² versus Group 1 molecular glioblastoma; *P* = 2.63 × 10⁻¹² versus Group 1 + Group 2; *P* = 1.38 × 10⁻¹² versus broad *n* = 63)",
)
txt = sub_once(
    txt,
    "Avana-member *n* = 119: 49.1%; literal Avana-only *n* = 96: 93.7%), and 55.2% attenuation in the original *n* = 129 diffuse-glioma catalog (*β* −0.401 to −0.179, *P* = 0.142).",
    "Avana-member *n* = 120: 49.1%; literal Avana-only *n* = 96: 93.7%), 51.8% attenuation in Cellosaurus-clean Group 1 (*n* = 110: *β* −0.475 to −0.229, *P* = 0.096), 54.7% in *AM-38*/*DBTRG-05MG*-excluded Group 1 (*n* = 113: *β* −0.449 to −0.203, *P* = 0.137), and 61.4% attenuation in the broad diffuse-glioma cohort excluding *LN-464* (*n* = 128 [63 + 65]: *β* −0.403 to −0.155, *P* = 0.235).",
)

# 7. Non-skin pan-cancer & Supp Fig 5c/d (L49)
txt = sub_once(
    txt,
    "Group 1 + Group 2 *n* = 61: KEGG −0.174, *P* = 0.180; original *n* = 64: KEGG −0.153, *P* = 0.227) or across 1,030 non-skin pan-cancer models (KEGG *ρ* = −0.014, *P* = 0.652 [raw log₂ sensitivity +0.008, *P* = 0.802]; lineage-centered lysosome core −0.020, *CTNS* +0.026).",
    "Group 1 + Group 2 *n* = 61: KEGG −0.174, *P* = 0.180; broad *n* = 63 excl. *LN-464*: KEGG −0.170, *P* = 0.183; Cellosaurus-clean Group 1 *n* = 45: KEGG −0.044, *P* = 0.775; *AM-38*/*DBTRG-05MG*-excluded Group 1 *n* = 48: KEGG −0.056, *P* = 0.705) or across 1,029 non-skin non-contaminant pan-cancer models (excluding *LN-464*; KEGG *ρ* = −0.014, *P* = 0.659 [raw log₂ sensitivity +0.008, *P* = 0.795]; lineage-centered lysosome core −0.021, *CTNS* +0.026).",
)
txt = sub_once(
    txt,
    "original *n* = 42–44: +0.329, +0.360, +0.466, and +0.300)",
    "broad *n* = 42–44 excl. *LN-464*: +0.329, +0.360, +0.466, and +0.300)",
)
txt = sub_once(
    txt,
    "and 491 entries in the original *n* = 44 diffuse-glioma catalog;",
    "and 491 entries in the broad *n* = 44 diffuse-glioma catalog excluding *LN-464*;",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2 [487 entries]: median +0.070, 66.1% positive; original 491 entries: median +0.066, 64.8% positive",
    "Group 1 + Group 2 [487 entries]: median +0.070, 66.1% positive; broad 491 entries excl. *LN-464*: median +0.066, 64.8% positive",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2: 0/487, minimum *q* = 0.581; original: 0/491, minimum *q* = 0.618).",
    "Group 1 + Group 2: 0/487, minimum *q* = 0.581; broad excl. *LN-464*: 0/491, minimum *q* = 0.618).",
)
txt = sub_once(
    txt,
    "(in Group 1 + Group 2 and original *n* = 44 sensitivities, only ML162 retained nominal *P* = 0.019 and 0.012 alongside five to six unrelated non-ferroptosis hits)",
    "(in Group 1 + Group 2 and broad *n* = 44 excl. *LN-464* sensitivities, only ML162 retained nominal *P* = 0.019 and 0.012 alongside five to six unrelated non-ferroptosis hits)",
)

# 8. AIFM2 & 5 defense genes & combined attenuation (L57)
txt = sub_once(
    txt,
    "88.9% [64/72] in original broad diffuse glioma, *P* = 4.74 × 10⁻¹¹), no model in any cohort crossed the −0.5 strong-dependency threshold for *AIFM2* (0/55 Group 1, 0/69 Group 1 + Group 2, 0/72 original diffuse glioma, 0/66 melanoma",
    "88.7% [63/71] in broad diffuse glioma excluding *LN-464*, *P* = 4.98 × 10⁻¹¹; 93.9% [46/49] in Cellosaurus-clean Group 1, *P* = 1.34 × 10⁻¹⁰; 94.3% [50/53] in *AM-38*/*DBTRG-05MG*-excluded Group 1, *P* = 7.27 × 10⁻¹¹), no model in any cohort crossed the −0.5 strong-dependency threshold for *AIFM2* (0/55 Group 1, 0/69 Group 1 + Group 2, 0/71 broad diffuse glioma excl. *LN-464*, 0/66 melanoma",
)
txt = sub_once(
    txt,
    "Basal *AIFM2* mRNA expression correlated positively with *GPX4* resistance across pan-cancer (*GPX4* *n* = 1,103, *ρ* = +0.342, *P* = 1.1 × 10⁻³¹;",
    "Basal *AIFM2* mRNA expression correlated positively with *GPX4* resistance across pan-cancer (*GPX4* *n* = 1,102 excl. *LN-464*, *ρ* = +0.343, *P* = 8.8 × 10⁻³²;",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2 *n* = 126: 22.8% alone, 67.7% combined, *P* = 0.352; original *n* = 129: 22.7% alone, 59.8% combined; Supplementary Fig. 5a)",
    "Group 1 + Group 2 *n* = 126: 22.8% alone, 67.7% combined, *P* = 0.352; broad *n* = 128 excl. *LN-464*: 24.4% alone, 67.9% combined, *P* = 0.341; Cellosaurus-clean Group 1 *n* = 110: 23.8% alone, 57.6% combined, *P* = 0.146; *AM-38*/*DBTRG-05MG*-excluded Group 1 *n* = 113: 27.6% alone, 63.0% combined, *P* = 0.237; Supplementary Fig. 5a)",
)

# 9. Methods: DepMap cohorts (L66, L76, L78)
txt = sub_once(
    txt,
    "Across all 78 unique models historically labeled `Diffuse Glioma` in DepMap/CTRPv2 (72 CRISPR [64 RNA-matched], 44 unique CTRPv2 [6 CTRPv2-only]), we applied WHO 2021 CNS5 criteria<sup>29</sup> and Cellosaurus curation<sup>28</sup> (`S9`):",
    "Across all 78 unique records historically labeled `Diffuse Glioma` in DepMap/CTRPv2 (71 non-contaminant CRISPR [63 RNA-matched] plus Cellosaurus melanoma cross-contaminant *LN-464*, and 44 unique CTRPv2 [6 CTRPv2-only]), we applied WHO 2021 CNS5 criteria<sup>29</sup> and Cellosaurus curation<sup>28</sup> (`S9`):",
)
txt = sub_once(
    txt,
    "Prespecified sensitivities retained the original broad *n* = 72 diffuse-glioma catalog (64 RNA-matched, 42–44 CTRPv2), strict DepMap-only Group 1 (*n* = 47 CRISPR), Cellosaurus-clean subsets excluding eight intra-glioma `Problematic` lines (*n* = 49 Group 1; *n* = 62 Group 1 + Group 2), and PXA-stringent subsets excluding adult V600E + *CDKN2A/B*-homdel models (*AM-38*, *DBTRG-05MG*, *NMC-G1*; *n* = 53 and 66). Melanoma comprised 66 CRISPR models (58 donors; 65 RNA-matched; CTRPv2 ML210 *n* = 43, RSL3 45, ML162 44, erastin 44 across 43 unique donors); pan-cancer benchmarking spanned 1,178 models across 30 Oncotree categories (1,164 across 24 categories with *n* ≥ 10).",
    "Following permanent exclusion of *LN-464* (*ACH-000676*) from every analysis, prespecified sensitivities evaluated the broad diffuse-glioma catalog (*n* = 71 CRISPR, 63 RNA-matched, 42–44 CTRPv2), strict DepMap-only Group 1 (*n* = 47 CRISPR), Cellosaurus-clean subsets excluding eight intra-glioma `Problematic` lines (*U-87 MG*, *SF268*, *SF-172*, *U-118 MG*, *SK-MG-1*, *LN-319*, *LN-443*, *GOS-3*; Group 1 *n* = 49, Group 1 + Group 2 *n* = 62, broad *n* = 64), and epithelioid-GBM/PXA-overlap exclusions removing *AM-38* and *DBTRG-05MG* (Group 1 *n* = 53, Group 1 + Group 2 *n* = 67, and *n* = 66 when also excluding *NMC-G1*). Melanoma comprised 66 CRISPR models (58 donors; 65 RNA-matched; CTRPv2 ML210 *n* = 43, RSL3 45, ML162 44, erastin 44 across 43 unique donors); pan-cancer benchmarking excluding *LN-464* spanned 1,177 non-contaminant models across 30 Oncotree categories (1,163 across 24 categories with *n* ≥ 10; `CNS/Brain` *n* = 89, `Skin` *n* = 74).",
)
txt = sub_once(
    txt,
    "HC3/donor-clustered library-adjusted OLS (with Avana-member [*n* = 108 in Group 1 + melanoma, *n* = 119 in Group 1 + Group 2, *n* = 122 in original], literal Avana-only [*n* = 86, 96, and 98], and *n* ≥ 4 shared-medium sensitivities)",
    "HC3/donor-clustered library-adjusted OLS (with Avana-member [*n* = 108 in Group 1 + melanoma, *n* = 120 in Group 1 + Group 2, *n* = 122 in broad *n* = 71], literal Avana-only [*n* = 86, 96, and 97], and *n* ≥ 4 shared-medium sensitivities)",
)
txt = sub_once(
    txt,
    "*GPX4* co-essentiality used Oncotree-centered (and Oncotree+library-residualized) Pearson *r* across 1,178 models.",
    "*GPX4* co-essentiality used Oncotree-centered (and Oncotree+library-residualized) Pearson *r* across 1,177 non-contaminant models.",
)
txt = sub_once(
    txt,
    "Cross-lineage donor-clustered OLS across combined melanoma and Group 1 molecular glioblastoma (*n* = 115 CRISPR; *n* = 78–81 CTRPv2; alongside Group 1 + Group 2 [*n* = 126; *n* = 84–86] and original *n* = 129 / 86–88 sensitivities) estimated descriptive glioblastoma-coefficient attenuation (unadjusted versus adjusted *β* and 95% CIs, not causal mediation), alongside non-skin pan-cancer (*n* = 1,030)",
    "Cross-lineage donor-clustered OLS across combined melanoma and Group 1 molecular glioblastoma (*n* = 115 CRISPR; *n* = 78–81 CTRPv2; alongside Group 1 + Group 2 [*n* = 126; *n* = 84–86], broad *n* = 71 [*n* = 128; *n* = 86–88], Cellosaurus-clean Group 1 [*n* = 110], and *AM-38*/*DBTRG-05MG*-excluded Group 1 [*n* = 113]) estimated descriptive glioblastoma-coefficient attenuation (unadjusted versus adjusted *β* and 95% CIs, not causal mediation), alongside non-skin non-contaminant pan-cancer (*n* = 1,029)",
)
txt = sub_once(
    txt,
    "491 in original diffuse glioma [444 single agents]",
    "491 in broad diffuse glioma excl. *LN-464* [444 single agents]",
)
txt = sub_once(
    txt,
    "original glioma [401]",
    "broad glioma [401]",
)

# 10. Insert Cohort Sample Sizes table before ### Fixed gene sets
cohort_table_md = """### Cohort and sensitivity model counts (v9, *LN-464* excluded globally)

| Cohort | Union | CRISPR (*n* / donors) | Fig. 1a (V600E / Oth / NC) | RNA+KO | CTRPv2 (ML210 / RSL3 / ML162 / Era) |
| :--- | :---: | :---: | :---: | :---: | :---: |
| Melanoma reference | 79 | 66 / 58 | 45 / 6 / 15 | 65 | 43 / 45 / 44 / 44 |
| Group 1: Molecular GBM (Primary) | 60 | 55 / 53 | 2 / 0 / 53 | 50 | 35 / 36 / 36 / 36 |
| Group 1+2: *IDH*-wt/*H3*-wt (Secondary) | 74 | 69 / 67 | 3 / 1 / 65 | 61 | 41 / 41 / 40 / 42 |
| Broad diffuse glioma (excl. *LN-464*) | 77 | 71 / 69 | 3 / 1 / 67 | 63 | 43 / 43 / 42 / 44 |
| Group 1 Cellosaurus-clean (−8) | 53 | 49 / 47 | 2 / 0 / 47 | 45 | 31 / 32 / 32 / 32 |
| Group 1+2 Cellosaurus-clean (−8) | 66 | 62 / 60 | 3 / 1 / 58 | 55 | 37 / 37 / 36 / 38 |
| Broad excl. *LN-464* clean (−8) | 69 | 64 / 62 | 3 / 1 / 60 | 57 | 39 / 39 / 38 / 40 |
| Group 1 excl. *AM-38* & *DBTRG-05MG* | 58 | 53 / 51 | 0 / 0 / 53 | 48 | 34 / 34 / 34 / 34 |
| Group 1+2 excl. *AM-38* & *DBTRG-05MG* | 72 | 67 / 65 | 1 / 1 / 65 | 59 | 40 / 39 / 38 / 40 |
| Group 1+2 excl. *AM-38*, *DBTRG-05MG*, *NMC-G1* | 71 | 66 / 64 | 0 / 1 / 65 | 58 | 39 / 39 / 38 / 39 |
| Group 1 strict DepMap-only | 52 | 47 / 45 | 0 / 0 / 47 | 45 | 32 / 32 / 32 / 32 |

"""
txt = sub_once(txt, "### Fixed gene sets", cohort_table_md + "### Fixed gene sets")

# 11. Data & Code Availability (L110)
txt = sub_once(
    txt,
    "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261130.xlsx",
    "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261201.xlsx",
)
txt = sub_once(
    txt,
    "Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261130.xlsx",
    "Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx",
)

# 12. Figure legends (Fig 1, Fig 5, Fig 6, Fig 7, Supp Fig 1, Supp Fig 5)
txt = sub_once(
    txt,
    "original *n* = 72 [*P* = 0.785], and confirmed positive-call sensitivities in text",
    "broad *n* = 71 excl. *LN-464* [*P* = 0.968], Cellosaurus-clean, *AM-38*/*DBTRG-05MG*-excluded, and confirmed positive-call sensitivities in text",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2 *n* = 69 and original *n* = 72 sensitivities in text",
    "Group 1 + Group 2 *n* = 69, broad *n* = 71 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2 *n* = 61 and original *n* = 64 sensitivities in text",
    "Group 1 + Group 2 *n* = 61, broad *n* = 63 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text",
)
txt = sub_once(
    txt,
    "across *n* = 1,178 measured models for canonical selenocysteine pathway genes",
    "across *n* = 1,177 non-contaminant measured models (excl. *LN-464*) for canonical selenocysteine pathway genes",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2 and original *n* = 64 sensitivities in text",
    "Group 1 + Group 2, broad *n* = 63 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text",
)
txt = sub_once(
    txt,
    "concordant in Group 1 + Group 2 [*n* = 69] and broad *n* = 72 sensitivities",
    "concordant in Group 1 + Group 2 [*n* = 69] and broad *n* = 71 excl. *LN-464* sensitivities",
)
txt = sub_once(
    txt,
    "across all 24 broad Oncotree lineages with *n* ≥ 10 measured models (1,164 of 1,178 models), highlighting CNS/Brain (#3, *n* = 90, solid blue)",
    "across all 24 broad Oncotree lineages with *n* ≥ 10 non-contaminant measured models (1,163 of 1,177 models excl. *LN-464*), highlighting CNS/Brain (#3, *n* = 89, solid blue)",
)
txt = sub_once(
    txt,
    "Group 1 + Group 2 *n* = 126 [63.3%] and original *n* = 129 [55.2%] sensitivities in text",
    "Group 1 + Group 2 *n* = 126 [63.3%], broad *n* = 128 excl. *LN-464* [61.4%], Cellosaurus-clean *n* = 110 [51.8%], and *AM-38*/*DBTRG-05MG*-excluded *n* = 113 [54.7%] sensitivities in text",
)

V9_MD.write_text(txt, encoding="utf-8")
print(f"[OK] Wrote {V9_MD.name} ({len(txt)} chars)")

# Scan for ANY leftover legacy tokens
patterns = [r"1,178", r"1,164", r"n\* = 90", r"n = 90", r"1,030", r"1,103", r"\b129\b", r"20261130", r"Original_DiffuseGlioma", r"\bn\* = 72\b", r"\bn = 72\b"]
for pat in patterns:
    matches = []
    for ln, line in enumerate(txt.splitlines(), 1):
        if re.search(pat, line):
            matches.append((ln, line[:120]))
    print(f"Scan /{pat}/ -> {len(matches)} hits", matches[:3])
