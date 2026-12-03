"""
Step 2a (v10, 2026-12-03):
Generate BRAF_Pigmentation_GPX4_Manuscript_20261203_v10.md from v9.md
reflecting all 6 figure/legend & terminology updates while preserving Title/Abstract.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
V9_MD = ROOT / "manuscript_update_20261201/BRAF_Pigmentation_GPX4_Manuscript_20261201_v9.md"
V10_MD = ROOT / "manuscript_update_20261203/BRAF_Pigmentation_GPX4_Manuscript_20261203_v10.md"

txt = V9_MD.read_text(encoding="utf-8")


def sub_once(s: str, old: str, new: str) -> str:
    cnt = s.count(old)
    assert cnt == 1, f"Expected 1 occurrence of:\n  {old[:120]}\nfound {cnt}"
    return s.replace(old, new, 1)


# 1. Results L9: Fig 1a Group 1 Molecular GBM n = 2 not formally tested (remove P=0.461)
txt = sub_once(
    txt,
    "Within Group 1 molecular glioblastoma, the two adult *TERT*-promoter-mutant V600E CRISPR models (*AM-38* [Chronos −0.454] and *DBTRG-05MG* [−1.191]; both also carrying homozygous *CDKN2A/B* deletion and evaluated in PXA-stringent sensitivity checks) showed a median *GPX4* effect of −0.822 versus −1.058 across 53 models without a recorded V600E call (0 other-*BRAF*, 53 sequenced no-call; *P* = 0.461, Hodges–Lehmann shift +0.335, 95% bootstrap CI −0.187 to +0.684; donor-median *P* = 0.419 across 2 versus 51 donors; Fig. 1a);",
    "Within Group 1 molecular glioblastoma, only two adult *TERT*-promoter-mutant V600E CRISPR models exist (*AM-38* [Chronos −0.454] and *DBTRG-05MG* [−1.191]; both also carrying homozygous *CDKN2A/B* deletion and evaluated in PXA-overlap sensitivity checks), versus 53 models without a recorded V600E call (0 other-*BRAF*, 53 sequenced no-call; median −1.058); because *n* = 2 is underpowered for formal rank inference, the Group 1 *BRAF* V600E pair is displayed individually without a hypothesis test (*n* = 2, not formally tested; Fig. 1a),",
)

# 2. Results L13: Clarify HMCB (ACH-000931) in Fig 1d n = 42 vs Fig 1c n = 43
txt = sub_once(
    txt,
    "Within the allelic-annotated melanoma subset (*n* = 42 models from 39 donors),",
    "Within the allelic-annotated melanoma subset (*n* = 42 models from 39 donors, excluding CTRPv2 ML210 model *HMCB* [`ACH-000931`, ML210 AUC 14.988], which has DepMap RNA-seq but lacks a DepMap 24Q4 DNA somatic mutation profile and is included in genotype-free Fig. 6c [*n* = 43, 40 donors]),",
)

# 3. Results L17: Introduce (HGAG) abbreviation at first Results mention of treatment cohort
txt = sub_once(
    txt,
    "alongside three human *BRAF* V600E high-grade astrocytic glioma models described by their source-study diagnoses",
    "alongside three human *BRAF* V600E high-grade astrocytic glioma (HGAG) models described by their source-study diagnoses",
)

# 4. Results L47: Fig 6d RNA-matched n = 50 note + all-55 CRISPR sensitivity (P = 0.00163 / 3.10e-13)
txt = sub_once(
    txt,
    "while a residual *GPX4* Chronos difference remained (−0.815 [*n* = 26] versus −1.021 in the *n* = 50 RNA-matched Group 1 cohort, *P* = 0.00696;",
    "while a residual *GPX4* Chronos difference remained (−0.815 [*n* = 26] versus −1.021 across the *n* = 50 RNA-matched Group 1 Molecular GBM models [5 of 55 CRISPR Group 1 models lack DepMap RNA-seq], *P* = 0.00696; using all *n* = 55 CRISPR Group 1 Molecular GBM models [median −1.058] yielded *P* = 0.00163 versus low-score melanoma and *P* = 3.10 × 10⁻¹³ versus high-score melanoma;",
)

# 5. Figure legends & embeds (harmonize Molecular GBM & BRAF V600E HGAG models + Items 1, 3, 4, 5, 6)
txt = sub_once(
    txt,
    "**Fig. 1 | Basal *GPX4* dependency, GPX4-targeting compound response, and fold-fitted state prediction across melanoma and WHO 2021 molecular glioblastoma.** **a**, Official DepMap Public 24Q4 *GPX4* Chronos scores stratified by *BRAF* V600E versus models without a recorded V600E call (melanoma: 6 confirmed other-*BRAF* and 15 no-call; Group 1 molecular glioblastoma: 0 other-*BRAF* and 53 no-call; not verified wild type) in melanoma (*n* = 45 versus 21; red circles) and WHO 2021 Group 1 molecular glioblastoma (*n* = 2 [*AM-38*, *DBTRG-05MG*] versus 53; blue squares). Horizontal black bars show medians and vertical whiskers show interquartile ranges (IQR) only for groups with *n* ≥ 5 (median tick only for *n* = 2 V600E molecular glioblastoma). Within-lineage Mann–Whitney *P* = 0.483 (melanoma) and 0.461 (molecular glioblastoma; Group 1 + Group 2 [*n* = 3 versus 66, *P* = 0.945], broad *n* = 71 excl. *LN-464* [*P* = 0.968], Cellosaurus-clean, *AM-38*/*DBTRG-05MG*-excluded, and confirmed positive-call sensitivities in text). **b**, Medians and IQRs of *GPX4* and *SLC7A11* Chronos scores across 66 melanoma and 55 Group 1 molecular glioblastoma models (*GPX4* *P* = 9.28 × 10⁻¹¹; *SLC7A11* *P* = 0.773; Group 1 + Group 2 *n* = 69, broad *n* = 71 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text). **c**, GPX4-targeting compound response showing alias-deduplicated CTRPv2 AUCs (lower denotes greater sensitivity) for ML210 (*n* = 43 melanoma versus 35 molecular glioblastoma), RSL3 (*n* = 45 versus 36; melanoma median 10.311, molecular glioblastoma 7.451), and ML162 (*n* = 44 versus 36; 11.370 versus 9.018) with four-drug BH *q* values (exploratory family including erastin). **d**, Held-out ML210 prediction (*R*² using global observed-mean denominator) across *n* = 42 allelic-annotated melanoma models (39 donors),",
    "**Fig. 1 | Basal *GPX4* dependency, GPX4-targeting compound response, and fold-fitted state prediction across Melanoma and WHO 2021 Molecular GBM.** **a**, Official DepMap Public 24Q4 *GPX4* Chronos scores stratified by *BRAF* V600E versus models without a recorded V600E call (Melanoma: 6 confirmed other-*BRAF* and 15 no-call; Molecular GBM [WHO 2021 Group 1]: 0 other-*BRAF* and 53 no-call; not verified wild type) in Melanoma (*n* = 45 versus 21; red circles) and Molecular GBM (*n* = 2 [*AM-38*, *DBTRG-05MG*] versus 53; blue squares). Horizontal black bars show medians and vertical whiskers show interquartile ranges (IQR) only for groups with *n* ≥ 5; for *n* = 2 V600E Molecular GBM, only the two individual points are plotted without a median bar or formal test (*n* = 2, not tested). Within-lineage Melanoma Mann–Whitney *P* = 0.483 (Group 1 + Group 2 [*n* = 3 versus 66, *P* = 0.945], broad *n* = 71 excl. *LN-464* [*P* = 0.968], Cellosaurus-clean, *AM-38*/*DBTRG-05MG*-excluded, and confirmed positive-call sensitivities in text). **b**, Medians and IQRs of *GPX4* and *SLC7A11* Chronos scores across 66 Melanoma and 55 Molecular GBM models (*GPX4* *P* = 9.28 × 10⁻¹¹; *SLC7A11* *P* = 0.773; Group 1 + Group 2 *n* = 69, broad *n* = 71 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text). **c**, GPX4-targeting compound response showing alias-deduplicated CTRPv2 AUCs (lower denotes greater sensitivity) for ML210 (*n* = 43 Melanoma versus 35 Molecular GBM), RSL3 (*n* = 45 versus 36; Melanoma median 10.311, Molecular GBM 7.451), and ML162 (*n* = 44 versus 36; 11.370 versus 9.018) with four-drug BH *q* values (exploratory family including erastin). **d**, Held-out ML210 prediction (*R*² using global observed-mean denominator) across *n* = 42 allelic-annotated Melanoma models (39 donors; one CTRPv2 ML210 Melanoma model from **c**, *HMCB* [`ACH-000931`, ML210 AUC 14.988], is excluded here not because of missing RNA-seq [which is present], but because DepMap 24Q4 lacks DNA somatic mutation profiling [`BRAF` status Unknown] required for allele-containing models on identical donor folds; genotype-free CV on all *n* = 43 models / 40 donors is shown in Fig. 6c),",
)

txt = sub_once(
    txt,
    "**Fig. 2 | Curated developmental-program responses in sampled *BRAF* V600E melanoma and *BRAF* V600E high-grade astrocytic glioma models.** **a**, Mean gene-level treatment-minus-control `log₂(expression + 1)` shifts across six melanoma DTP models (*M229*, *M238*, *M249*, *M395*, *M397*, *SKMEL28*) and three *BRAF* V600E high-grade astrocytic glioma models",
    "**Fig. 2 | Curated developmental-program responses in sampled *BRAF* V600E melanoma and *BRAF* V600E high-grade astrocytic glioma (HGAG) models.** **a**, Mean gene-level treatment-minus-control `log₂(expression + 1)` shifts across six melanoma DTP models (*M229*, *M238*, *M249*, *M395*, *M397*, *SKMEL28*) and three *BRAF* V600E HGAG models",
)
txt = sub_once(
    txt,
    "(melanoma red circles, *n* = 6; high-grade astrocytic glioma blue squares, *n* = 3; exploratory exact 84-assignment permutation *P* = 0.0119).",
    "(melanoma red circles, *n* = 6; *BRAF* V600E HGAG models blue squares, *n* = 3; exploratory exact 84-assignment permutation *P* = 0.0119).",
)
txt = sub_once(
    txt,
    "**Fig. 3 | Selected neuroectodermal/myelin markers and paired bulk melanoma biopsies bound developmental inference.** **a**, Gene-level primary-model shifts across the six melanoma DTPs and three *BRAF* V600E high-grade astrocytic glioma models",
    "**Fig. 3 | Selected neuroectodermal/myelin markers and paired bulk melanoma biopsies bound developmental inference.** **a**, Gene-level primary-model shifts across the six melanoma DTPs and three *BRAF* V600E HGAG models",
)
txt = sub_once(
    txt,
    "**Fig. 4 | Redox transcript shifts, count-based differential expression in *BRAF* V600E high-grade astrocytic glioma models, and leave-one-model-out sensitivity.** **a**, Five-gene GSH transcript panel (*GPX4*, *GCLC*, *GCLM*, *GSS*, *GSR*) across six melanoma DTP and three *BRAF* V600E high-grade astrocytic glioma models on the original scale (group mean ticks; exploratory *P* = 0.0119; measures mRNA rather than glutathione levels). **b**, Raw-count PyDESeq2 log₂ fold changes across five contrasts in the three *BRAF* V600E high-grade astrocytic glioma models (*BT-40* *n* = 3 replicates/arm; *STN-49* and *SU-aGBM5* *n* = 2; asterisk marks *SU-aGBM5* 24 hours versus shared 48-hour vehicle); corner dots denote genome-wide BH FDR < 0.05. **c**, Exact LOMO permutation *P* values across nine overlapping leave-one-model-out subsets per feature (red circles, melanoma model dropped; blue squares, glioma model dropped;",
    "**Fig. 4 | Redox transcript shifts, count-based differential expression in *BRAF* V600E HGAG models, and leave-one-model-out sensitivity.** **a**, Five-gene GSH transcript panel (*GPX4*, *GCLC*, *GCLM*, *GSS*, *GSR*) across six melanoma DTP and three *BRAF* V600E HGAG models on the original scale (group mean ticks; exploratory *P* = 0.0119; measures mRNA rather than glutathione levels). **b**, Raw-count PyDESeq2 log₂ fold changes across five contrasts in the three *BRAF* V600E HGAG models (*BT-40* *n* = 3 replicates/arm; *STN-49* and *SU-aGBM5* *n* = 2; asterisk in `SU-aGBM5 24h*` denotes 24-hour treated versus shared 48-hour DMSO vehicle, annotated directly inside panel **b**); corner dots denote genome-wide BH FDR < 0.05. **c**, Exact LOMO permutation *P* values across nine overlapping leave-one-model-out subsets per feature (red circles, melanoma model dropped; blue squares, *BRAF* V600E HGAG model dropped;",
)
txt = sub_once(
    txt,
    "versus WHO 2021 Group 1 molecular glioblastoma (blue squares) for *GPX4* Chronos (left axis, *n* = 50/26/39; all 50 molecular glioblastoma points plotted without axis clipping) and CTRPv2 RSL3 AUC (right axis, *n* = 36/16/29; medians and IQRs). Low-score melanoma shifts toward molecular glioblastoma without a detected RSL3 difference (Mann–Whitney *P* = 0.70; not an equivalence test) while retaining a residual *GPX4* Chronos difference (*P* = 0.0070; Group 1 + Group 2, broad *n* = 63 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text).",
    "versus WHO 2021 Group 1 Molecular GBM (blue squares) for *GPX4* Chronos (left axis, *n* = 50 RNA-matched Molecular GBM / 26 low-score melanoma / 39 high-score melanoma; RNA-matched subset matching the pigmentation-core stratification [5 of 55 CRISPR Group 1 Molecular GBM models lack DepMap RNA-seq], with all 50 points plotted without axis clipping; all-*n* = 55 sensitivity *P* = 0.00163 reported in text) and CTRPv2 RSL3 AUC (right axis, *n* = 36/16/29; medians and IQRs). Low-score melanoma shifts toward Molecular GBM without a detected RSL3 difference (Mann–Whitney *P* = 0.70; not an equivalence test) while retaining a residual *GPX4* Chronos difference (*P* = 0.0070; Group 1 + Group 2, broad *n* = 63 excl. *LN-464*, Cellosaurus-clean, and *AM-38*/*DBTRG-05MG*-excluded sensitivities in text).",
)
txt = sub_once(
    txt,
    "**Fig. 7 | Observational model of lineage-dependent adaptation under MAPK inhibition and basal *GPX4* vulnerability across *BRAF* V600E melanoma, *BRAF* V600E high-grade astrocytic glioma, and WHO 2021 molecular glioblastoma.** **a**, Lineage-divergent transcriptional adaptation under MAPK inhibition across separate treatment cohorts sharing *BRAF* V600E and proliferative arrest (cell-cycle decline in 6/6 melanoma and 3/3 glioma models).",
    "**Fig. 7 | Observational model of lineage-dependent adaptation under MAPK inhibition and basal *GPX4* vulnerability across *BRAF* V600E melanoma, *BRAF* V600E HGAG models, and WHO 2021 Molecular GBM.** **a**, Lineage-divergent transcriptional adaptation under MAPK inhibition across separate treatment cohorts sharing *BRAF* V600E and proliferative arrest (cell-cycle decline in 6/6 melanoma and 3/3 *BRAF* V600E HGAG models).",
)
txt = sub_once(
    txt,
    "Right (CNS high-grade astrocytic glioma models; three human *BRAF* V600E lines [*BT-40*, *STN-49*, *SU-aGBM5*]):",
    "Right (CNS *BRAF* V600E HGAG models; three human *BRAF* V600E lines [*BT-40*, *STN-49*, *SU-aGBM5*]):",
)
txt = sub_once(
    txt,
    "**Supplementary Fig. 1 | Pan-cancer Oncotree context and exact *BRAF* allele strata for ML210.** **a**, Median *GPX4* Chronos effect across all 24 broad Oncotree lineages with *n* ≥ 10 non-contaminant measured models (1,163 of 1,177 models excl. *LN-464*), highlighting CNS/Brain (#3, *n* = 89, solid blue) and Skin (#22, *n* = 74, hatched red).",
    "**Supplementary Fig. 1 | Pan-cancer Oncotree context and exact *BRAF* allele strata for ML210.** **a**, Median *GPX4* Chronos effect across all 24 broad Oncotree lineages with *n* ≥ 10 non-contaminant measured models (1,163 of 1,177 models excl. *LN-464*), highlighting the entire broad DepMap Oncotree `CNS/Brain` lineage (#3, *n* = 89, solid blue; encompassing all CNS/Brain entities beyond WHO 2021 Group 1 Molecular GBM [*n* = 55], such as pediatric, *IDH*-mutant, and *H3*-mutant gliomas and embryonal/medulloblastoma models) and `Skin` (#22, *n* = 74, hatched red).",
)
txt = sub_once(
    txt,
    "**Supplementary Fig. 3 | Exploratory sensitivity to scoring definition, single-gene deletion, and strict 48-hour exposure.** **a**, Exact 84-assignment permutation *P* values across the 20,027-gene common universe under three pseudocounts and within-sample percentile ranks (shading encodes −log₁₀ *P*; red text `ov.` denotes overlapping melanoma/glioma ranges; all *P* unadjusted). **b**, Single-gene deletion sensitivity showing observed deletion ranges (not CIs) of melanoma-minus-glioma mean Δ and counts retaining complete range separation. **c**, Strict 48-hour comparison excluding 5-day *BT-40* (six melanoma 48-hour BRAFi versus two *BRAF* V600E high-grade astrocytic glioma 48-hour BRAFi/MEKi models; individual points and exact permutation *P* values).",
    "**Supplementary Fig. 3 | Exploratory sensitivity to scoring definition, single-gene deletion, and strict 48-hour exposure.** **a**, Exact 84-assignment permutation *P* values across the 20,027-gene common universe under three pseudocounts and within-sample percentile ranks (shading encodes −log₁₀ *P*; red text `ov.` denotes overlapping Melanoma/HGAG ranges; all *P* unadjusted). **b**, Single-gene deletion sensitivity showing observed deletion ranges (not CIs) of Melanoma-minus-HGAG mean Δ and counts retaining complete range separation. **c**, Strict 48-hour comparison excluding 5-day *BT-40* (six Melanoma 48-hour BRAFi versus two *BRAF* V600E HGAG 48-hour BRAFi/MEKi models; individual points and exact permutation *P* values).",
)

# Harmonize remaining figure legends/embeds so all say 'Molecular GBM' and 'BRAF V600E HGAG models'
leg_idx = txt.index("# Figure legends")
head_txt, tail_txt = txt[:leg_idx], txt[leg_idx:]
tail_txt = tail_txt.replace("molecular glioblastoma", "Molecular GBM")
tail_txt = tail_txt.replace("BRAF* V600E high-grade astrocytic glioma models", "BRAF* V600E HGAG models")
tail_txt = tail_txt.replace("BRAF* V600E high-grade astrocytic glioma", "BRAF* V600E HGAG")
txt = head_txt + tail_txt

V10_MD.write_text(txt, encoding="utf-8")
print(f"[OK] Wrote {V10_MD.name} ({len(txt)} chars)")
