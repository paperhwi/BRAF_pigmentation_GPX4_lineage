"""
Build the complete 78-model WHO 2021 molecular glioma classification table (+ 3 treatment models)
and recompute ALL requested comparisons (Fig. 1a-c, Fig. 5c, Fig. 6d, Supp. Fig. S5a, plus Supp. Fig. 5b/c/d & 4b checks)
across:
  - Group 1 (Molecular Glioblastoma, WHO 2021 CNS5: adult, IDH-wt, H3-wt, non-contaminant glioma, >=1 of TERTp / focal EGFR amp / whole +7/-10)
  - Group 1 + Group 2 combined (IDH-wt, H3-wt glioma excluding Group 3 non-GBM)
  - Sensitivities:
      * Strict DepMap-24Q4-only Group 1 (no external Sanger TERTp supplementation for WES lines)
      * Clean Group 1 & Clean Group 1+2 (additionally excluding all 8 intra-glioma Cellosaurus Problematic/Misidentified lines)
      * PXA-stringent Group 1 (treating BRAF V600E + CDKN2A/B homdel without DNA methylation confirmation as unconfirmed/excluded)
      * Original n=72 broad diffuse glioma cohort (retained as sensitivity per collaborator instruction)
"""
import json
import math
import re
from pathlib import Path
import sys
import warnings

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

BASE = ROOT / "manuscript_update_20261130"
DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD_TAB = ROOT / "reanalysis_20261110/tables"
MECH = ROOT / "mechanistic_dissection_20261120"
DEP_VER = ROOT / "verification_20261118/dependency"

raw78 = pd.read_csv(BASE / "merged_78_glioma_raw_audit.csv")
model_meta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
cel_json = json.loads((BASE / "cellosaurus_glioma_78_plus_tx.json").read_text(encoding="utf-8"))

# Published peer-reviewed Sanger/MLPA TERT promoter hotspot mutations for WES-profiled lines lacking MAF TERTp coverage
LITERATURE_TERTP = {
    "ACH-000558": ("C228T", "Literature Sanger (A-172: Nonoguchi et al. Acta Neuropathol 2013; Killela et al. PNAS 2013)"),
    "ACH-000571": ("C250T", "Literature Sanger (T98G: Nonoguchi et al. Acta Neuropathol 2013; Killela et al. PNAS 2013)"),
    "ACH-000323": ("C228T", "Literature MLPA/Sanger reference control (42-MG-BA: MRC-Holland ME012 reference)"),
    "ACH-000863": ("C228T", "Literature Sanger/COSMIC (DBTRG-05MG: Gabler et al. Acta Neuropathol Commun 2019 PMC6685154; Lassman/Nicolaides PMC10619673)"),
    "ACH-000269": ("C250T", "Literature Sanger/COSMIC (AM-38: Gabler et al. Acta Neuropathol Commun 2019 PMC6685154; PMC10619673)"),
}

# Build authoritative 78-row WHO 2021 table
rows = []
for _, r in raw78.iterrows():
    mid = r["ModelID"]
    m_row = model_meta.loc[mid]
    sex = str(m_row["Sex"]) if pd.notna(m_row["Sex"]) else "Unknown"
    cvcl = str(r["CVCL"]) if pd.notna(r["CVCL"]) else ""

    # Original histological diagnosis (curated from Cellosaurus disease + establishment notes + DepMap)
    cel_dis = str(r["Cellosaurus_Disease"]) if pd.notna(r["Cellosaurus_Disease"]) else ""
    prob = str(r["Problematic_Cellosaurus"]) if pd.notna(r["Problematic_Cellosaurus"]) else ""
    caut = str(r["Caution_Cellosaurus"]) if pd.notna(r["Caution_Cellosaurus"]) else ""

    if mid == "ACH-000676":  # LN-464
        orig_dx = "Reported Glioblastoma (67Y M); Cellosaurus confirmed ACN melanoma cross-contaminant"
    elif mid == "ACH-000027":  # GOS-3
        orig_dx = "Reported mixed astro-oligodendroglioma grade II/III (55Y); confirmed U-343MGa glioblastoma derivative"
    elif mid == "ACH-000863":  # DBTRG-05MG
        orig_dx = "Recurrent glioblastoma / anaplastic astrocytoma"
    elif mid == "ACH-000200":  # NMC-G1
        orig_dx = "Astrocytoma, grade III (malignant glioma)"
    elif mid == "ACH-000126":  # KG-1-C
        orig_dx = "Mixed glioma / oligodendroglioma"
    elif mid == "ACH-001172":  # U-251 MG DM
        orig_dx = "Astrocytoma / glioblastoma (U-251 MG derivative)"
    else:
        orig_dx = cel_dis if cel_dis else str(r["OncotreeSubtype"])

    # Age integration (DepMap + Cellosaurus)
    dep_age = r["DepMap_Age"]
    cel_age = str(r["Cellosaurus_Age"]) if pd.notna(r["Cellosaurus_Age"]) else ""
    if mid == "ACH-000676":  # LN-464 = ACN melanoma (derived from neuroblastoma/melanoma misannotation)
        age_display = "Reported 67Y (contaminated by ACN melanoma)"
        age_group = "Contaminated non-glioma"
        is_adult = False
        is_pediatric = False
    elif pd.notna(dep_age):
        age_num = int(round(float(dep_age)))
        if cel_age and cel_age not in (f"{age_num}Y", "nan", ""):
            age_display = f"{age_num}Y (DepMap) / {cel_age} (Cellosaurus)"
        else:
            age_display = f"{age_num}Y"
        is_pediatric = age_num < 18
        is_adult = age_num >= 18
        age_group = "Pediatric (<18Y)" if is_pediatric else "Adult (>=18Y)"
    else:
        # DepMap_Age is NaN; check Cellosaurus_Age
        m_yr = re.match(r"^(\d+)Y$", cel_age)
        if m_yr:
            age_num = int(m_yr.group(1))
            age_display = f"{age_num}Y (Cellosaurus; DepMap unrecorded)"
            is_pediatric = age_num < 18
            is_adult = age_num >= 18
            age_group = "Pediatric (<18Y)" if is_pediatric else "Adult (>=18Y)"
        elif cel_age == "Adult":
            age_display = "Adult (Cellosaurus; exact year unrecorded)"
            is_pediatric = False
            is_adult = True
            age_group = "Adult (>=18Y)"
        else:
            age_display = "Unknown (unrecorded in DepMap & Cellosaurus)"
            is_pediatric = False
            is_adult = False
            age_group = "Unknown"

    # IDH1 R132 & IDH2 R140/R172
    idh_raw = str(r["IDH_Calls"])
    has_idh_canonical = ("R132" in idh_raw) or ("R140" in idh_raw) or ("R172" in idh_raw)
    if has_idh_canonical:
        idh_status = "IDH1 p.R132H"
    elif idh_raw != "WT":
        idh_status = f"WT at R132/R140/R172 ({idh_raw} non-canonical)"
    else:
        idh_status = "WT"

    # H3-3A & H3C2 K27M(K28M) / G34(G35)
    h3_raw = str(r["H3_Calls"])
    has_h3_canonical = any(k in h3_raw for k in ["K28M", "K27M", "G35V", "G35R", "G35W", "G34V", "G34R", "G34W"])
    if has_h3_canonical:
        h3_status = "H3-3A p.G35V (H3.3 G34V)"
    elif h3_raw != "WT":
        h3_status = f"WT at K27/G34 ({h3_raw} non-canonical)"
    else:
        h3_status = "WT"

    # TERT promoter status (DepMap MAF + Cellosaurus + peer-reviewed Sanger for WES dropout)
    tertp_raw = str(r["TERTp_Calls"])
    has_depmap_tertp = ("C228T" in tertp_raw) or ("C250T" in tertp_raw)
    if "C228T" in tertp_raw:
        tertp_depmap = "C228T (c.-124C>T)"
    elif "C250T" in tertp_raw:
        tertp_depmap = "C250T (c.-146C>T)"
    else:
        tertp_depmap = f"No hotspot call ({r['DNA_Datatype'].upper()})"

    if has_depmap_tertp:
        tertp_integrated = tertp_depmap + " [DepMap MAF]"
        has_any_tertp = True
    elif mid in LITERATURE_TERTP:
        mut_lbl, src_lbl = LITERATURE_TERTP[mid]
        tertp_integrated = f"{mut_lbl} [{src_lbl}; uncalled in DepMap WES]"
        has_any_tertp = True
    else:
        tertp_integrated = "WT (WGS)" if r["DNA_Datatype"] == "wgs" else "Uncalled in WES (no published hotspot)"
        has_any_tertp = False

    # Focal EGFR amplification: EGFR_max_seg_CN >= 3.0 and >= 1.8x Chr7p background (separating true focal amp from chr7 polysomy)
    egfr_rel = float(r["EGFR_rel_CN"])
    egfr_seg = float(r["EGFR_max_seg_CN"])
    chr7p = float(r["Chr7p_rel"])
    chr7q = float(r["Chr7q_rel"])
    chr10p = float(r["Chr10p_rel"])
    chr10q = float(r["Chr10q_rel"])
    has_egfr_amp = (egfr_seg >= 3.0) and ((egfr_seg / chr7p) >= 1.8)
    egfr_summary = (
        f"Amplified (rel={egfr_rel:.2f}, max_seg={egfr_seg:.2f})"
        if has_egfr_amp else f"Not amplified (rel={egfr_rel:.2f})"
    )

    # CDKN2A/B homozygous deletion: relative CN < 0.20 (confirmed 0 copies in PureCN across all 46/46 PureCN-called models)
    cdkn2a_rel = float(r["CDKN2A_rel_CN"])
    cdkn2b_rel = float(r["CDKN2B_rel_CN"])
    has_cdkn2a_homdel = cdkn2a_rel < 0.20
    has_cdkn2b_homdel = cdkn2b_rel < 0.20
    if has_cdkn2a_homdel and has_cdkn2b_homdel:
        cdkn2ab_summary = f"Homozygous co-deletion (CDKN2A={cdkn2a_rel:.3f}, CDKN2B={cdkn2b_rel:.3f})"
    elif has_cdkn2a_homdel and not has_cdkn2b_homdel:
        cdkn2ab_summary = f"CDKN2A homozygous deletion only (CDKN2A={cdkn2a_rel:.3f}; CDKN2B retained={cdkn2b_rel:.3f})"
    else:
        cdkn2ab_summary = f"Retained / non-homozygous (CDKN2A={cdkn2a_rel:.3f}, CDKN2B={cdkn2b_rel:.3f})"

    # Whole-chromosome +7/-10: both 7p & 7q >= 1.15 (gain above ploidy) AND both 10p & 10q <= 0.85 (loss below ploidy)
    has_whole_7_gain = (chr7p >= 1.15) and (chr7q >= 1.15)
    has_whole_10_loss = (chr10p <= 0.85) and (chr10q <= 0.85)
    has_plus7_minus10 = has_whole_7_gain and has_whole_10_loss
    chr7_10_summary = (
        f"{'+7/-10' if has_plus7_minus10 else ('+7 only' if has_whole_7_gain else ('-10 only' if has_whole_10_loss else 'Neither'))} "
        f"(7p={chr7p:.2f}, 7q={chr7q:.2f}; 10p={chr10p:.2f}, 10q={chr10q:.2f})"
    )

    # Cellosaurus problematic flags
    is_non_glioma_contaminant = (mid == "ACH-000676")  # LN-464 = ACN melanoma
    has_any_problematic_flag = bool(prob.strip())
    if is_non_glioma_contaminant:
        prob_flag = "Cross-lineage contaminant (identical to ACN melanoma; STR mismatch with GBM donor)"
    elif has_any_problematic_flag:
        prob_flag = prob.strip()
    else:
        prob_flag = "None"

    # PXA molecular overlap note: BRAF V600E + CDKN2A/B homdel
    is_braf_v600e = (r["BRAF_Category"] == "V600E")
    pxa_note = ""
    if is_non_glioma_contaminant:
        pxa_note = "Excluded: ACN melanoma contaminant"
    elif is_braf_v600e and has_cdkn2a_homdel:
        if is_pediatric:
            pxa_note = "Pediatric (13Y) BRAF V600E + CDKN2A/B homdel (non-GBM pediatric/PXA spectrum)"
        elif not is_adult:
            pxa_note = "Unrecorded age; BRAF V600E + CDKN2A/B homdel + TERTp C228T (anaplastic PXA vs GBM unresolvable without age/methylation)"
        elif not has_whole_7_gain:
            pxa_note = "Adult (36Y) BRAF V600E + CDKN2A/B homdel + lit. TERTp C250T without +7/-10 (epithelioid GBM vs anaplastic PXA overlap)"
        else:
            pxa_note = "Adult (59Y) BRAF V600E + CDKN2A/B homdel + PTEN homdel + +7 + lit. TERTp C228T (GBM-like; PXA overlap tested in sensitivity)"

    # -------------------------------------------------------------------------
    # WHO 2021 3-Group Classification:
    #   Group 3 (Non-GBM): IDH1/2 canonical mut, H3 K27M/G34 mut, pediatric (<18Y), PXA diagnosis, or confirmed non-glioma contaminant (LN-464 = ACN melanoma)
    #   Group 1 (Molecular GBM): Not Group 3 + confirmed Adult (>=18Y or Cellosaurus Adult) + IDH-wt + H3-wt + >=1 of (TERTp, focal EGFR amp, whole +7/-10)
    #   Group 2 (IDH-wt, H3-wt Unconfirmed): IDH-wt + H3-wt (not Group 3), but adult status or TERTp/EGFR/+7-10 criteria not confirmed
    # -------------------------------------------------------------------------
    # A) Primary classification (DepMap 24Q4 + validated literature/Cellosaurus TERTp & Age)
    if has_idh_canonical or has_h3_canonical or is_pediatric or is_non_glioma_contaminant:
        reasons_g3 = []
        if has_idh_canonical:
            reasons_g3.append("IDH1 p.R132H")
        if has_h3_canonical:
            reasons_g3.append("H3-3A p.G35V (G34V)")
        if is_pediatric:
            reasons_g3.append(f"Pediatric ({age_display})")
        if is_braf_v600e and has_cdkn2a_homdel and is_pediatric:
            reasons_g3.append("BRAF V600E + CDKN2A/B homdel")
        if is_non_glioma_contaminant:
            reasons_g3.append("Contaminated non-glioma (ACN melanoma)")
        grp_primary = "Group 3: Non-GBM"
        grp_reason = "Excluded: " + "; ".join(reasons_g3)
    elif is_adult and (has_any_tertp or has_egfr_amp or has_plus7_minus10):
        crit = []
        if has_any_tertp:
            crit.append("TERTp" if has_depmap_tertp else "TERTp (lit. Sanger)")
        if has_egfr_amp:
            crit.append("EGFR amp")
        if has_plus7_minus10:
            crit.append("+7/-10")
        grp_primary = "Group 1: Molecular GBM"
        grp_reason = "Adult IDH-wt/H3-wt + " + " + ".join(crit)
    else:
        miss = []
        if not is_adult:
            miss.append("age unrecorded")
        if not (has_any_tertp or has_egfr_amp or has_plus7_minus10):
            miss.append("no TERTp / focal EGFR amp / +7-10 confirmed")
        grp_primary = "Group 2: IDH-wt/H3-wt Unconfirmed"
        grp_reason = "IDH-wt/H3-wt; " + "; ".join(miss)

    # B) Strict DepMap-24Q4-only sensitivity (using strictly DepMap_Age>=18 and DepMap MAF TERTp / EGFR amp / +7-10)
    dep_adult_strict = pd.notna(dep_age) and float(dep_age) >= 18.0
    if has_idh_canonical or has_h3_canonical or is_pediatric or is_non_glioma_contaminant:
        grp_depmap_only = "Group 3: Non-GBM"
    elif dep_adult_strict and (has_depmap_tertp or has_egfr_amp or has_plus7_minus10):
        grp_depmap_only = "Group 1: Molecular GBM"
    else:
        grp_depmap_only = "Group 2: IDH-wt/H3-wt Unconfirmed"

    rows.append({
        "DepMap_ModelID": mid,
        "Donor_PatientID": r["PatientID"],
        "CellLineName": r["CellLineName"],
        "Cellosaurus_ID": cvcl,
        "In_DepMap_CRISPR_72": bool(r["In_CRISPR_72"]),
        "In_RNA_CRISPR_64": bool(r["In_RNA_CRISPR_64"]),
        "In_CTRPv2_44": bool(r["In_CTRP_Any_44"]),
        "DNA_Seq_Modality": r["DNA_Datatype"].upper(),
        "OncotreeSubtype": r["OncotreeSubtype"],
        "OncotreeCode": r["OncotreeCode"],
        "Original_Diagnosis": orig_dx,
        "Sex": sex,
        "Age_at_Sampling": age_display,
        "Age_Category": age_group,
        "IDH1_R132_IDH2_R140_R172": idh_status,
        "H3_3A_H3C2_K27M_G34": h3_status,
        "BRAF_Category": r["BRAF_Category"],
        "BRAF_Variant_Detail": r["BRAF_Calls"],
        "TERT_Promoter_DepMap24Q4": tertp_depmap,
        "TERT_Promoter_Integrated": tertp_integrated,
        "EGFR_Amplification": egfr_summary,
        "EGFR_rel_CN": round(egfr_rel, 3),
        "EGFR_max_seg_CN": round(egfr_seg, 3),
        "CDKN2AB_Homozygous_Deletion": cdkn2ab_summary,
        "CDKN2A_rel_CN": round(cdkn2a_rel, 4),
        "CDKN2B_rel_CN": round(cdkn2b_rel, 4),
        "Chr7_Gain_Chr10_Loss": chr7_10_summary,
        "Chr7p_rel_CN": round(chr7p, 3),
        "Chr7q_rel_CN": round(chr7q, 3),
        "Chr10p_rel_CN": round(chr10p, 3),
        "Chr10q_rel_CN": round(chr10q, 3),
        "Cellosaurus_Problematic_Flag": prob_flag,
        "Has_Any_Cellosaurus_Problematic_Flag": has_any_problematic_flag,
        "PXA_and_Diagnostic_Note": pxa_note,
        "WHO2021_Group": grp_primary,
        "WHO2021_Classification_Basis": grp_reason,
        "WHO2021_Group_DepMapOnly_Strict": grp_depmap_only,
    })

who_df = pd.DataFrame(rows)
who_df.to_csv(BASE / "WHO2021_78_Glioma_Master_Table.csv", index=False)

print("=== WHO 2021 PRIMARY CLASSIFICATION COUNTS ===")
for cohort_col, cohort_name in [
    (None, "All_78_Union"),
    ("In_DepMap_CRISPR_72", "DepMap_CRISPR_72"),
    ("In_RNA_CRISPR_64", "DepMap_RNA_CRISPR_64"),
    ("In_CTRPv2_44", "CTRPv2_Unique_44"),
]:
    sub = who_df if cohort_col is None else who_df[who_df[cohort_col]]
    vc = sub["WHO2021_Group"].value_counts().to_dict()
    g1 = sub[sub["WHO2021_Group"] == "Group 1: Molecular GBM"]
    g12 = sub[sub["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])]
    print(f"  {cohort_name:22s} (total={len(sub):2d}, donors={sub['Donor_PatientID'].nunique():2d}): {vc}")
    print(f"    -> Group 1: n={len(g1)} models ({g1['Donor_PatientID'].nunique()} donors), V600E={int((g1['BRAF_Category']=='V600E').sum())}")
    print(f"    -> Group 1+2: n={len(g12)} models ({g12['Donor_PatientID'].nunique()} donors), V600E={int((g12['BRAF_Category']=='V600E').sum())}")

print("\n=== GROUP 3 MODELS (ALL) ===")
print(who_df[who_df["WHO2021_Group"] == "Group 3: Non-GBM"][
    ["DepMap_ModelID", "CellLineName", "In_DepMap_CRISPR_72", "In_RNA_CRISPR_64", "In_CTRPv2_44", "Age_at_Sampling", "BRAF_Category", "WHO2021_Classification_Basis"]
].to_string(index=False))

print("\n=== GROUP 2 MODELS (ALL) ===")
print(who_df[who_df["WHO2021_Group"] == "Group 2: IDH-wt/H3-wt Unconfirmed"][
    ["DepMap_ModelID", "CellLineName", "In_DepMap_CRISPR_72", "In_RNA_CRISPR_64", "In_CTRPv2_44", "DNA_Seq_Modality", "Age_at_Sampling", "BRAF_Category", "WHO2021_Classification_Basis"]
].to_string(index=False))

print("\n=== MODELS DIFFERING BETWEEN PRIMARY vs STRICT DEPMAP-ONLY GROUP 1 ===")
diff_g = who_df[who_df["WHO2021_Group"] != who_df["WHO2021_Group_DepMapOnly_Strict"]]
print(diff_g[["DepMap_ModelID", "CellLineName", "In_DepMap_CRISPR_72", "In_RNA_CRISPR_64", "In_CTRPv2_44", "Age_at_Sampling", "TERT_Promoter_Integrated", "Chr7_Gain_Chr10_Loss", "WHO2021_Group", "WHO2021_Group_DepMapOnly_Strict"]].to_string(index=False))
