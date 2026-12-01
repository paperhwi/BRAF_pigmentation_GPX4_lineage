"""
Step 2 (v9, 2026-12-01):
Build two publication-grade Excel workbooks for v9:
  1. Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx
     (also archived as manuscript_update_20261201/supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx)
  2. Supplementary_Reproducibility_Models_GEO_CTRPv2_20261201.xlsx
     (also archived as manuscript_update_20261201/supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx)

Historical Excel files (20261124.xlsx and 20261130.xlsx) remain completely untouched.
"""
import json
import os
import shutil
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

V8 = ROOT / "manuscript_update_20261130"
BASE = ROOT / "manuscript_update_20261201"
AN = BASE / "analysis"
SUPP_OUT = BASE / "supplement"
SUPP_OUT.mkdir(parents=True, exist_ok=True)

who78 = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv")
counts_df = pd.read_csv(AN / "00_final_model_counts_master.csv")
f1a = pd.read_csv(AN / "01_Fig1a_within_lineage_BRAF_recomputed.csv")
f1b = pd.read_csv(AN / "02_Fig1b_between_lineage_CRISPR_recomputed.csv")
f1c = pd.read_csv(AN / "03_Fig1c_between_lineage_CTRPv2_recomputed.csv")
f5c = pd.read_csv(AN / "04_Fig5c_basal_state_correlations_recomputed.csv")
f6d = pd.read_csv(AN / "05_Fig6d_pigmentation_strata_vs_glioma_recomputed.csv")
s5a = pd.read_csv(AN / "06_SuppFig5a_attenuation_recomputed.csv")
s5b = pd.read_csv(AN / "07_SuppFig5b_five_defense_genes_recomputed.csv")
s4b = pd.read_csv(AN / "08_SuppFig4b_DepMap_medians_recomputed.csv")
s5c = pd.read_csv(AN / "09_SuppFig5c_glioma_correlations_recomputed.csv")
pan_rank = pd.read_csv(AN / "10a_pancancer_Oncotree_rank_excl_LN464.csv")
pan_coess = pd.read_csv(AN / "10b_selenoprotein_coessentiality_excl_LN464.csv")
with open(AN / "10_pancancer_excl_LN464_summary.json", "r", encoding="utf-8") as f:
    pan_sum = json.load(f)


def style_workbook(wb):
    hdr_fill = PatternFill("solid", fgColor="0F4D92")
    hdr_font = Font(name="Arial", size=9.5, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=9.0, color="272727")
    zebra_fill = PatternFill("solid", fgColor="F5F8FC")
    thin = Side(border_style="thin", color="D8DDE3")
    med_top = Side(border_style="medium", color="0F4D92")
    border_body = Border(bottom=thin)
    border_hdr = Border(top=med_top, bottom=med_top)

    for ws in wb.worksheets:
        ws.views.sheetView[0].showGridLines = True
        ws.freeze_panes = "A2"
        max_col = ws.max_column
        max_row = ws.max_row
        for c in range(1, max_col + 1):
            cell = ws.cell(row=1, column=c)
            cell.fill = hdr_fill
            cell.font = hdr_font
            cell.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
            cell.border = border_hdr
        ws.row_dimensions[1].height = 26

        for r in range(2, max_row + 1):
            is_even = (r % 2 == 0)
            for c in range(1, max_col + 1):
                cell = ws.cell(row=r, column=c)
                cell.font = body_font
                if is_even:
                    cell.fill = zebra_fill
                cell.border = border_body
                cell.alignment = Alignment(vertical="top", wrap_text=False)
                if isinstance(cell.value, float):
                    av = abs(cell.value)
                    if av > 0 and av < 1e-3:
                        cell.number_format = "0.00E+00"
                    else:
                        cell.number_format = "0.0000"

        for c in range(1, max_col + 1):
            col_letter = get_column_letter(c)
            max_len = len(str(ws.cell(row=1, column=c).value or ""))
            for r in range(2, min(max_row + 1, 140)):
                v = ws.cell(row=r, column=c).value
                if v is not None:
                    s_len = len(f"{v:.4f}") if isinstance(v, float) else len(str(v))
                    max_len = max(max_len, s_len)
            ws.column_dimensions[col_letter].width = min(max(max_len + 3, 11), 54)
        ws.auto_filter.ref = f"A1:{get_column_letter(max_col)}{max_row}"


# ------------------------------------------------------------------------------
# 1. Build v9 S9: WHO 2021 Glioma Classification & Global LN-464 Exclusion
# ------------------------------------------------------------------------------
pan_rows_df = pd.DataFrame([
    {"Analysis_Scope": "Pan-cancer GPX4 Chronos (excl. LN-464)", "Metric": "Total measured GPX4 models / categories", "Value": f"{pan_sum['total_measured_GPX4_models']} models across {pan_sum['categories_total']} Oncotree lineages"},
    {"Analysis_Scope": "Pan-cancer GPX4 Chronos (excl. LN-464)", "Metric": "Lineages with n >= 10 measured models (Supp. Fig. 1a)", "Value": f"{pan_sum['models_in_categories_ge10']} models across {pan_sum['categories_ge10']} lineages"},
    {"Analysis_Scope": "Pan-cancer GPX4 Chronos (excl. LN-464)", "Metric": "CNS/Brain median & pan-cancer rank", "Value": f"n={pan_sum['CNS_Brain_n']}, median={pan_sum['CNS_Brain_median_GPX4']:.4f}, rank #{pan_sum['CNS_Brain_rank_GPX4']}"},
    {"Analysis_Scope": "Pan-cancer GPX4 Chronos (excl. LN-464)", "Metric": "Skin (Melanoma) median & pan-cancer rank", "Value": f"n={pan_sum['Skin_n']}, median={pan_sum['Skin_median_GPX4']:.4f}, rank #{pan_sum['Skin_rank_GPX4']}"},
    {"Analysis_Scope": "Pan-cancer GPX4 Chronos (excl. LN-464)", "Metric": "Selenocysteine co-essentiality (n=1,177)", "Value": f"Lineage-centered r=0.246-0.520; Oncotree+library residual r={pan_sum['coessentiality_resid_min_r']:.3f}-{pan_sum['coessentiality_resid_max_r']:.3f}"},
    {"Analysis_Scope": "Non-skin pan-cancer lysosome (excl. LN-464)", "Metric": "Measured RNA+CRISPR non-skin models", "Value": f"n={pan_sum['nonskin_pancancer_n']}; KEGG pan-Z rho={pan_sum['nonskin_kegg_panz_rho']:.3f} (P={pan_sum['nonskin_kegg_panz_p']:.3f}); raw rho={pan_sum['nonskin_kegg_raw_rho']:+.3f} (P={pan_sum['nonskin_kegg_raw_p']:.3f})"},
    {"Analysis_Scope": "Pan-cancer AIFM2 mRNA vs GPX4 (excl. LN-464)", "Metric": "RNA+CRISPR models", "Value": f"n={pan_sum['pancancer_AIFM2_mRNA_n']}; Spearman rho={pan_sum['pancancer_AIFM2_mRNA_rho']:.4f}, P={pan_sum['pancancer_AIFM2_mRNA_p']:.2e}"},
])

overview_rows = [
    {"Section": "Primary Cohort (Group 1)", "Group_Name": "Group 1: WHO 2021 Molecular GBM",
     "Criteria_and_Summary": "Confirmed adult (>=18Y in DepMap or Adult in Cellosaurus), IDH1 R132 / IDH2 R140,R172 wildtype, H3-3A / H3C2 K27M(K28M),G34(G35) wildtype, non-contaminant glioma, with >=1 WHO 2021 CNS5 molecular GBM feature (TERT promoter C228T/C250T, focal EGFR amplification, or combined +7/-10). Counts: 60 union (55 CRISPR [53 donors: 2 V600E, 0 other BRAF, 53 no-call], 50 RNA+CRISPR, 36 CTRPv2 [ML210=35, RSL3=36, ML162=36, erastin=36])."},
    {"Section": "Secondary Cohort (Group 1 + Group 2)", "Group_Name": "Group 1 + Group 2: IDH-wt / H3-wt Glioma",
     "Criteria_and_Summary": "Primary Group 1 plus 14 IDH-wt/H3-wt glioma models lacking a confirmable molecular-GBM alteration (2 age unrecorded [NMC-G1, MOG-G-UVW], 5 WGS TERTp-WT, 7 WES uncalled TERTp). Counts: 74 union (69 CRISPR [67 donors: 3 V600E, 1 other BRAF, 65 no-call], 61 RNA+CRISPR, 42 CTRPv2 [41/41/40/42])."},
    {"Section": "Global Contamination Exclusion (LN-464)", "Group_Name": "ACH-000676 (LN-464 = ACN melanoma cross-contaminant)",
     "Criteria_and_Summary": "Excluded permanently from EVERY cohort and analysis in v9 (primary Group 1, secondary Group 1+2, legacy broad sensitivity [now n=71 CRISPR, 63 RNA, 44 CTRPv2], pan-cancer GPX4 [n=1,177 total; 1,163 in >=10 lineages; CNS/Brain n=89], selenocysteine co-essentiality [n=1,177], non-skin pan-cancer [n=1,029], pan-cancer AIFM2 [n=1,102], and cross-lineage regression [n=128])."},
    {"Section": "Group 3 Excluded (4 Non-GBM Models)", "Group_Name": "Group 3: TB096, KNS-42, KG-1-C, LN-464",
     "Criteria_and_Summary": "TB096 (IDH1 R132H AASTR), KNS-42 (16Y pediatric H3-3A G35V), KG-1-C (13Y pediatric BRAF V600E + CDKN2A/B homdel), and LN-464 (ACN melanoma cross-contaminant). Legacy broad glioma sensitivity excludes LN-464 and retains TB096 & KNS-42 (n=71 CRISPR, 63 RNA, 44 CTRPv2)."},
    {"Section": "Sensitivity A: Cellosaurus Clean (-8)", "Group_Name": "Excl. 8 Intra-Glioma Problematic Lines",
     "Criteria_and_Summary": "Excludes U-87 MG, SF268, SF-172, U-118 MG, SK-MG-1, LN-319, LN-443, and GOS-3 (intra-glioma misidentification/cross-contamination; retained in primary/secondary because tumor lineage remains human glioma). Yields Group 1 n=49 CRISPR (45 RNA, 32 CTRP), Group 1+2 n=62 CRISPR (55 RNA, 38 CTRP), and Broad n=64 CRISPR (57 RNA, 40 CTRP)."},
    {"Section": "Sensitivity B: Ep-GBM vs PXA Overlap", "Group_Name": "Excl. AM-38 & DBTRG-05MG (+ NMC-G1)",
     "Criteria_and_Summary": "Excludes AM-38 and DBTRG-05MG (Group 1 adult BRAF V600E + CDKN2A/B homdel models indistinguishable from anaplastic PXA without methylation profiling) and optionally NMC-G1 in Group 1+2. Yields Group 1 n=53 CRISPR (48 RNA, 34 CTRP), Group 1+2 n=67 CRISPR (59 RNA, 40 CTRP), and Group 1+2 incl. NMC-G1 exclusion n=66 CRISPR (58 RNA, 39 CTRP)."},
]

# Annotate who78 with explicit v9 sensitivity inclusion columns
prob8 = {"U-87 MG", "SF268", "SF-172", "U-118 MG", "SK-MG-1", "LN-319", "LN-443", "GOS-3"}
who78_v9 = who78.copy()
who78_v9["v9_Included_Primary_Group1"] = who78_v9["WHO2021_Group"] == "Group 1: Molecular GBM"
who78_v9["v9_Included_Secondary_Group12"] = who78_v9["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])
who78_v9["v9_Included_Broad_Excl_LN464_n71"] = who78_v9["DepMap_ModelID"] != "ACH-000676"
who78_v9["v9_Cellosaurus_Clean_Retained"] = (who78_v9["DepMap_ModelID"] != "ACH-000676") & (~who78_v9["CellLineName"].isin(prob8))
who78_v9["v9_Excl_AM38_DBTRG_Retained"] = (who78_v9["DepMap_ModelID"] != "ACH-000676") & (~who78_v9["CellLineName"].isin({"AM-38", "DBTRG-05MG"}))

tx3_df = pd.DataFrame([
    {
        "Model_Name": "BT-40",
        "Unified_Manuscript_Label": "BRAF V600E high-grade astrocytic glioma models",
        "Source_Paper_and_Literature_Diagnosis": "Juvenile pilocytic astrocytoma (14Y male patient xenograft/cell line) molecularly reclassified as juvenile pleomorphic xanthoastrocytoma (PXA-like) / grade 2-3 astrocytoma (Kocher et al., J Neurooncol 2024; Bid et al., Clin Cancer Res 2013; PMC10619673; PMC13689195)",
        "Patient_Age_and_Sex": "14Y Male (Pediatric)",
        "Cellosaurus_ID": "Not registered in Cellosaurus (erroneous CVCL_M148 [= CHLA-259] removed)",
        "GEO_Accession_and_Regimen": "GSE249718 (5 nM dabrafenib 5 days vs DMSO; 3 biological replicates/arm)",
        "BRAF_Status": "BRAF p.V600E",
        "IDH1_IDH2_Status": "IDH1/IDH2 wild-type",
        "H3_Status": "H3F3A (H3-3A) wild-type",
        "CDKN2AB_Status": "Confirmed homozygous CDKN2A/B deletion (0 counts / 0.000 TPM across all 6 GSE249718 libraries)",
        "Other_Key_Alterations": "Wild-type TP53 reported",
        "Why_Not_WHO2021_GBM": "Pediatric (14Y) origin and PXA-like molecular identity (BRAF V600E + CDKN2A/B homdel)",
    },
    {
        "Model_Name": "STN-49 (STN-10049)",
        "Unified_Manuscript_Label": "BRAF V600E high-grade astrocytic glioma models",
        "Source_Paper_and_Literature_Diagnosis": "Pre-treatment patient-derived BRAF V600E high-grade glioma / pediatric epithelioid GBM, Patient 49 (Xing et al., Cell Rep Med 2025; PMC10619673 Table 1)",
        "Patient_Age_and_Sex": "13Y Male (Pediatric, Patient 49)",
        "Cellosaurus_ID": "Not registered in Cellosaurus",
        "GEO_Accession_and_Regimen": "GSE287972 (dabrafenib + trametinib 24h & 48h vs time-matched DMSO; 2 biological replicates/arm)",
        "BRAF_Status": "BRAF p.V600E",
        "IDH1_IDH2_Status": "IDH1/IDH2 wild-type (WHO 2021 exclusion criterion in Xing et al. 2025)",
        "H3_Status": "No H3 K27M/G34 mutation reported",
        "CDKN2AB_Status": "Retained / expressed (TP53 & RB1 mutated; CDKN2A 1,973-3,795 reads, CDKN2B 307-709 reads in GSE287972)",
        "Other_Key_Alterations": "TP53 and RB1 mutated",
        "Why_Not_WHO2021_GBM": "Pediatric (13Y) patient origin",
    },
    {
        "Model_Name": "SU-aGBM5 (aGBM5)",
        "Unified_Manuscript_Label": "BRAF V600E high-grade astrocytic glioma models",
        "Source_Paper_and_Literature_Diagnosis": "Patient-derived BRAF V600E glioblastoma from a young patient (Monje lab; Xing et al., Cell Rep Med 2025)",
        "Patient_Age_and_Sex": "Young patient / young adult (exact numeric age de-identified)",
        "Cellosaurus_ID": "Not registered in Cellosaurus",
        "GEO_Accession_and_Regimen": "GSE287972 / GSM8756617 (dabrafenib + trametinib 24h & 48h vs 48h DMSO; 2 biological replicates/arm)",
        "BRAF_Status": "BRAF p.V600E",
        "IDH1_IDH2_Status": "IDH1/IDH2 wild-type cohort context",
        "H3_Status": "Not reported as mutant",
        "CDKN2AB_Status": "RNA-seq CDKN2A/B absent (0-1 reads vs MTAP 2,197-6,139 reads; focal 9p21 loss inferred)",
        "Other_Key_Alterations": "TERTp / EGFR amp / +7/-10 DNA panel not publicly deposited",
        "Why_Not_WHO2021_GBM": "Full WHO 2021 molecular GBM criteria and methylation PXA exclusion cannot be independently verified",
    },
])

s9_root = ROOT / "Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261201.xlsx"
s9_supp = SUPP_OUT / "S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx"

with pd.ExcelWriter(s9_root, engine="openpyxl") as writer:
    counts_df.to_excel(writer, sheet_name="00_Final_Model_Counts_Table", index=False)
    pan_rows_df.to_excel(writer, sheet_name="00b_PanCancer_Excl_LN464", index=False)
    pd.DataFrame(overview_rows).to_excel(writer, sheet_name="00c_WHO2021_Criteria_Guide", index=False)
    who78_v9.to_excel(writer, sheet_name="01_DepMap_CTRP_78_Gliomas", index=False)
    tx3_df.to_excel(writer, sheet_name="02_Treatment_3_GliomaLines", index=False)
    f1a.to_excel(writer, sheet_name="03a_Fig1a_Within_BRAF", index=False)
    f1b.to_excel(writer, sheet_name="03b_Fig1b_Lineage_CRISPR", index=False)
    f1c.to_excel(writer, sheet_name="03c_Fig1c_Lineage_CTRPv2", index=False)
    f5c.to_excel(writer, sheet_name="04a_Fig5c_Basal_States", index=False)
    f6d.to_excel(writer, sheet_name="04b_Fig6d_Pigment_Strata", index=False)
    s5a.to_excel(writer, sheet_name="05a_SuppFig5a_Attenuation", index=False)
    s5b.to_excel(writer, sheet_name="05b_SuppFig5b_5DefGenes", index=False)
    s4b.to_excel(writer, sheet_name="05c_SuppFig4b_Medians", index=False)
    s5c.to_excel(writer, sheet_name="05d_SuppFig5c_PanZ_Corrs", index=False)
    pan_rank.to_excel(writer, sheet_name="06_PanCancer_Ranks_n1163", index=False)
    pan_coess.to_excel(writer, sheet_name="07_Coessentiality_n1177", index=False)

wb9 = openpyxl.load_workbook(s9_root)
style_workbook(wb9)
wb9.save(s9_root)
shutil.copy2(s9_root, s9_supp)
print(f"[OK] Saved v9 S9 workbook: {s9_root.name} ({s9_root.stat().st_size / 1024:.1f} KB)")

# ------------------------------------------------------------------------------
# 2. Build Updated v9 S8 Reproducibility Workbook (20261201)
# ------------------------------------------------------------------------------
v8_s8_path = V8 / "supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx"
s8_sheets = {sh: pd.read_excel(v8_s8_path, sheet_name=sh) for sh in openpyxl.load_workbook(v8_s8_path, read_only=True).sheetnames}

rd = s8_sheets["00_README_Overview"].copy()
new_row = pd.DataFrame([{
    rd.columns[0]: "v9 Global LN-464 Exclusion & Sensitivity Synchronization (2026-12-01)",
    rd.columns[1]: "Group 1 (n=55), Group 1+2 (n=69), Broad excl. LN-464 (n=71), Pan-cancer (n=1,177)",
    rd.columns[2]: (
        "Set Group 1 (Molecular GBM, n=55 CRISPR) as primary and Group 1+2 (n=69) as secondary; permanently excluded Cellosaurus ACN "
        "melanoma cross-contaminant LN-464 (ACH-000676) from every analysis including broad glioma sensitivity (n=71 CRISPR, 63 RNA, 44 CTRPv2), "
        "pan-cancer GPX4 (n=1,177; 1,163 in >=10 lineages; CNS/Brain n=89), co-essentiality (n=1,177), non-skin (n=1,029), AIFM2 mRNA (n=1,102), and "
        "cross-lineage OLS (n=128). Added explicit sensitivity membership notes for the 8 intra-glioma Cellosaurus problematic lines and AM-38/DBTRG-05MG."
    ),
}])
s8_sheets["00_README_Overview"] = pd.concat([rd, new_row], ignore_index=True)

sh1 = s8_sheets["01_DepMap_CTRPv2_Models"].copy()
who_idx = who78.set_index("DepMap_ModelID")
sh1["v9_Analysis_Role"] = "Retained"
sh1.loc[sh1["DepMap_ModelID"] == "ACH-000676", "WHO2021_Glioma_Basis"] = (
    "EXCLUDED FROM ALL v9 ANALYSES (including broad sensitivity n=71 and pan-cancer n=1,177): Cellosaurus-confirmed ACN melanoma cross-contaminant"
)
sh1.loc[sh1["DepMap_ModelID"] == "ACH-000676", "v9_Analysis_Role"] = "Excluded permanently (ACN melanoma cross-contaminant)"
sh1.loc[sh1["DepMap_ModelID"].isin(who_idx[who_idx["CellLineName"].isin(prob8)].index), "v9_Analysis_Role"] = (
    "Retained in primary/secondary/broad-71 (intra-glioma contaminant); excluded in Cellosaurus-clean sensitivity"
)
sh1.loc[sh1["DepMap_ModelID"].isin({"ACH-000269", "ACH-000863"}), "v9_Analysis_Role"] = (
    "Retained in Group 1 Molecular GBM (BRAF V600E + TERTp); excluded in AM-38/DBTRG-05MG epithelioid-GBM vs PXA-overlap sensitivity"
)
sh1.loc[sh1["DepMap_ModelID"].isin({"ACH-002806", "ACH-000622", "ACH-000126"}), "v9_Analysis_Role"] = (
    "Group 3 Non-GBM (excluded from Group 1 and Group 1+2; TB096 & KNS-42 retained only in legacy broad n=71 sensitivity)"
)
s8_sheets["01_DepMap_CTRPv2_Models"] = sh1

s8_root = ROOT / "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261201.xlsx"
s8_supp = SUPP_OUT / "S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx"
with pd.ExcelWriter(s8_root, engine="openpyxl") as writer:
    for sh_name, df_sh in s8_sheets.items():
        df_sh.to_excel(writer, sheet_name=sh_name, index=False)

wb8 = openpyxl.load_workbook(s8_root)
style_workbook(wb8)
wb8.save(s8_root)
shutil.copy2(s8_root, s8_supp)
print(f"[OK] Saved v9 S8 workbook: {s8_root.name} ({s8_root.stat().st_size / 1024:.1f} KB)")
