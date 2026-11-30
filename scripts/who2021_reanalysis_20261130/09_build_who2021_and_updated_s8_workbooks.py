"""
Build two publication-grade Excel workbooks for v8 (2026-11-30):
  1. Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261130.xlsx
     (also archived as manuscript_update_20261130/supplement/S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx)
     Sheets:
       - 00_Overview_and_Counts     : WHO 2021 CNS5 3-group criteria & exact sample sizes across cohorts
       - 01_DepMap_CTRP_78_Gliomas  : Complete 78-model WHO 2021 molecular & Cellosaurus table
       - 02_Treatment_3_GliomaLines : Source-paper diagnoses & IDH/H3/CDKN2A-B status of BT-40, STN-49, SU-aGBM5
       - 03_Fig1abc_Recomputed      : Group 1, Group 1+2, Original 72, and sensitivity statistics for Fig. 1a-c
       - 04_Fig5c_Fig6d_Recomputed  : Group 1, Group 1+2, Original 72, and sensitivity statistics for Fig. 5c & Fig. 6d
       - 05_SuppFig5abc_Recomputed  : Group 1, Group 1+2, Original 72, and sensitivity statistics for Supp. Fig. S5a-d & S4b
  2. Supplementary_Reproducibility_Models_GEO_CTRPv2_20261130.xlsx
     (also archived as manuscript_update_20261130/supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx)
     Synchronizes S8 with WHO 2021 glioma groups, Cellosaurus problematic flags, corrected BT-40 Cellosaurus_ID,
     and source-paper diagnoses for BT-40, STN-49, and SU-aGBM5 (leaving 20261124.xlsx untouched).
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
else:
    fallback = ""
    if os.path.exists(fallback):
        sys.path.append(fallback)

import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

BASE = ROOT / "manuscript_update_20261130"
AN = BASE / "analysis"
SUPP_OUT = BASE / "supplement"
SUPP_OUT.mkdir(parents=True, exist_ok=True)

who78 = pd.read_csv(BASE / "WHO2021_78_Glioma_Master_Table.csv")
counts_df = pd.read_csv(AN / "00_cohort_sample_sizes_summary.csv")
f1a = pd.read_csv(AN / "01_Fig1a_within_lineage_BRAF_recomputed.csv")
f1b = pd.read_csv(AN / "02_Fig1b_between_lineage_CRISPR_recomputed.csv")
f1c = pd.read_csv(AN / "03_Fig1c_between_lineage_CTRPv2_recomputed.csv")
f5c = pd.read_csv(AN / "04_Fig5c_basal_state_correlations_recomputed.csv")
f6d = pd.read_csv(AN / "05_Fig6d_pigmentation_strata_vs_glioma_recomputed.csv")
s5a = pd.read_csv(AN / "06_SuppFig5a_attenuation_recomputed.csv")
s5b = pd.read_csv(AN / "07_SuppFig5b_five_defense_genes_recomputed.csv")
s4b = pd.read_csv(AN / "08_SuppFig4b_DepMap_medians_recomputed.csv")
s5c = pd.read_csv(AN / "09_SuppFig5c_glioma_correlations_recomputed.csv")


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
            for r in range(2, min(max_row + 1, 120)):
                v = ws.cell(row=r, column=c).value
                if v is not None:
                    s_len = len(f"{v:.4f}") if isinstance(v, float) else len(str(v))
                    max_len = max(max_len, s_len)
            ws.column_dimensions[col_letter].width = min(max(max_len + 3, 11), 54)
        ws.auto_filter.ref = f"A1:{get_column_letter(max_col)}{max_row}"


# ------------------------------------------------------------------------------
# 1. Build S9: WHO 2021 Glioma Classification & Recomputed Lineage Analyses
# ------------------------------------------------------------------------------
overview_rows = [
    {"Section": "WHO 2021 Group 1 (Primary)", "Group_Name": "Group 1: Molecular GBM",
     "Criteria_and_Summary": "Confirmed adult (>=18Y in DepMap or Adult in Cellosaurus), IDH1 R132 / IDH2 R140,R172 wildtype, H3-3A / H3C2 K27M(K28M),G34(G35) wildtype, non-contaminant glioma, with >=1 WHO 2021 CNS5 molecular GBM feature: TERT promoter hotspot (C228T/C250T in DepMap MAF or peer-reviewed Sanger for WES-uncovered promoters), focal EGFR amplification (segment CN >=3.0 and >=1.8x chr7p), or combined whole-chromosome +7/-10 (7p & 7q >=1.15 and 10p & 10q <=0.85). Counts: 60/78 union (55/72 CRISPR [53 donors], 50/64 RNA+CRISPR [49 donors], 36/44 CTRPv2 [ML210=35, RSL3=36, ML162=36, erastin=36])."},
    {"Section": "WHO 2021 Group 2", "Group_Name": "Group 2: IDH-wt/H3-wt Unconfirmed",
     "Criteria_and_Summary": "IDH-wildtype and H3-wildtype (not excluded into Group 3), but either adult age is unrecorded (NMC-G1, MOG-G-UVW) or none of TERTp / focal EGFR amp / whole +7/-10 is confirmed (5 adult WGS TERTp-WT lines lacking EGFR amp/+7-10 [LN-18, SF-172, NP 5, NP 8, Onda 8] and 7 adult WES lines with uncalled GC-rich TERTp and no EGFR amp/+7-10 [CCF-STTG1, YKG1, TM-31, KS-1, SNU-738, no.11, D-423MG]). Counts: 14/78 union (14/72 CRISPR, 11/64 RNA+CRISPR, 6/44 CTRPv2). Group 1 + Group 2 combined: 74/78 union (69 CRISPR [67 donors], 61 RNA+CRISPR [60 donors], 42 CTRPv2 [ML210=41, RSL3=41, ML162=40, erastin=42])."},
    {"Section": "WHO 2021 Group 3 (Excluded Non-GBM)", "Group_Name": "Group 3: Non-GBM",
     "Criteria_and_Summary": "4 models excluded as non-glioblastoma: (1) TB096 (ACH-002806, 25Y/26Y AASTR, CRISPR+RNA): canonical IDH1 p.R132H + TP53 p.G245V + ATRX p.R781Ter (Astrocytoma, IDH-mutant, WHO grade 3); (2) KNS-42 (ACH-000622, 16Y pediatric, CRISPR+RNA+CTRPv2): canonical H3-3A p.G35V (H3.3 G34V) + pediatric origin (Diffuse hemispheric glioma, H3 G34-mutant); (3) KG-1-C (ACH-000126, 13Y pediatric, CTRPv2-only): pediatric 13Y mixed glioma carrying BRAF p.V600E + CDKN2A/B homozygous deletion (pediatric/PXA spectrum); (4) LN-464 (ACH-000676, CRISPR+RNA): Cellosaurus-confirmed ACN melanoma cross-contaminant (identical STR/SNP to ACN; STR mismatch with 67Y GBM patient; high TYR/DCT/TYRP1/PMEL/MLANA/MITF and near-zero GFAP in DepMap RNA-seq)."},
    {"Section": "Additional Sensitivities", "Group_Name": "DepMap-Only Strict / Cellosaurus-Clean / PXA-Stringent / Original 72",
     "Criteria_and_Summary": "All conclusions verified across: (i) Strict DepMap-24Q4-only Group 1 without external Sanger TERTp or Cellosaurus age supplementation (n=47 CRISPR, 45 RNA, 32 CTRPv2), (ii) Cellosaurus-clean Group 1 (n=49 CRISPR) and Group 1+2 (n=62 CRISPR) excluding all 8 intra-glioma Problematic/Misidentified lines (GOS-3, U-118 MG, U-87 MG, LN-319, SF268, LN-443, SF-172, SK-MG-1), (iii) PXA-stringent Group 1 (n=53 CRISPR) and Group 1+2 (n=66 CRISPR) excluding BRAF V600E + CDKN2A/B homdel lines (AM-38, DBTRG-05MG, NMC-G1) where anaplastic PXA cannot be excluded without DNA methylation profiling, and (iv) Original broad Oncotree Diffuse Glioma cohort (n=72 CRISPR, 64 RNA, 42-44 CTRPv2)."},
    {"Section": "Treatment-Response Models (3 lines)", "Group_Name": "BRAF V600E high-grade astrocytic glioma models",
     "Criteria_and_Summary": "Referred to collectively as 'BRAF V600E high-grade astrocytic glioma models' with exact source-paper diagnoses: BT-40 (14Y pediatric JPA / molecularly reclassified PXA-like grade 2-3 astrocytoma; BRAF V600E, CDKN2A/B homdel [0.000 TPM], IDH1/2 WT, H3F3A WT, TP53 WT; GSE249718), STN-49 / STN-10049 (13Y male pediatric BRAF V600E high-grade / epithelioid GBM; TP53 & RB1 mutated, CDKN2A/B expressed [1,973-3,795 & 307-709 reads], IDH1/2-WT cohort; GSE287972), and SU-aGBM5 (young-patient BRAF V600E GBM from Michelle Monje lab; IDH1/2-WT cohort, H3 not reported as mutant, CDKN2A/B 0-1 reads vs MTAP 2,197-6,139 reads consistent with focal CDKN2A/B loss; GSE287972)."},
]
ov_df = pd.concat([pd.DataFrame(overview_rows), pd.DataFrame([{"Section": "--- COHORT SAMPLE SIZES ---", "Group_Name": "", "Criteria_and_Summary": ""}])], ignore_index=True)

tx3_df = pd.DataFrame([
    {
        "Model_Name": "BT-40",
        "Unified_Manuscript_Label": "BRAF V600E high-grade astrocytic glioma models",
        "Source_Paper_and_Literature_Diagnosis": "Juvenile pilocytic astrocytoma (14Y male patient xenograft/cell line) molecularly reclassified as juvenile pleomorphic xanthoastrocytoma (PXA-like) / grade 2-3 astrocytoma (Kocher et al., J Neurooncol 2024 [PMC11147834]; Bid et al., Clin Cancer Res 2013; Kolb et al., Pediatr Blood Cancer 2010; Lassman/Petritsch review [PMC10619673]; pLGG screen [PMC13689195])",
        "Patient_Age_and_Sex": "14Y Male (Pediatric)",
        "Cellosaurus_ID": "Not registered in Cellosaurus (previously mis-mapped CVCL_M148 belonged to CHLA-259 medulloblastoma and has been corrected)",
        "GEO_Accession_and_Regimen": "GSE249718 (5 nM dabrafenib 5 days vs DMSO; 3 biological replicates/arm; 21 total libraries including withdrawal)",
        "BRAF_Status": "BRAF p.V600E (reported 5 copies / amplified mutant allele)",
        "IDH1_IDH2_Status": "IDH1/IDH2 wild-type (literature-documented pediatric BRAF V600E PXA/JPA model; robust WT-level IDH1 [215-323 TPM] & IDH2 [57-78 TPM] expression)",
        "H3_Status": "H3F3A (H3-3A) wild-type (non-midline pediatric PXA/JPA model; H3F3A 117-129 TPM)",
        "CDKN2AB_Status": "Confirmed homozygous CDKN2A/B deletion (explicitly reported in Kocher et al. 2024 GSE249718 ['BT-40 (BRAFV600E, CDKN2Adel)'], Bid et al. 2013, and PMC13689195; confirmed in GSE249718 RNA-seq: CDKN2A = 0 counts / 0.000 TPM and CDKN2B = 0 counts / 0.000 TPM across all 6 primary libraries, with contiguous MTAP suppression [0.024-0.068 TPM])",
        "Other_Key_Alterations": "Wild-type TP53 reported (PMC10839015)",
        "Why_Not_WHO2021_GBM": "Pediatric (14Y) origin and PXA-like molecular identity (BRAF V600E + CDKN2A/B homdel)",
    },
    {
        "Model_Name": "STN-49 (STN-10049)",
        "Unified_Manuscript_Label": "BRAF V600E high-grade astrocytic glioma models",
        "Source_Paper_and_Literature_Diagnosis": "Pre-treatment patient-derived BRAF V600E-mutant high-grade glioma / pediatric epithelioid GBM derived from Patient 49 (Xing et al., Cell Rep Med 2025 [PMC12208339]; Petritsch lab review Table 1 [PMC10619673]: 'STN-10049, Epithelioid GBM, M, 13Y')",
        "Patient_Age_and_Sex": "13Y Male (Pediatric, Patient 49)",
        "Cellosaurus_ID": "Not registered in Cellosaurus (newly established line in Xing et al. 2025)",
        "GEO_Accession_and_Regimen": "GSE287972 (dabrafenib + trametinib 24h & 48h vs time-matched 24h & 48h DMSO; 2 biological replicates/arm; 8 libraries)",
        "BRAF_Status": "BRAF p.V600E (confirmed in Xing et al. 2025 & GSE287972 metadata)",
        "IDH1_IDH2_Status": "IDH1/IDH2 wild-type (Xing et al. 2025 STAR Methods explicitly excluded IDH1/IDH2-mutant tumors per WHO 2021 revisions; pediatric 13Y BRAF V600E HGG)",
        "H3_Status": "No H3 K27M/G34 mutation reported in Xing et al. 2025 or Petritsch lab Table 1 (PMC10619673)",
        "CDKN2AB_Status": "Retained / NOT homozygously deleted (PMC10619673 Table 1 reports TP53 and RB1 mutations rather than CDKN2A/B deletion for STN-10049, and GSE287972 RNA-seq confirms robust CDKN2A [1,973-3,795 reads], CDKN2B [307-709 reads], and MTAP [511-1,553 reads] expression across all 8 libraries)",
        "Other_Key_Alterations": "TP53 and RB1 mutated (reported for STN-10049 in PMC10619673 Table 1)",
        "Why_Not_WHO2021_GBM": "Pediatric (13Y) patient origin (WHO 2021 restricts glioblastoma to adult-type diffuse gliomas)",
    },
    {
        "Model_Name": "SU-aGBM5 (aGBM5)",
        "Unified_Manuscript_Label": "BRAF V600E high-grade astrocytic glioma models",
        "Source_Paper_and_Literature_Diagnosis": "Patient-derived BRAF V600E-mutant glioblastoma cell line from a young patient (obtained from Prof. Michelle Monje, Stanford University; 'SU-aGBM5' = Stanford University adult GBM 5; Xing et al., Cell Rep Med 2025 [PMC12208339])",
        "Patient_Age_and_Sex": "Young patient / young adult ('aGBM' Stanford adult GBM prefix; exact numeric age & sex de-identified in Xing et al. 2025)",
        "Cellosaurus_ID": "Not registered in Cellosaurus",
        "GEO_Accession_and_Regimen": "GSE287972 / GSM8756617 (dabrafenib + trametinib 24h & 48h vs 48h DMSO; 2 biological replicates/arm; 6 libraries)",
        "BRAF_Status": "BRAF p.V600E (confirmed in Xing et al. 2025 & GSM8756617 metadata)",
        "IDH1_IDH2_Status": "IDH1/IDH2 wild-type cohort context (Xing et al. 2025 excluded IDH1/2-mutant GBM; standalone DNA panel for SU-aGBM5 not separately tabulated)",
        "H3_Status": "Not separately reported in Xing et al. 2025 (adult/young-patient cortical GBM prefix SU-aGBM5, distinct from Stanford SU-DIPG H3K27M lines)",
        "CDKN2AB_Status": "Paper DNA status not tabulated; GSM8756617 bulk RNA-seq shows complete absence of CDKN2A (0-1 reads across all 6 libraries) and CDKN2B (0-1 reads) alongside high expression of adjacent 9p21 gene MTAP (2,197-6,139 reads) and RB1 (2,987-3,662 reads), strongly consistent with focal CDKN2A/B loss/silencing (inferred from RNA-seq; DNA copy-number array not publicly deposited)",
        "Other_Key_Alterations": "TERTp / EGFR amp / +7/-10 DNA calls not publicly deposited, precluding independent verification of full WHO 2021 molecular GBM criteria",
        "Why_Not_WHO2021_GBM": "Full WHO 2021 molecular criteria (exact donor age, H3, TERTp/EGFR/+7-10, and methylation exclusion of PXA) cannot be independently verified from public DNA data",
    },
])

s9_root = ROOT / "Supplementary_WHO2021_Glioma_Classification_and_Lineage_Reanalysis_20261130.xlsx"
s9_supp = SUPP_OUT / "S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx"

with pd.ExcelWriter(s9_root, engine="openpyxl") as writer:
    pd.DataFrame(overview_rows).to_excel(writer, sheet_name="00_WHO2021_Criteria_Guide", index=False)
    counts_df.to_excel(writer, sheet_name="00b_Cohort_Sample_Sizes", index=False)
    who78.to_excel(writer, sheet_name="01_DepMap_CTRP_78_Gliomas", index=False)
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

wb9 = openpyxl.load_workbook(s9_root)
style_workbook(wb9)
wb9.save(s9_root)
shutil.copy2(s9_root, s9_supp)
print(f"[OK] Saved S9 WHO 2021 workbook: {s9_root.name} ({s9_root.stat().st_size / 1024:.1f} KB)")

# ------------------------------------------------------------------------------
# 2. Build Updated S8 Reproducibility Workbook (20261130)
# ------------------------------------------------------------------------------
old_s8_path = ROOT / "manuscript_update_20261124/supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx"
s8_sheets = {sh: pd.read_excel(old_s8_path, sheet_name=sh) for sh in openpyxl.load_workbook(old_s8_path, read_only=True).sheetnames}

# Update 00_README_Overview
rd = s8_sheets["00_README_Overview"].copy()
new_row = pd.DataFrame([{
    rd.columns[0]: "WHO 2021 CNS5 Glioma Reclassification (v8, 2026-11-30)",
    rd.columns[1]: "78 glioma models + 3 treatment lines",
    rd.columns[2]: "Added WHO2021_Group (Group 1: Molecular GBM [n=60 union; 55 CRISPR, 50 RNA, 36 CTRPv2], Group 2: IDH-wt/H3-wt Unconfirmed [n=14 union], Group 3: Non-GBM [n=4: TB096 IDH1 R132H, KNS-42 H3-3A G35V 16Y, KG-1-C 13Y BRAF V600E/CDKN2A-B del, LN-464 ACN melanoma contaminant]) and Cellosaurus_Problematic_Flag in 01_DepMap_CTRPv2_Models; corrected BT-40 Cellosaurus_ID and harmonized 3 BRAF V600E high-grade astrocytic glioma treatment models in 02_Treatment_Bulk_GEO_GSM. Full molecular columns in S9.",
}])
s8_sheets["00_README_Overview"] = pd.concat([rd, new_row], ignore_index=True)

# Update 01_DepMap_CTRPv2_Models with WHO2021_Group, WHO2021_Classification_Basis, and Cellosaurus_Problematic_Flag
sh1 = s8_sheets["01_DepMap_CTRPv2_Models"].copy()
who_idx = who78.set_index("DepMap_ModelID")
sh1["WHO2021_Glioma_Group"] = sh1["DepMap_ModelID"].map(who_idx["WHO2021_Group"]).fillna("Not applicable (Melanoma)")
sh1["WHO2021_Glioma_Basis"] = sh1["DepMap_ModelID"].map(who_idx["WHO2021_Classification_Basis"]).fillna("")
sh1["Cellosaurus_Problematic_Flag"] = sh1["DepMap_ModelID"].map(who_idx["Cellosaurus_Problematic_Flag"]).fillna("")
# Also ensure TB096 has Cellosaurus_ID CVCL_E1HV filled!
sh1.loc[sh1["DepMap_ModelID"] == "ACH-002806", "Cellosaurus_ID"] = "CVCL_E1HV"
s8_sheets["01_DepMap_CTRPv2_Models"] = sh1

# Update 02_Treatment_Bulk_GEO_GSM: fix BT-40 Cellosaurus_ID (remove wrong CVCL_M148) & update diagnoses to BRAF V600E high-grade astrocytic glioma models
sh2 = s8_sheets["02_Treatment_Bulk_GEO_GSM"].copy()
mod_col2 = [c for c in sh2.columns if "model" in c.lower() or "cellline" in c.lower() or "cell_line" in c.lower()][0]
if "Cellosaurus_ID" in sh2.columns:
    sh2.loc[sh2[mod_col2].astype(str).str.contains("BT-40", na=False), "Cellosaurus_ID"] = ""
diag_col = [c for c in sh2.columns if "diag" in c.lower() or "disease" in c.lower()][0]
sh2.loc[sh2[mod_col2].astype(str).str.contains("BT-40", na=False), diag_col] = (
    "BRAF V600E high-grade astrocytic glioma model (source: 14Y pediatric JPA / molecularly reclassified PXA-like grade 2-3 astrocytoma; CDKN2A/B homdel, IDH1/2 WT, H3F3A WT)"
)
sh2.loc[sh2[mod_col2].astype(str).str.contains("STN-49", na=False), diag_col] = (
    "BRAF V600E high-grade astrocytic glioma model (source: 13Y male pediatric BRAF V600E high-grade / epithelioid GBM, Patient 49; TP53 & RB1 mut, CDKN2A/B expressed, IDH1/2-WT cohort)"
)
sh2.loc[sh2[mod_col2].astype(str).str.contains("SU-aGBM5|aGBM5", na=False), diag_col] = (
    "BRAF V600E high-grade astrocytic glioma model (source: young-patient BRAF V600E GBM, Monje lab; IDH1/2-WT cohort, RNA-seq CDKN2A/B 0-1 reads vs MTAP 2,197-6,139 reads)"
)
s8_sheets["02_Treatment_Bulk_GEO_GSM"] = sh2

s8_root = ROOT / "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261130.xlsx"
s8_supp = SUPP_OUT / "S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx"
with pd.ExcelWriter(s8_root, engine="openpyxl") as writer:
    for sh_name, df_sh in s8_sheets.items():
        df_sh.to_excel(writer, sheet_name=sh_name, index=False)

wb8 = openpyxl.load_workbook(s8_root)
style_workbook(wb8)
wb8.save(s8_root)
shutil.copy2(s8_root, s8_supp)
print(f"[OK] Saved updated S8 Reproducibility workbook: {s8_root.name} ({s8_root.stat().st_size / 1024:.1f} KB)")
