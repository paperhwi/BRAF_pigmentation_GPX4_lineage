"""
Build the publication-grade multi-sheet Excel supplementary workbook for reproducibility:
  Supplementary_Reproducibility_Models_GEO_CTRPv2_20261124.xlsx
  (also archived as manuscript_update_20261124/supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx)

Sheets:
  00_README_Overview        — Workbook guide, cohort summary counts, and column definitions
  01_DepMap_CTRPv2_Models   — Model-level DepMap ID, Cellosaurus ID (RRID), donor ID, Oncotree diagnosis,
                              exact somatic BRAF & MAPK/glioma driver annotations, CRISPR library, and
                              inclusion/values across DepMap 24Q4 CRISPR, RNA-seq, and CTRPv2
  02_Treatment_Bulk_GEO_GSM — Experimental treatment-response bulk RNA-seq GSM IDs, matrix columns,
                              Cellosaurus IDs, diagnoses, BRAF status, drug/dose, treatment time,
                              and exact matched control GSM IDs (GSE75299, GSE103687, GSE103688,
                              GSE249718, GSE287972)
  03_Clinical_Biopsy_GEO_GSM— Paired clinical melanoma bulk biopsy GSM IDs, patient IDs, treatment day/phase,
                              drug regimen, and matched baseline control GSM IDs (GSE75299, GSE196434, GSE77940)
  04_Auxiliary_scRNA_GEO    — Auxiliary single-cell cohort accessions, GSM/sample tags, cell counts,
                              treatment drug/duration, and control matching (GSE116237, GSE72056, GSE288791)
  05_CTRPv2_Compounds       — Complete CTRPv2 compound & combination ID table (master_cpd_id, pubchem_id,
                              drug_name, SMILES, dose range, and Melanoma/Glioma sample counts & screen flags)
"""
from pathlib import Path
import sys
import os
import re
import gzip
import json
import shutil
import zipfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import numpy as np
import pandas as pd
import openpyxl
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
CTRP_DIR = ROOT / "reanalysis_20261110/data/CTRPv2"
OLD_TAB = ROOT / "reanalysis_20261110/tables"
SHARED = ROOT.parent / "05_public_data_preliminary/braf"
VER = ROOT / "verification_20261118"
V5 = ROOT / "manuscript_update_20261123"
V6 = ROOT / "manuscript_update_20261124"
(V6 / "supplement").mkdir(parents=True, exist_ok=True)

OUT_XLSX_ROOT = ROOT / "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261124.xlsx"
OUT_XLSX_SUPP = V6 / "supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx"


def parse_soft_samples(path: Path) -> list[dict]:
    opener = gzip.open if str(path).endswith(".gz") else open
    samples = []
    cur = None
    with opener(path, "rt", encoding="utf-8", errors="ignore") as f:
        for raw_ln in f:
            ln = raw_ln.strip()
            if ln.startswith("^SAMPLE = "):
                if cur:
                    samples.append(cur)
                cur = {"gsm": ln.split("=", 1)[1].strip(), "chars": [], "desc": [], "proto": []}
            elif cur is not None:
                if ln.startswith("!Sample_title = "):
                    cur["title"] = ln.split("=", 1)[1].strip()
                elif ln.startswith("!Sample_source_name_ch1 = "):
                    cur["source"] = ln.split("=", 1)[1].strip()
                elif ln.startswith("!Sample_organism_ch1 = "):
                    cur["organism"] = ln.split("=", 1)[1].strip()
                elif ln.startswith("!Sample_characteristics_ch1 = "):
                    cur["chars"].append(ln.split("=", 1)[1].strip())
                elif ln.startswith("!Sample_description = "):
                    cur["desc"].append(ln.split("=", 1)[1].strip())
                elif ln.startswith("!Sample_treatment_protocol_ch1 = "):
                    cur["proto"].append(ln.split("=", 1)[1].strip())
    if cur:
        samples.append(cur)
    return samples


# ==============================================================================
# SHEET 1: DEPMAP 24Q4 & CTRPv2 CELL LINE MODELS
# ==============================================================================
def build_sheet1_depmap_ctrp_models() -> pd.DataFrame:
    model_meta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
    s0 = json.loads((V5 / "supplement/S0_Master_Reproducibility_Manifest.json").read_text(encoding="utf-8"))

    # Somatic DNA profiles & MAF mutations
    omics_prof = pd.read_csv(DEP24 / "OmicsDefaultModelProfiles.csv")
    mp_dna = omics_prof[omics_prof["ProfileType"].eq("dna")].set_index("ProfileID")["ModelID"].to_dict()
    dna_models = set()
    braf_muts = {}
    other_drv = {}
    drv_genes = {"NRAS", "KRAS", "HRAS", "NF1", "KIT", "GNAQ", "GNA11", "IDH1", "IDH2", "EGFR", "PTEN", "TP53", "CDKN2A"}

    for blk in pd.read_csv(
        DEP24 / "OmicsSomaticMutationsMAFProfile.maf",
        sep="\t",
        chunksize=100000,
        usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Protein_Change", "Variant_Classification"],
    ):
        blk["ModelID"] = blk["Tumor_Sample_Barcode"].map(mp_dna)
        dna_models.update(blk["ModelID"].dropna())
        sub_b = blk[blk["ModelID"].notna() & blk["Hugo_Symbol"].eq("BRAF")]
        for mid, grp in sub_b.groupby("ModelID"):
            pcs = [f"{r.Protein_Change} ({r.Variant_Classification})" if pd.notna(r.Protein_Change) and str(r.Protein_Change).strip()
                   else str(r.Variant_Classification) for r in grp.itertuples()]
            braf_muts.setdefault(mid, []).extend(pcs)
        sub_o = blk[blk["ModelID"].notna() & blk["Hugo_Symbol"].isin(drv_genes)]
        for mid, grp in sub_o.groupby("ModelID"):
            items = [f"{r.Hugo_Symbol}:{r.Protein_Change}" for r in grp.itertuples() if pd.notna(r.Protein_Change) and str(r.Protein_Change).strip()]
            other_drv.setdefault(mid, []).extend(items)

    # CRISPR & RNA & QC library
    cr_raw = pd.read_csv(
        DEP24 / "CRISPRGeneEffect.csv",
        usecols=lambda c: c in ["", "Unnamed: 0", "GPX4 (2879)", "SLC7A11 (23657)", "AIFM2 (84883)"],
        index_col=0,
    )
    cr_raw.columns = [c.split(" (")[0] for c in cr_raw.columns]
    rna_ids = set(pd.read_csv(DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", usecols=[0]).iloc[:, 0])

    qc = pd.read_csv(DEP24 / "AchillesScreenQCReport.csv")
    qc = qc[qc["PassesQC"].eq(True) & qc["CanInclude"].eq(True)]
    lib_map = qc.groupby("ModelID")["Library"].agg(lambda x: "+".join(sorted(set(x)))).to_dict()

    # CTRPv2 joined table & CTRPv2 raw cell_line_name mapping
    ctrp_join = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv").set_index("ModelID")

    def norm(s):
        return "".join(c for c in str(s).upper() if c.isalnum())

    maps = {}
    for mid, r in model_meta.iterrows():
        for k in ["CellLineName", "StrippedCellLineName", "CCLEName"]:
            if pd.notna(r.get(k)):
                maps.setdefault(norm(r[k]), set()).add(mid)
    mp_name = {k: next(iter(v)) for k, v in maps.items() if len(v) == 1}
    idmap = {}
    for mid, r in model_meta.iterrows():
        m_cv = re.search(r"CVCL_\w+", str(r.get("RRID", "")))
        if m_cv:
            idmap.setdefault(m_cv.group(0), set()).add(mid)
    idmap = {k: next(iter(v)) for k, v in idmap.items() if len(v) == 1}
    cinfo = pd.read_csv(CTRP_DIR / "cell_line_names.csv")
    cids = cinfo.drop_duplicates("cell_line_name").set_index("cell_line_name")["cellosaurus_id"].to_dict()
    mod_to_ctrp_names = {}
    for cl in cinfo["cell_line_name"].unique():
        n_m = mp_name.get(norm(cl))
        q_m = idmap.get(str(cids.get(cl)))
        matched = None if (n_m and q_m and n_m != q_m) else (q_m or n_m)
        if matched:
            mod_to_ctrp_names.setdefault(matched, []).append(cl)

    # Union of all Melanoma & Diffuse Glioma models used across CRISPR (66+72), RNA+CRISPR (65+64), or CTRPv2 (all 46+44 RNA-matched or probe-tested)
    set_cr_mel = set(s0["DepMap_24Q4_CRISPR_Melanoma_n66"])
    set_cr_gli = set(s0["DepMap_24Q4_CRISPR_Glioma_n72"])
    set_rc_mel = set(s0["DepMap_24Q4_RNA_CRISPR_Melanoma_n65"])
    set_rc_gli = set(s0["DepMap_24Q4_RNA_CRISPR_Glioma_n64"])
    set_ml210_m = set(s0["CTRPv2_ML210_Melanoma_n43"])
    set_ml210_m42 = set(s0["CTRPv2_ML210_Melanoma_n42_knownBRAF"])
    set_ml210_g = set(s0["CTRPv2_ML210_Glioma_n43"])
    set_rsl3_m = set(s0["CTRPv2_RSL3_Melanoma_n45"])
    set_rsl3_g = set(s0["CTRPv2_RSL3_Glioma_n43"])
    set_ml162_m = set(s0["CTRPv2_ML162_Melanoma_n44"])
    set_ml162_g = set(s0["CTRPv2_ML162_Glioma_n42"])
    set_era_m = set(s0["CTRPv2_erastin_Melanoma_n44"])
    set_era_g = set(s0["CTRPv2_erastin_Glioma_n44"])

    # Also include any CTRPv2 melanoma/glioma model in the 46/44 pan-drug CTRPv2 RNA-matched sets
    ctrp_mg_all = set(ctrp_join[ctrp_join["lineage_group"].isin(["Melanoma", "Glioma"])].index)
    all_mids = sorted(
        set_cr_mel | set_cr_gli | set_ml210_m | set_ml210_g | set_rsl3_m | set_rsl3_g
        | set_ml162_m | set_ml162_g | set_era_m | set_era_g | ctrp_mg_all
    )

    rows = []
    for mid in all_mids:
        r = model_meta.loc[mid]
        lin = "Melanoma" if r["OncotreePrimaryDisease"] == "Melanoma" else "Diffuse Glioma"
        rrid_raw = str(r["RRID"]) if pd.notna(r["RRID"]) else ""
        m_cv = re.search(r"CVCL_\w+", rrid_raw)
        cvcl = m_cv.group(0) if m_cv else ""

        # Exact BRAF status matching raw_join_and_claim_verification.py
        b_list = sorted(set(braf_muts.get(mid, [])))
        if mid not in dna_models:
            b_cat = "Unknown"
            b_detail = "No DepMap DNA somatic mutation profile"
        elif not b_list:
            b_cat = "No BRAF call"
            b_detail = "DNA-profiled; no somatic BRAF variant called"
        elif any(re.search(r"V600E|Val600Glu", x) for x in b_list):
            b_cat = "V600E"
            b_detail = "; ".join(b_list)
        else:
            b_cat = "Other BRAF"
            b_detail = "; ".join(b_list)

        o_detail = "; ".join(sorted(set(other_drv.get(mid, []))))
        in_cr = mid in (set_cr_mel | set_cr_gli)
        in_rc = mid in (set_rc_mel | set_rc_gli)
        in_rna = mid in rna_ids

        gpx4_v = float(cr_raw.loc[mid, "GPX4"]) if mid in cr_raw.index and pd.notna(cr_raw.loc[mid, "GPX4"]) else np.nan
        slc_v = float(cr_raw.loc[mid, "SLC7A11"]) if mid in cr_raw.index and pd.notna(cr_raw.loc[mid, "SLC7A11"]) else np.nan
        aifm2_v = float(cr_raw.loc[mid, "AIFM2"]) if mid in cr_raw.index and pd.notna(cr_raw.loc[mid, "AIFM2"]) else np.nan

        def get_auc(col):
            if mid in ctrp_join.index and pd.notna(ctrp_join.loc[mid, col]):
                return float(ctrp_join.loc[mid, col])
            return np.nan

        rows.append({
            "Lineage_Group": lin,
            "DepMap_ModelID": mid,
            "CellLineName": str(r["CellLineName"]) if pd.notna(r["CellLineName"]) else "",
            "StrippedCellLineName": str(r["StrippedCellLineName"]) if pd.notna(r["StrippedCellLineName"]) else "",
            "CTRPv2_CellLine_Alias": "; ".join(sorted(mod_to_ctrp_names.get(mid, []))),
            "Cellosaurus_ID": cvcl,
            "Donor_PatientID": str(r["PatientID"]) if pd.notna(r["PatientID"]) else "",
            "OncotreeLineage": str(r["OncotreeLineage"]) if pd.notna(r["OncotreeLineage"]) else "",
            "OncotreePrimaryDisease": str(r["OncotreePrimaryDisease"]) if pd.notna(r["OncotreePrimaryDisease"]) else "",
            "OncotreeSubtype": str(r["OncotreeSubtype"]) if pd.notna(r["OncotreeSubtype"]) else "",
            "OncotreeCode": str(r["OncotreeCode"]) if pd.notna(r["OncotreeCode"]) else "",
            "Age": r["Age"] if pd.notna(r["Age"]) else np.nan,
            "Sex": str(r["Sex"]) if pd.notna(r["Sex"]) else "",
            "PrimaryOrMetastasis": str(r["PrimaryOrMetastasis"]) if pd.notna(r["PrimaryOrMetastasis"]) else "",
            "BRAF_Allelic_Category": b_cat,
            "BRAF_Somatic_Mutations_MAF": b_detail,
            "Other_Key_Drivers_MAF": o_detail,
            "Has_DepMap_RNAseq": in_rna,
            "In_DepMap_CRISPR_Cohort": in_cr,
            "In_RNA_CRISPR_Matched_Cohort": in_rc,
            "CRISPR_Passing_Libraries": lib_map.get(mid, ""),
            "In_CTRPv2_ML210": mid in (set_ml210_m | set_ml210_g),
            "In_CTRPv2_ML210_KnownBRAF_CV42": mid in set_ml210_m42,
            "In_CTRPv2_RSL3": mid in (set_rsl3_m | set_rsl3_g),
            "In_CTRPv2_ML162": mid in (set_ml162_m | set_ml162_g),
            "In_CTRPv2_erastin": mid in (set_era_m | set_era_g),
            "GPX4_Chronos": gpx4_v,
            "SLC7A11_Chronos": slc_v,
            "AIFM2_Chronos": aifm2_v,
            "CTRPv2_ML210_AUC": get_auc("ML210"),
            "CTRPv2_RSL3_AUC": get_auc("RSL3"),
            "CTRPv2_ML162_AUC": get_auc("ML162"),
            "CTRPv2_erastin_AUC": get_auc("erastin"),
        })

    df = pd.DataFrame(rows).sort_values(["Lineage_Group", "DepMap_ModelID"]).reset_index(drop=True)
    # Exact count assertions
    assert int(((df.Lineage_Group == "Melanoma") & df.In_DepMap_CRISPR_Cohort).sum()) == 66
    assert int(((df.Lineage_Group == "Diffuse Glioma") & df.In_DepMap_CRISPR_Cohort).sum()) == 72
    assert int(((df.Lineage_Group == "Melanoma") & df.In_RNA_CRISPR_Matched_Cohort).sum()) == 65
    assert int(((df.Lineage_Group == "Diffuse Glioma") & df.In_RNA_CRISPR_Matched_Cohort).sum()) == 64
    assert int(((df.Lineage_Group == "Melanoma") & df.In_CTRPv2_ML210).sum()) == 43
    assert int(((df.Lineage_Group == "Diffuse Glioma") & df.In_CTRPv2_ML210).sum()) == 43
    assert int(df.In_CTRPv2_ML210_KnownBRAF_CV42.sum()) == 42
    assert int(((df.Lineage_Group == "Melanoma") & df.In_CTRPv2_RSL3).sum()) == 45
    assert int(((df.Lineage_Group == "Diffuse Glioma") & df.In_CTRPv2_RSL3).sum()) == 43
    assert int(((df.Lineage_Group == "Melanoma") & df.In_CTRPv2_ML162).sum()) == 44
    assert int(((df.Lineage_Group == "Diffuse Glioma") & df.In_CTRPv2_ML162).sum()) == 42
    assert int(((df.Lineage_Group == "Melanoma") & df.In_CTRPv2_erastin).sum()) == 44
    assert int(((df.Lineage_Group == "Diffuse Glioma") & df.In_CTRPv2_erastin).sum()) == 44
    return df


# ==============================================================================
# SHEET 2: EXPERIMENTAL TREATMENT-RESPONSE BULK RNA-SEQ GEO GSM MANIFEST
# ==============================================================================
def build_sheet2_treatment_bulk_geo() -> pd.DataFrame:
    cvcl_lookup = {
        "M229": "CVCL_D755",
        "M238": "CVCL_D756",
        "M249": "CVCL_D757",
        "M395": "CVCL_H624",
        "M397": "CVCL_D760",
        "SKMEL28": "CVCL_0526",
        "BT-40": "CVCL_M148",
        "STN-49": "None (primary patient-derived line, Patient 49)",
        "SU-aGBM5": "None (primary patient-derived line, Monje lab)",
        "Patient 12": "NA (clinical tumor specimen)",
        "2341": "None (engineered murine glioma model)",
    }
    depmap_lookup = {
        "SKMEL28": "ACH-000632",
    }

    rows = []

    # 1) GSE75299 cell-line GSMs (GSM1949064..GSM1949083 + GSM2775088..GSM2776900)
    s_75299 = [s for s in parse_soft_samples(SHARED / "GSE75299_family.soft.gz") if not s["title"].startswith("Pt")]
    # Map control GSMs for M229 (GSM1949064, GSM1949065 -> M229-P-avg) and M238 (GSM1949074, GSM1949075 -> M238-P-avg)
    for s in s_75299:
        ttl = s["title"]
        gsm = s["gsm"]
        if ttl.startswith("M229-") and not ttl.endswith("DDR"):
            mod = "M229"
            stg = ttl.split("-")[1]
            is_used = True
            ctrl_gsm = "Self (Parental baseline control)" if stg == "P" else "GSM1949064; GSM1949065"
            ctrl_col = "M229-P-avg (mean of M229-P-1, M229-P-2)"
            mat_col = "M229-P-avg" if stg == "P" else f"M229-{stg}-avg"
            dur = {"P": "48 h DMSO baseline", "BRAFi2D": "48 h (2 days)", "DTP": "~9–21 d persister state",
                   "DTPP": "Proliferating persister colonies on BRAFi", "SDR": "Established chronic single-drug resistance (clone R5)"}[stg]
            drug = "DMSO vehicle" if stg == "P" else "Vemurafenib (PLX4032, BRAFi)"
            regimes = {
                "P": "Baseline control for Primary, Acute, Strict_48h, Persister_Ladder",
                "BRAFi2D": "Acute_Catalog; Strict_48h; Persister_Ladder (Supp. Fig. 2, 4a, 6)",
                "DTP": "Primary_Adaptation (Fig. 2–4); Persister_Ladder (Supp. Fig. 2, 4a, 6)",
                "DTPP": "Persister_Ladder (Supp. Fig. 2, 4a)",
                "SDR": "Persister_Ladder n=2 SDR (Supp. Fig. 2, 4a)",
            }[stg]
            role = "Control / Parental" if stg == "P" else "Treated"
        elif ttl.startswith("M238-"):
            mod = "M238"
            stg = ttl.split("-")[1]
            is_used = True
            ctrl_gsm = "Self (Parental baseline control)" if stg == "P" else "GSM1949074; GSM1949075"
            ctrl_col = "M238-P-avg (mean of M238-P-1, M238-P-2)"
            mat_col = "M238-P-avg" if stg == "P" else f"M238-{stg}-avg"
            dur = {"P": "48 h DMSO baseline", "BRAFi2D": "48 h (2 days)", "DTP": "~9–21 d persister state",
                   "DTPP": "Proliferating persister colonies on BRAFi", "SDR": "Established chronic single-drug resistance"}[stg]
            drug = "DMSO vehicle" if stg == "P" else "Vemurafenib (PLX4032, BRAFi)"
            regimes = {
                "P": "Baseline control for Primary, Acute, Strict_48h, Persister_Ladder",
                "BRAFi2D": "Acute_Catalog; Strict_48h; Persister_Ladder (Supp. Fig. 2, 4a, 6)",
                "DTP": "Primary_Adaptation (Fig. 2–4); Persister_Ladder (Supp. Fig. 2, 4a, 6)",
                "DTPP": "Persister_Ladder (Supp. Fig. 2, 4a)",
                "SDR": "Persister_Ladder n=2 SDR (Supp. Fig. 2, 4a)",
            }[stg]
            role = "Control / Parental" if stg == "P" else "Treated"
        else:
            # Later batch DDR / separate sublines in GSE75299 not in batch1/batch3/batch4 primary FPKM matrices
            mod = ttl.split("-")[0].upper()
            is_used = False
            ctrl_gsm = "Not used (separate DDR/resistant subline batch)"
            ctrl_col = "Not in batch1/3/4 parental-DTP FPKM matrix"
            mat_col = ttl
            dur = "Chronic resistant / baseline subline"
            drug = "BRAFi+MEKi (DDR)" if "DDR" in ttl else ("BRAFi (SDR)" if "SDR" in ttl else "DMSO / untreated")
            regimes = "Excluded (DDR or separate batch; M249/SKMEL28 primary series in GSE103688/GSE103687)"
            role = "Excluded from study contrasts"

        rows.append({
            "GSE_Accession": "GSE75299",
            "GSM_ID": gsm,
            "Sample_Title": ttl,
            "Processed_Matrix_File": "GSE75299_CellLine.FPKM.batch1.xlsx" if is_used else "GSE103630 / separate subline batch",
            "Matrix_Column_Used": mat_col,
            "Biological_Model": mod,
            "DepMap_ModelID": depmap_lookup.get(mod, ""),
            "Cellosaurus_ID": cvcl_lookup.get(mod, ""),
            "Species": "Homo sapiens",
            "Lineage_Group": "Melanoma",
            "Source_Diagnosis": "Cutaneous melanoma cell line",
            "BRAF_Annotation": "BRAF V600E",
            "Drug_and_Dose": drug,
            "Treatment_Duration": dur,
            "Contrast_Role": role,
            "Matched_Control_GSM_IDs": ctrl_gsm,
            "Matched_Control_Matrix_Column": ctrl_col,
            "Included_in_Manuscript": is_used,
            "Analysis_Regimes_Used": regimes,
        })

    # 2) GSE103687 (M397, SKMEL28) & GSE103688 (M249, M395)
    for gse, fn, xlsx_name, ctrl_map in [
        ("GSE103687", "GSE103687_family.soft.gz", "GSE103687_CellLine.FPKM.batch4.xlsx",
         {"M397": ("GSM2779261", "M397-P2"), "SKMEL28": ("GSM2779265", "SKMEL28-P2")}),
        ("GSE103688", "GSE103688_family.soft.gz", "GSE103688_CellLine.FPKM.batch3.xlsx",
         {"M249": ("GSM2779269", "M249-P2"), "M395": ("GSM2779273", "M395-P3")}),
    ]:
        for s in parse_soft_samples(SHARED / fn):
            ttl = s["title"]
            parts = ttl.split()
            mod, raw_stg = parts[0], parts[1]
            stg = "BRAFi2D" if raw_stg in ("BRAFi2D", "BRAF2D") else ("P" if raw_stg.startswith("P") else raw_stg)
            c_gsm, c_col = ctrl_map[mod]
            mat_col = c_col if stg == "P" else f"{mod}-{stg}"
            dur = {"P": "Parental baseline", "BRAFi2D": "48 h (2 days)", "DTP": "~9–21 d persister state",
                   "DTPP": "Proliferating persister colonies on BRAFi"}[stg]
            drug = "DMSO / untreated parental" if stg == "P" else "Vemurafenib (PLX4032, BRAFi)"
            regimes = {
                "P": "Baseline control for Primary, Acute, Strict_48h, Persister_Ladder",
                "BRAFi2D": "Acute_Catalog; Strict_48h; Persister_Ladder (Supp. Fig. 4a, 6)",
                "DTP": "Primary_Adaptation (Fig. 2–4); Persister_Ladder (Supp. Fig. 4a, 6)",
                "DTPP": "Persister_Ladder (Supp. Fig. 4a)",
            }[stg]
            rows.append({
                "GSE_Accession": gse,
                "GSM_ID": s["gsm"],
                "Sample_Title": ttl,
                "Processed_Matrix_File": xlsx_name,
                "Matrix_Column_Used": mat_col,
                "Biological_Model": mod,
                "DepMap_ModelID": depmap_lookup.get(mod, ""),
                "Cellosaurus_ID": cvcl_lookup.get(mod, ""),
                "Species": "Homo sapiens",
                "Lineage_Group": "Melanoma",
                "Source_Diagnosis": "Cutaneous melanoma cell line",
                "BRAF_Annotation": "BRAF V600E",
                "Drug_and_Dose": drug,
                "Treatment_Duration": dur,
                "Contrast_Role": "Control / Parental" if stg == "P" else "Treated",
                "Matched_Control_GSM_IDs": "Self (Parental baseline control)" if stg == "P" else c_gsm,
                "Matched_Control_Matrix_Column": c_col,
                "Included_in_Manuscript": True,
                "Analysis_Regimes_Used": regimes,
            })

    # 3) GSE249718 (BT-40, 21 GSM libraries)
    man249 = pd.read_csv(SHARED / "GSE249718_file_manifest.tsv", sep="\t")
    bt_ctrl_gsms = "GSM7961936; GSM7961937; GSM7961938"
    for r in man249.itertuples(index=False):
        ttl = r.title
        tl = ttl.lower()
        if "5d dmso" in tl:
            drug = "DMSO solvent control"
            dur = "5 days"
            role = "Control / Vehicle"
            c_gsm = "Self (5d DMSO control; 3 replicates)"
            used = True
            regimes = "Control for BT-40 5d on-drug (Primary_Adaptation, Acute_Catalog, PyDESeq2_Count_DE)"
        elif "withdrawal" not in tl:
            drug = "Dabrafenib 5 nM (BRAFi)"
            dur = "5 days"
            role = "Treated (Primary on-drug)"
            c_gsm = bt_ctrl_gsms
            used = True
            regimes = "Primary_Adaptation (Fig. 2–4); Acute_Catalog; PyDESeq2_Count_DE (Fig. 4b)"
        else:
            wd = re.search(r"\+ (0\.5h|2h|6h|24h|72h)", tl).group(1)
            drug = f"Dabrafenib 5 nM (5d) followed by {wd} drug withdrawal"
            dur = f"5 days + {wd} washout"
            role = "Washout timecourse (loaded in matrix; not in primary on-drug contrast)"
            c_gsm = bt_ctrl_gsms
            used = False
            regimes = f"Auxiliary withdrawal_{wd} arm in GSE249718 (excluded from on-drug lineage contrasts)"

        rows.append({
            "GSE_Accession": "GSE249718",
            "GSM_ID": r.gsm,
            "Sample_Title": ttl,
            "Processed_Matrix_File": r.filename,
            "Matrix_Column_Used": r.gsm,
            "Biological_Model": "BT-40",
            "DepMap_ModelID": "",
            "Cellosaurus_ID": cvcl_lookup["BT-40"],
            "Species": "Homo sapiens",
            "Lineage_Group": "Astrocytic Glioma",
            "Source_Diagnosis": "Juvenile PXA-like BRAF V600E astrocytic glioma (WHO grade 2/3 PXA spectrum)",
            "BRAF_Annotation": "BRAF V600E (with CDKN2A/B deletion)",
            "Drug_and_Dose": drug,
            "Treatment_Duration": dur,
            "Contrast_Role": role,
            "Matched_Control_GSM_IDs": c_gsm,
            "Matched_Control_Matrix_Column": "Mean of GSM7961936, GSM7961937, GSM7961938",
            "Included_in_Manuscript": used,
            "Analysis_Regimes_Used": regimes,
        })

    # 4) GSE287972 (STN-49 8 GSMs, SU-aGBM5 1 multi-column GSM8756617 -> 6 libraries, plus ancillary Patient 12 & murine 2341)
    for s in parse_soft_samples(SHARED / "GSE287972_family.soft.gz"):
        gsm = s["gsm"]
        ttl = s["title"]
        desc_col = s["desc"][-1].split("|")[-1].strip() if s["desc"] else ""
        if gsm == "GSM8756617":
            # Expand the 6 columns inside GSM8756617_aGBM5_gene_count.csv.gz so every replicate & control pairing is explicit!
            agbm_cols = [
                ("SU-aGBM5_DMSO_1", "DMSO vehicle control", "48 h", "Control / Vehicle", "Self (48h DMSO control; 2 replicates)", True,
                 "Control for SU-aGBM5 48h (Primary_Adaptation, Strict_48h, PyDESeq2) and shared 48h control for 24h"),
                ("SU-aGBM5_DMSO_2", "DMSO vehicle control", "48 h", "Control / Vehicle", "Self (48h DMSO control; 2 replicates)", True,
                 "Control for SU-aGBM5 48h (Primary_Adaptation, Strict_48h, PyDESeq2) and shared 48h control for 24h"),
                ("SU-aGBM5_DT24_1", "Dabrafenib + Trametinib (BRAFi+MEKi)", "24 h", "Treated (24h; shared 48h vehicle)",
                 "GSM8756617 [SU-aGBM5_DMSO_1; SU-aGBM5_DMSO_2] (48h vehicle)", True,
                 "Acute_Catalog & PyDESeq2 Fig. 4b (flagged with *; excluded in Primary & time-matched sensitivity)"),
                ("SU-aGBM5_DT24_2", "Dabrafenib + Trametinib (BRAFi+MEKi)", "24 h", "Treated (24h; shared 48h vehicle)",
                 "GSM8756617 [SU-aGBM5_DMSO_1; SU-aGBM5_DMSO_2] (48h vehicle)", True,
                 "Acute_Catalog & PyDESeq2 Fig. 4b (flagged with *; excluded in Primary & time-matched sensitivity)"),
                ("SU-aGBM5_DT48_1", "Dabrafenib + Trametinib (BRAFi+MEKi)", "48 h", "Treated (Primary time-matched 48h)",
                 "GSM8756617 [SU-aGBM5_DMSO_1; SU-aGBM5_DMSO_2] (time-matched 48h vehicle)", True,
                 "Primary_Adaptation (Fig. 2–4); Strict_48h; PyDESeq2_Count_DE (Fig. 4b)"),
                ("SU-aGBM5_DT48_2", "Dabrafenib + Trametinib (BRAFi+MEKi)", "48 h", "Treated (Primary time-matched 48h)",
                 "GSM8756617 [SU-aGBM5_DMSO_1; SU-aGBM5_DMSO_2] (time-matched 48h vehicle)", True,
                 "Primary_Adaptation (Fig. 2–4); Strict_48h; PyDESeq2_Count_DE (Fig. 4b)"),
            ]
            for mcol, drg, dur, role, cgsm, used, reg in agbm_cols:
                rows.append({
                    "GSE_Accession": "GSE287972",
                    "GSM_ID": gsm,
                    "Sample_Title": f"{ttl} [{mcol}]",
                    "Processed_Matrix_File": "GSM8756617_aGBM5_gene_count.csv.gz",
                    "Matrix_Column_Used": mcol,
                    "Biological_Model": "SU-aGBM5",
                    "DepMap_ModelID": "",
                    "Cellosaurus_ID": cvcl_lookup["SU-aGBM5"],
                    "Species": "Homo sapiens",
                    "Lineage_Group": "Astrocytic Glioma",
                    "Source_Diagnosis": "Young-adult BRAF V600E glioblastoma (IDH-wildtype GBM, WHO grade 4)",
                    "BRAF_Annotation": "BRAF V600E",
                    "Drug_and_Dose": drg,
                    "Treatment_Duration": dur,
                    "Contrast_Role": role,
                    "Matched_Control_GSM_IDs": cgsm,
                    "Matched_Control_Matrix_Column": "SU-aGBM5_DMSO_1; SU-aGBM5_DMSO_2 (48h DMSO)",
                    "Included_in_Manuscript": used,
                    "Analysis_Regimes_Used": reg,
                })
        elif ttl.startswith("STN49"):
            is_ctrl = "DMSO" in ttl
            tp = "24 h" if "24 hrs" in ttl else "48 h"
            ctrl_pair = "GSM8756620; GSM8756621" if tp == "24 h" else "GSM8756624; GSM8756625"
            ctrl_cols = "CTRL24A1_1; CTRL24A2_1" if tp == "24 h" else "CTRL48B1_1; CTRL48B2_1"
            reg = (
                f"Time-matched {tp} control for STN-49" if is_ctrl else
                ("Acute_Catalog; PyDESeq2_Count_DE (Fig. 4b)" if tp == "24 h"
                 else "Primary_Adaptation (Fig. 2–4); Strict_48h; PyDESeq2_Count_DE (Fig. 4b)")
            )
            rows.append({
                "GSE_Accession": "GSE287972",
                "GSM_ID": gsm,
                "Sample_Title": ttl,
                "Processed_Matrix_File": "GSE287972_STN49_gene_count.csv.gz",
                "Matrix_Column_Used": desc_col,
                "Biological_Model": "STN-49",
                "DepMap_ModelID": "",
                "Cellosaurus_ID": cvcl_lookup["STN-49"],
                "Species": "Homo sapiens",
                "Lineage_Group": "Astrocytic Glioma",
                "Source_Diagnosis": "Pediatric BRAF V600E high-grade astrocytic glioma (Patient 49)",
                "BRAF_Annotation": "BRAF V600E (with CDKN2A/B deletion)",
                "Drug_and_Dose": "DMSO vehicle control" if is_ctrl else "Dabrafenib + Trametinib (BRAFi+MEKi)",
                "Treatment_Duration": tp,
                "Contrast_Role": "Control / Vehicle" if is_ctrl else f"Treated (time-matched {tp})",
                "Matched_Control_GSM_IDs": f"Self ({tp} DMSO control)" if is_ctrl else ctrl_pair,
                "Matched_Control_Matrix_Column": ctrl_cols,
                "Included_in_Manuscript": True,
                "Analysis_Regimes_Used": reg,
            })
        elif ttl.startswith("Patient 12"):
            rows.append({
                "GSE_Accession": "GSE287972",
                "GSM_ID": gsm,
                "Sample_Title": ttl,
                "Processed_Matrix_File": "GSE287972_Patient12_gene_count.csv.gz",
                "Matrix_Column_Used": desc_col,
                "Biological_Model": "Patient 12 (FFPE)",
                "DepMap_ModelID": "",
                "Cellosaurus_ID": cvcl_lookup["Patient 12"],
                "Species": "Homo sapiens",
                "Lineage_Group": "Astrocytic Glioma (Clinical)",
                "Source_Diagnosis": "BRAF V600E glioblastoma surgical specimen (n=1 patient pair)",
                "BRAF_Annotation": "BRAF V600E",
                "Drug_and_Dose": "Pre-BRAFi+MEKi baseline" if "pre-" in ttl else "Dabrafenib + Trametinib (post-recurrence)",
                "Treatment_Duration": "Pre-treatment" if "pre-" in ttl else "13 months on BRAFi+MEKi (recurrence)",
                "Contrast_Role": "Excluded (n=1 FFPE surgical recurrence; not pooled with in vitro models)",
                "Matched_Control_GSM_IDs": "Self" if "pre-" in ttl else "GSM8756618",
                "Matched_Control_Matrix_Column": "GSM8756618 (pre-treatment)",
                "Included_in_Manuscript": False,
                "Analysis_Regimes_Used": "Not pooled with human in vitro glioma models",
            })
        elif ttl.startswith("2341"):
            rows.append({
                "GSE_Accession": "GSE287972",
                "GSM_ID": gsm,
                "Sample_Title": ttl,
                "Processed_Matrix_File": "GSE287972_2341_gene_count.csv.gz",
                "Matrix_Column_Used": desc_col,
                "Biological_Model": "2341 (Murine)",
                "DepMap_ModelID": "",
                "Cellosaurus_ID": cvcl_lookup["2341"],
                "Species": "Mus musculus",
                "Lineage_Group": "Murine Glioma (Excluded from human model tests)",
                "Source_Diagnosis": "Murine Braf V600E; Cdkn2a-null glioma line",
                "BRAF_Annotation": "Braf V600E",
                "Drug_and_Dose": "DMSO vehicle" if "DMSO" in ttl else "Dabrafenib + Trametinib (BRAFi+MEKi)",
                "Treatment_Duration": "72 h",
                "Contrast_Role": "Excluded from human cross-lineage tests (murine)",
                "Matched_Control_GSM_IDs": "Self" if "DMSO" in ttl else "GSM8756613; GSM8756614",
                "Matched_Control_Matrix_Column": "C2A_1; C3A_2",
                "Included_in_Manuscript": False,
                "Analysis_Regimes_Used": "Excluded from human cross-lineage permutation tests",
            })

    return pd.DataFrame(rows)


# ==============================================================================
# SHEET 3: CLINICAL PAIRED MELANOMA BIOPSY GEO GSM MANIFEST
# ==============================================================================
def build_sheet3_clinical_geo() -> pd.DataFrame:
    rows = []

    # 1) GSE75299 clinical biopsies (Pt1..Pt8)
    s_75299_pt = [s for s in parse_soft_samples(SHARED / "GSE75299_family.soft.gz") if s["title"].startswith("Pt")]
    pt_base_gsm = {}
    for s in s_75299_pt:
        if "baseline" in s["title"]:
            pt_base_gsm[s["title"].split()[0]] = s["gsm"]

    le28_pts = {"Pt3", "Pt4", "Pt6", "Pt7", "Pt8"}
    for s in s_75299_pt:
        ttl = s["title"]
        pt, phase_tok = ttl.split()[0], ttl.split()[1]
        mat_col = f"{pt}-{phase_tok}"
        chars_dict = dict(x.split(": ", 1) for x in s["chars"] if ": " in x)
        mtype = chars_dict.get("mapki type", "")
        if phase_tok == "baseline":
            phase = "Baseline (Pre-treatment)"
            t_day = "Day 0 (Baseline)"
            drug = "Untreated baseline"
            used = True
            c_gsm = "Self (Patient-matched baseline)"
            note = f"Paired baseline for {pt} (all 7 pairs" + ("; <=28d n=5 subgroup" if pt in le28_pts else "; >28d") + ")"
        elif phase_tok.startswith("RD"):
            phase = "Disease progression / relapse (Excluded from non-relapse on-treatment test)"
            t_day = "Day 261 (Relapse)"
            drug = mtype
            used = False
            c_gsm = pt_base_gsm[pt]
            note = "Excluded from non-relapse on-treatment analysis (relapse biopsy RD261)"
        else:
            day_num = re.search(r"D(\d+)", phase_tok).group(1)
            phase = "On-treatment (Non-relapse regression/residual)"
            t_day = f"Day {day_num} ({phase_tok})"
            drug = mtype
            used = True
            c_gsm = pt_base_gsm[pt]
            note = f"Included in n=7 paired test" + ("; also in <=28d n=5 subgroup (averaged within patient if multiple biopsies)" if int(day_num) <= 28 else " (excluded in <=28d subgroup)")

        rows.append({
            "GSE_Accession": "GSE75299",
            "GSM_ID": s["gsm"],
            "Patient_ID": pt,
            "Sample_Title": ttl,
            "Matrix_Column_Name": mat_col,
            "Diagnosis": "Metastatic BRAF V600-mutant cutaneous melanoma biopsy",
            "BRAF_Annotation": "BRAF V600 mutant (Song et al. 2017)",
            "Biopsy_Phase": phase,
            "Treatment_Time": t_day,
            "Drug_Regimen": drug,
            "Matched_Baseline_Control_GSM": c_gsm,
            "Included_in_Paired_Analysis": used,
            "Analysis_Pairing_Note": note,
        })

    # 2) GSE196434 & GSE77940 from verified secondary_sample_metadata_manifest.csv + secondary_pair_manifest.csv
    sec_meta = pd.read_csv(VER / "clinical_secondary/secondary_sample_metadata_manifest.csv")
    sec_pairs = pd.read_csv(VER / "clinical_secondary/secondary_pair_manifest.csv")

    # Build lookup of pre GSMs per (cohort, patient_id)
    pre_gsm_map = {}
    for (coh, pid), grp in sec_meta[sec_meta["selected_pair"].eq(True)].groupby(["cohort", "patient_id"]):
        pre_gsms = grp[grp["phase"].eq("PRE")]["gsm"].tolist()
        pre_gsm_map[(coh, str(pid))] = "; ".join(pre_gsms)

    # Sort so selected_pair == True comes first within each cohort
    sec_meta = sec_meta.sort_values(["cohort", "selected_pair", "patient_id", "gsm"], ascending=[True, False, True, True])
    for r in sec_meta.itertuples(index=False):
        coh = r.cohort
        pid = str(r.patient_id)
        sel = bool(r.selected_pair)
        ph = str(r.phase)
        if coh == "GSE77940":
            mcol = f"Patient {pid.replace('P','')} {'Pre' if ph == 'PRE' else 'Post'}-{'RAFi' if pid == 'P3' else 'RAF/MEKi'}"
            drg = "Untreated pre-therapy" if ph == "PRE" else ("BRAFi monotherapy" if pid == "P3" else "Dabrafenib + Trametinib (BRAFi+MEKi)")
            tdur = "Baseline (Pre-treatment)" if ph == "PRE" else "Post-relapse (acquired clinical resistance)"
            b_ann = "BRAF V600E/K mutant melanoma (Wagle et al. 2014 / Tirosh et al. 2016)"
            diag = "Metastatic BRAF-mutant melanoma surgical biopsy"
            cgsm = "Self (Pre-treatment baseline)" if ph == "PRE" else pre_gsm_map.get((coh, pid), "")
            note = "Included in GSE77940 n=6 paired pre- vs post-relapse cohort"
        else:
            mcol = str(r.matrix_column) if pd.notna(r.matrix_column) else ""
            drg_raw = str(r.drug) if pd.notna(r.drug) else ""
            drg = f"Untreated prior to {drg_raw}" if ph == "PRE" else drg_raw
            tdur = "Pre-treatment FFPE baseline" if ph == "PRE" else "Post-progression / resistant FFPE biopsy"
            b_ann = "BRAF V600-mutant metastatic melanoma (Vergani et al. 2022)"
            diag = "Metastatic melanoma FFPE specimen"
            cgsm = ("Self (Pre-treatment baseline)" if ph == "PRE" else pre_gsm_map.get((coh, pid), "")) if sel else "Unpaired in series (no matched pre/post pair)"
            note = (f"Included in GSE196434 n=9 patient-paired FFPE analysis (28 paired libraries; patient-phase mean)"
                    if sel else "Excluded (unpaired lesion in GSE196434 91-sample series)")

        rows.append({
            "GSE_Accession": coh,
            "GSM_ID": r.gsm,
            "Patient_ID": pid,
            "Sample_Title": str(r.title),
            "Matrix_Column_Name": mcol,
            "Diagnosis": diag,
            "BRAF_Annotation": b_ann,
            "Biopsy_Phase": ph,
            "Treatment_Time": tdur,
            "Drug_Regimen": drg,
            "Matched_Baseline_Control_GSM": cgsm,
            "Included_in_Paired_Analysis": sel,
            "Analysis_Pairing_Note": note,
        })

    return pd.DataFrame(rows)


# ==============================================================================
# SHEET 4: AUXILIARY SINGLE-CELL COHORTS (GSE116237, GSE72056, GSE288791)
# ==============================================================================
def build_sheet4_auxiliary_scrna() -> pd.DataFrame:
    rows = [
        # Rambow GSE116237
        {
            "GSE_Accession": "GSE116237",
            "GSM_or_Subpool_ID": "MEL006_T0_naive (172 cells)",
            "Model_or_Donor": "MEL006 PDX (single human donor PDX; host-mouse IDs unavailable)",
            "Species": "Homo sapiens (PDX in mouse)",
            "Lineage_Group": "Melanoma (scRNA-seq)",
            "Diagnosis": "Cutaneous BRAF V600E melanoma patient-derived xenograft",
            "BRAF_Annotation": "BRAF V600E",
            "Drug_and_Dose": "Untreated (T0 naive)",
            "Treatment_Duration": "Day 0 (Baseline)",
            "Matched_Control_Arm": "Self (T0_naive baseline, n=172 cells)",
            "Cell_Count_Analyzed": 172,
            "Expression_Scale_and_Role": "ln(1 + norm counts); descriptive stage trajectory (Rambow et al. 2018)",
        },
        {
            "GSE_Accession": "GSE116237",
            "GSM_or_Subpool_ID": "MEL006_T4_early (155 cells)",
            "Model_or_Donor": "MEL006 PDX",
            "Species": "Homo sapiens (PDX in mouse)",
            "Lineage_Group": "Melanoma (scRNA-seq)",
            "Diagnosis": "Cutaneous BRAF V600E melanoma PDX",
            "BRAF_Annotation": "BRAF V600E",
            "Drug_and_Dose": "Dabrafenib + Trametinib (in vivo BRAFi+MEKi)",
            "Treatment_Duration": "Day 4 (Early response)",
            "Matched_Control_Arm": "MEL006_T0_naive (n=172 cells)",
            "Cell_Count_Analyzed": 155,
            "Expression_Scale_and_Role": "ln(1 + norm counts); descriptive stage trajectory",
        },
        {
            "GSE_Accession": "GSE116237",
            "GSM_or_Subpool_ID": "MEL006_T28_MRD (199 cells: NGFR>1 n=32; Enz>3 n=7; Remainder n=160)",
            "Model_or_Donor": "MEL006 PDX",
            "Species": "Homo sapiens (PDX in mouse)",
            "Lineage_Group": "Melanoma (scRNA-seq)",
            "Diagnosis": "Cutaneous BRAF V600E melanoma PDX",
            "BRAF_Annotation": "BRAF V600E",
            "Drug_and_Dose": "Dabrafenib + Trametinib (in vivo BRAFi+MEKi)",
            "Treatment_Duration": "Day 28 (Minimal residual disease, MRD)",
            "Matched_Control_Arm": "MEL006_T0_naive (n=172 cells); within-T28 operational subsets in Supp. Fig. 4b & Manifest S3",
            "Cell_Count_Analyzed": 199,
            "Expression_Scale_and_Role": "ln(1 + norm counts); descriptive operational subsets in Supp. Fig. 4b",
        },
        {
            "GSE_Accession": "GSE116237",
            "GSM_or_Subpool_ID": "MEL006_Tres_resistant (148 cells)",
            "Model_or_Donor": "MEL006 PDX",
            "Species": "Homo sapiens (PDX in mouse)",
            "Lineage_Group": "Melanoma (scRNA-seq)",
            "Diagnosis": "Cutaneous BRAF V600E melanoma PDX",
            "BRAF_Annotation": "BRAF V600E",
            "Drug_and_Dose": "Dabrafenib + Trametinib (in vivo BRAFi+MEKi)",
            "Treatment_Duration": "Relapse / acquired resistance on therapy",
            "Matched_Control_Arm": "MEL006_T0_naive (n=172 cells)",
            "Cell_Count_Analyzed": 148,
            "Expression_Scale_and_Role": "ln(1 + norm counts); descriptive stage trajectory",
        },
        # Tirosh GSE72056
        {
            "GSE_Accession": "GSE72056",
            "GSM_or_Subpool_ID": "Pooled malignant melanoma cells across 15 patient tumors (1,257 cells; tertiles n=419 each)",
            "Model_or_Donor": "15 patient tumors with annotated malignant cells (Tirosh et al. 2016)",
            "Species": "Homo sapiens",
            "Lineage_Group": "Melanoma (scRNA-seq)",
            "Diagnosis": "Metastatic cutaneous melanoma surgical resections",
            "BRAF_Annotation": "Mixed clinical BRAF/NRAS/WT tumors (analyzed cross-sectionally)",
            "Drug_and_Dose": "Cross-sectional clinical resections (untreated / post-therapy mix)",
            "Treatment_Duration": "Cross-sectional snapshot",
            "Matched_Control_Arm": "Internal comparison across global AXL10 - MITF9 tertiles (n=419 MITF-high vs n=419 AXL-high)",
            "Cell_Count_Analyzed": 1257,
            "Expression_Scale_and_Role": "log2(TPM/10 + 1); descriptive cross-sectional state context in Supp. Fig. 4b",
        },
        # Xing murine scRNA GSE288791 / GSM8775515
        {
            "GSE_Accession": "GSE288791",
            "GSM_or_Subpool_ID": "GSM8775515 [Sample tag S10_Control]",
            "Model_or_Donor": "RCAS-BRAF V600E / Tp53-deleted C57BL/6 mouse (1 mouse tag)",
            "Species": "Mus musculus",
            "Lineage_Group": "Murine Glioma (Ancillary scRNA-seq)",
            "Diagnosis": "Engineered murine RCAS-BRAF V600E / Tp53-deleted glioma",
            "BRAF_Annotation": "Braf V600E; Tp53-deleted",
            "Drug_and_Dose": "Vehicle control",
            "Treatment_Duration": "14 days in vivo",
            "Matched_Control_Arm": "Self (S10_Control, n=352 glial-marker-enriched cells)",
            "Cell_Count_Analyzed": 352,
            "Expression_Scale_and_Role": "ln(1 + norm counts); Leiden clusters 1,5,9,10,11,13,14 (not CNV-validated; never pooled with human)",
        },
        {
            "GSE_Accession": "GSE288791",
            "GSM_or_Subpool_ID": "GSM8775515 [Sample tag S5_BRAFi_MEKi]",
            "Model_or_Donor": "RCAS-BRAF V600E / Tp53-deleted C57BL/6 mouse (1 mouse tag)",
            "Species": "Mus musculus",
            "Lineage_Group": "Murine Glioma (Ancillary scRNA-seq)",
            "Diagnosis": "Engineered murine RCAS-BRAF V600E / Tp53-deleted glioma",
            "BRAF_Annotation": "Braf V600E; Tp53-deleted",
            "Drug_and_Dose": "Dabrafenib + Trametinib (BRAFi+MEKi)",
            "Treatment_Duration": "14 days in vivo",
            "Matched_Control_Arm": "GSM8775515 [S10_Control] (n=352 cells)",
            "Cell_Count_Analyzed": 169,
            "Expression_Scale_and_Role": "ln(1 + norm counts); ancillary check of near-zero melanin-enzyme expression",
        },
        {
            "GSE_Accession": "GSE288791",
            "GSM_or_Subpool_ID": "GSM8775515 [Sample tag S9_ICI]",
            "Model_or_Donor": "RCAS-BRAF V600E / Tp53-deleted C57BL/6 mouse (1 mouse tag)",
            "Species": "Mus musculus",
            "Lineage_Group": "Murine Glioma (Ancillary scRNA-seq)",
            "Diagnosis": "Engineered murine RCAS-BRAF V600E / Tp53-deleted glioma",
            "BRAF_Annotation": "Braf V600E; Tp53-deleted",
            "Drug_and_Dose": "Anti-PD-L1 + Anti-CTLA-4 (ICI)",
            "Treatment_Duration": "14 days in vivo",
            "Matched_Control_Arm": "GSM8775515 [S10_Control] (n=352 cells)",
            "Cell_Count_Analyzed": 511,
            "Expression_Scale_and_Role": "ln(1 + norm counts); ancillary murine arm",
        },
        {
            "GSE_Accession": "GSE288791",
            "GSM_or_Subpool_ID": "GSM8775515 [Sample tag S12_BRAFi_MEKi_ICI]",
            "Model_or_Donor": "RCAS-BRAF V600E / Tp53-deleted C57BL/6 mouse (1 mouse tag)",
            "Species": "Mus musculus",
            "Lineage_Group": "Murine Glioma (Ancillary scRNA-seq)",
            "Diagnosis": "Engineered murine RCAS-BRAF V600E / Tp53-deleted glioma",
            "BRAF_Annotation": "Braf V600E; Tp53-deleted",
            "Drug_and_Dose": "Dabrafenib + Trametinib + Anti-PD-L1 + Anti-CTLA-4",
            "Treatment_Duration": "14 days in vivo",
            "Matched_Control_Arm": "GSM8775515 [S10_Control] (n=352 cells)",
            "Cell_Count_Analyzed": 378,
            "Expression_Scale_and_Role": "ln(1 + norm counts); ancillary murine arm",
        },
    ]
    return pd.DataFrame(rows)


# ==============================================================================
# SHEET 5: COMPLETE CTRPv2 COMPOUND ID & METADATA TABLE (545 ENTRIES)
# ==============================================================================
def build_sheet5_ctrp_compounds(df_models: pd.DataFrame) -> pd.DataFrame:
    dnames = pd.read_csv(CTRP_DIR / "drug_names.csv")
    with zipfile.ZipFile(ROOT / "reanalysis_20261110/data/CTRPv2.zip") as zf:
        with zf.open("CTRPv2/drug_smiles.csv") as f:
            smiles_df = pd.read_csv(f)[["drug_name", "canonical_smiles"]].drop_duplicates("drug_name")

    # Map CTRPv2 cell_line_name -> DepMap ModelID for our Melanoma & Diffuse Glioma cohorts
    alias_to_mod = {}
    mod_to_lin = df_models.set_index("DepMap_ModelID")["Lineage_Group"].to_dict()
    mod_has_rna = df_models.set_index("DepMap_ModelID")["Has_DepMap_RNAseq"].to_dict()
    for r in df_models.itertuples(index=False):
        if r.CTRPv2_CellLine_Alias:
            for al in r.CTRPv2_CellLine_Alias.split("; "):
                alias_to_mod[al] = r.DepMap_ModelID

    # Scan CTRPv2.csv in chunks to collect exact master_cpd_id(s), dose ranges, and per-lineage model counts!
    cpd_ids = {}
    min_doses = {}
    max_doses = {}
    conc_pts = {}
    mel_all_mods = {}
    mel_rna_mods = {}
    gli_all_mods = {}
    gli_rna_mods = {}

    for blk in pd.read_csv(
        CTRP_DIR / "CTRPv2.csv",
        usecols=["cell_line_name", "drug_name", "master_cpd_id", "area_under_curve", "min_dose_M", "max_dose_M", "conc_pts_fit"],
        chunksize=120000,
    ):
        for dname, grp in blk.groupby("drug_name"):
            mids_cpd = grp["master_cpd_id"].dropna().unique()
            cpd_ids.setdefault(dname, set()).update(str(int(x)) if float(x).is_integer() else str(x) for x in mids_cpd)
            if grp["min_dose_M"].notna().any():
                min_doses[dname] = min(min_doses.get(dname, np.inf), float(grp["min_dose_M"].min()))
            if grp["max_dose_M"].notna().any():
                max_doses[dname] = max(max_doses.get(dname, -np.inf), float(grp["max_dose_M"].max()))
            if grp["conc_pts_fit"].notna().any():
                conc_pts.setdefault(dname, []).extend(grp["conc_pts_fit"].dropna().tolist())

        sub = blk[blk["cell_line_name"].isin(alias_to_mod) & blk["area_under_curve"].notna()].copy()
        if len(sub):
            sub["ModelID"] = sub["cell_line_name"].map(alias_to_mod)
            for (dname, mid), _ in sub.groupby(["drug_name", "ModelID"]):
                if mod_to_lin[mid] == "Melanoma":
                    mel_all_mods.setdefault(dname, set()).add(mid)
                    if mod_has_rna[mid]:
                        mel_rna_mods.setdefault(dname, set()).add(mid)
                else:
                    gli_all_mods.setdefault(dname, set()).add(mid)
                    if mod_has_rna[mid]:
                        gli_rna_mods.setdefault(dname, set()).add(mid)

    g491_set = set(pd.read_csv(ROOT / "manuscript_update_20261121/analysis/glioma_CTRPv2_KEGG80_panZ_all_drugs_n20.csv")["drug_name"])
    m475_set = set(pd.read_csv(ROOT / "manuscript_update_20261121/analysis/melanoma_CTRPv2_Mel5_panZ_all_drugs_n20.csv")["drug_name"])

    primary_roles = {
        "ML210": (1, "ML210", "Primary ferroptosis probe (direct covalent GPX4 inhibitor; 4-drug BH family)"),
        "(1S,3R)-Rsl3": (2, "RSL3", "Primary ferroptosis probe (direct covalent GPX4 inhibitor; 4-drug BH family)"),
        "ML162": (3, "ML162", "Primary ferroptosis probe (direct covalent GPX4 inhibitor; 4-drug BH family)"),
        "erastin": (4, "erastin", "Primary ferroptosis probe (system xc- / cystine import inhibitor; 4-drug BH family)"),
        "PLX-4032": (5, "PLX-4032 (vemurafenib)", "Targeted BRAF V600E inhibitor negative-control comparator"),
        "PLX-4720": (6, "PLX-4720", "Targeted BRAF V600E inhibitor negative-control comparator"),
        "ML320": (7, "ML320", "Non-ferroptosis GSK3B small-molecule probe comparator"),
    }

    out = dnames.merge(smiles_df, on="drug_name", how="left")
    rows = []
    for r in out.itertuples(index=False):
        dn = r.drug_name
        prio, disp, role = primary_roles.get(dn, (99, dn, "CTRPv2 pan-drug specificity library entry"))
        is_sa = "mol-mol" not in dn.lower()
        c_pts = conc_pts.get(dn, [])
        rows.append({
            "_prio": prio,
            "CTRPv2_drug_name": dn,
            "Manuscript_Display_Name": disp,
            "CTRPv2_master_cpd_id": "; ".join(sorted(cpd_ids.get(dn, set()))),
            "PubChem_CID_or_Combo_ID": str(r.pubchem_id),
            "Entry_Type": "Single agent" if is_sa else "Fixed-ratio combination",
            "Manuscript_Analysis_Role": role,
            "n_Melanoma_CTRPv2_Models": len(mel_all_mods.get(dn, set())),
            "n_Melanoma_RNA_Matched": len(mel_rna_mods.get(dn, set())),
            "In_Melanoma_PanDrug_475": dn in m475_set,
            "n_Glioma_CTRPv2_Models": len(gli_all_mods.get(dn, set())),
            "n_Glioma_RNA_Matched": len(gli_rna_mods.get(dn, set())),
            "In_Glioma_PanDrug_491": dn in g491_set,
            "Min_Dose_M": min_doses.get(dn, np.nan),
            "Max_Dose_M": max_doses.get(dn, np.nan),
            "Median_Conc_Points": float(np.median(c_pts)) if c_pts else np.nan,
            "Canonical_SMILES": str(r.canonical_smiles) if pd.notna(r.canonical_smiles) else "",
        })

    df_c = pd.DataFrame(rows).sort_values(["_prio", "CTRPv2_drug_name"]).drop(columns=["_prio"]).reset_index(drop=True)
    assert int(df_c["In_Melanoma_PanDrug_475"].sum()) == 475
    assert int(df_c["In_Glioma_PanDrug_491"].sum()) == 491
    return df_c


# ==============================================================================
# FORMAT & EXPORT MULTI-SHEET EXCEL WORKBOOK
# ==============================================================================
def style_workbook(wb: openpyxl.Workbook):
    hdr_fill = PatternFill("solid", fgColor="0F4D92")
    hdr_font = Font(name="Arial", size=10, bold=True, color="FFFFFF")
    body_font = Font(name="Arial", size=9.5, color="222222")
    bold_font = Font(name="Arial", size=9.5, bold=True, color="0F4D92")
    alt_fill = PatternFill("solid", fgColor="F6F9FC")
    thin_side = Side(style="thin", color="D9E1EC")
    hdr_side = Side(style="medium", color="0F4D92")
    border_cell = Border(left=thin_side, right=thin_side, top=thin_side, bottom=thin_side)
    border_hdr = Border(left=thin_side, right=thin_side, top=hdr_side, bottom=hdr_side)

    for ws in wb.worksheets:
        ws.views.sheetView[0].showGridLines = True
        ws.freeze_panes = "A2"
        max_col = ws.max_column
        max_row = ws.max_row
        ws.auto_filter.ref = f"A1:{get_column_letter(max_col)}{max_row}"

        for col_idx in range(1, max_col + 1):
            cell_h = ws.cell(row=1, column=col_idx)
            cell_h.fill = hdr_fill
            cell_h.font = hdr_font
            cell_h.alignment = Alignment(horizontal="left", vertical="center", wrap_text=True)
            cell_h.border = border_hdr
        ws.row_dimensions[1].height = 26

        for r_idx in range(2, max_row + 1):
            is_alt = (r_idx % 2 == 0)
            for c_idx in range(1, max_col + 1):
                c = ws.cell(row=r_idx, column=c_idx)
                c.font = bold_font if (ws.title == "00_README_Overview" and c_idx == 1) else body_font
                if is_alt:
                    c.fill = alt_fill
                c.border = border_cell
                if isinstance(c.value, float):
                    col_name = str(ws.cell(row=1, column=c_idx).value)
                    if "Dose" in col_name:
                        c.number_format = "0.00E+00"
                    elif "Age" in col_name or "Points" in col_name:
                        c.number_format = "0"
                    else:
                        c.number_format = "0.0000"
                c.alignment = Alignment(vertical="center", wrap_text=False)

        # Auto-fit column widths cleanly (clamped between 11 and 52 chars)
        for col_idx in range(1, max_col + 1):
            col_letter = get_column_letter(col_idx)
            header_len = len(str(ws.cell(row=1, column=col_idx).value or ""))
            sample_lens = [
                len(str(ws.cell(row=r_i, column=col_idx).value or ""))
                for r_i in range(2, min(max_row + 1, 250))
            ]
            best = max([header_len] + sample_lens) + 3
            ws.column_dimensions[col_letter].width = min(max(best, 12), 52)


def main():
    print("Building reproducibility Excel workbook...")
    df_s1 = build_sheet1_depmap_ctrp_models()
    df_s2 = build_sheet2_treatment_bulk_geo()
    df_s3 = build_sheet3_clinical_geo()
    df_s4 = build_sheet4_auxiliary_scrna()
    df_s5 = build_sheet5_ctrp_compounds(df_s1)

    df_readme = pd.DataFrame([
        {
            "Sheet_Name": "01_DepMap_CTRPv2_Models",
            "Rows": len(df_s1),
            "Contents_Summary": "All 152 unique human melanoma (n=68) and diffuse-glioma (n=84) cell line models across DepMap Public 24Q4 CRISPR (66 melanoma, 72 glioma), RNA+CRISPR (65, 64), and CTRPv2 (46, 44).",
            "Key_Identifiers_and_Fields": "DepMap_ModelID (ACH-*), CellLineName, CTRPv2_CellLine_Alias, Cellosaurus_ID (CVCL_*), Donor_PatientID (PT-*), Oncotree diagnosis/subtype, exact somatic BRAF & MAPK/glioma driver mutations (MAF), CRISPR library, cohort flags, GPX4/SLC7A11/AIFM2 Chronos, and CTRPv2 ML210/RSL3/ML162/erastin AUCs.",
        },
        {
            "Sheet_Name": "02_Treatment_Bulk_GEO_GSM",
            "Rows": len(df_s2),
            "Contents_Summary": "Experimental treatment-response bulk RNA-seq GSM sample manifest across GSE75299, GSE103687, GSE103688 (6 human BRAF V600E melanoma lines: M229, M238, M249, M395, M397, SKMEL28), GSE249718 (BT-40, 21 libraries), and GSE287972 (STN-49 8 libraries; SU-aGBM5 6 libraries inside GSM8756617; plus unpooled ancillary records).",
            "Key_Identifiers_and_Fields": "GSE_Accession, GSM_ID, Matrix_Column_Used, Biological_Model, Cellosaurus_ID, Source_Diagnosis, BRAF_Annotation, Drug_and_Dose, Treatment_Duration, Contrast_Role, Matched_Control_GSM_IDs, and Analysis_Regimes_Used.",
        },
        {
            "Sheet_Name": "03_Clinical_Biopsy_GEO_GSM",
            "Rows": len(df_s3),
            "Contents_Summary": "Clinical melanoma bulk biopsy GSM manifest across GSE75299 (n=7 non-relapse pairs; <=28d n=5 subgroup; plus 1 excluded progression biopsy), GSE196434 (n=9 FFPE pairs across 28 paired libraries + 63 unpaired series libraries), and GSE77940 (n=6 relapse pairs, 12 libraries).",
            "Key_Identifiers_and_Fields": "GSE_Accession, GSM_ID, Patient_ID, Matrix_Column_Name, Diagnosis, BRAF_Annotation, Biopsy_Phase, Treatment_Time, Drug_Regimen, Matched_Baseline_Control_GSM, Included_in_Paired_Analysis.",
        },
        {
            "Sheet_Name": "04_Auxiliary_scRNA_GEO",
            "Rows": len(df_s4),
            "Contents_Summary": "Auxiliary single-cell RNA-seq provenance and arm matching for Rambow et al. MEL006 PDX (GSE116237, 674 cells), Tirosh et al. patient melanomas (GSE72056, 1,257 cells across 15 tumors), and Xing et al. murine RCAS-BRAF V600E/Tp53-deleted glioma (GSE288791 / GSM8775515, 1,410 glial-enriched cells across 4 single-mouse sample tags).",
            "Key_Identifiers_and_Fields": "GSE_Accession, GSM_or_Subpool_ID, Model_or_Donor, Species, Diagnosis, BRAF_Annotation, Drug_and_Dose, Treatment_Duration, Matched_Control_Arm, Cell_Count_Analyzed.",
        },
        {
            "Sheet_Name": "05_CTRPv2_Compounds",
            "Rows": len(df_s5),
            "Contents_Summary": "Complete CTRPv2 compound & fixed-ratio combination dictionary (545 total entries; 491 tested in n>=20 diffuse glioma, 475 tested in n>=20 melanoma), with primary ferroptosis probes (ML210, RSL3, ML162, erastin) and targeted control probes listed first.",
            "Key_Identifiers_and_Fields": "CTRPv2_drug_name, CTRPv2_master_cpd_id, PubChem_CID_or_Combo_ID, Entry_Type, Manuscript_Analysis_Role, per-lineage model counts, pan-drug screen inclusion flags, dose range (M), and Canonical_SMILES.",
        },
    ])

    with pd.ExcelWriter(OUT_XLSX_ROOT, engine="openpyxl") as writer:
        df_readme.to_excel(writer, sheet_name="00_README_Overview", index=False)
        df_s1.to_excel(writer, sheet_name="01_DepMap_CTRPv2_Models", index=False)
        df_s2.to_excel(writer, sheet_name="02_Treatment_Bulk_GEO_GSM", index=False)
        df_s3.to_excel(writer, sheet_name="03_Clinical_Biopsy_GEO_GSM", index=False)
        df_s4.to_excel(writer, sheet_name="04_Auxiliary_scRNA_GEO", index=False)
        df_s5.to_excel(writer, sheet_name="05_CTRPv2_Compounds", index=False)

    wb = openpyxl.load_workbook(OUT_XLSX_ROOT)
    style_workbook(wb)
    wb.save(OUT_XLSX_ROOT)
    shutil.copy2(OUT_XLSX_ROOT, OUT_XLSX_SUPP)

    print("Saved formatted Excel workbook to:")
    print(" ", OUT_XLSX_ROOT)
    print(" ", OUT_XLSX_SUPP)
    for name, d in [
        ("00_README_Overview", df_readme),
        ("01_DepMap_CTRPv2_Models", df_s1),
        ("02_Treatment_Bulk_GEO_GSM", df_s2),
        ("03_Clinical_Biopsy_GEO_GSM", df_s3),
        ("04_Auxiliary_scRNA_GEO", df_s4),
        ("05_CTRPv2_Compounds", df_s5),
    ]:
        print(f"  Sheet {name}: {d.shape[0]} rows x {d.shape[1]} cols")
    print("\nTop 7 CTRPv2 compounds check:")
    print(df_s5.head(7)[["CTRPv2_drug_name", "CTRPv2_master_cpd_id", "PubChem_CID_or_Combo_ID", "n_Melanoma_RNA_Matched", "n_Glioma_RNA_Matched"]].to_string(index=False))


if __name__ == "__main__":
    main()
