"""
Recompute secondary basal glioma metrics across Group 1 (Molecular GBM), Group 1+2, and Original 72:
  1. Supp. Fig. 4b: DepMap medians & Mann-Whitney P vs melanoma (n=65) for Pigmentation_Core5, Melanin_Enzymes3, Lysosome_Core4, CTNS
  2. Supp. Fig. 5c: Unadjusted Spearman rho (pan-Z and raw log2) for AIFM2, Pigmentation_Core5, Lysosome_Core4, Lysosome_CLEAR_Broad, Lysosome_KEGG_Full, CTNS against GPX4 Chronos and CTRPv2 ML210/RSL3/ML162/erastin (+ PLX-4032, PLX-4720, ML320)
  3. Supp. Fig. 5d: CTRPv2 pan-drug specificity of 80-gene KEGG lysosome across all entries with n>=20 in Group 1 and Group 1+2 (and n>=30 / n>=35 well-measured)
  4. Treatment-response models (BT-40, STN-49, SU-aGBM5): exact baseline & on-drug expression/counts of CDKN2A, CDKN2B, MTAP, TP53, RB1, IDH1, IDH2, H3-3A (H3F3A), H3C2, TERT, EGFR, PDGFRA, GFAP, OLIG2
"""
import json
from pathlib import Path
import sys
import warnings

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = ROOT / "manuscript_update_20261130"
OUT_AN = BASE / "analysis"
DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
CTRP_DIR = ROOT / "reanalysis_20261110/data/CTRPv2"
OLD_TAB = ROOT / "reanalysis_20261110/tables"
MECH = ROOT / "mechanistic_dissection_20261120"
SHARED = ROOT.parent / "05_public_data_preliminary/braf"

who = pd.read_csv(BASE / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
g1_ids = set(who[who["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
g12_ids = set(who[who["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])].index)
all78_ids = set(who.index)

models = pd.read_csv(OLD_TAB / "official_DepMap_measured_models.csv", index_col=0)
ctrp = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv")

s2 = pd.read_csv(ROOT / "manuscript_update_20261124/supplement/S2_mechanistic_and_basal_gene_sets_complete.csv")
kegg_genes = ["GBA" if g == "GBA1" else g for g in s2.set_index("panel_id").loc["Lysosome_KEGG_Broad_Curated", "genes"].split(";") if g.strip()]
clear_genes = ["GBA" if g == "GBA1" else g for g in s2.set_index("panel_id").loc["Lysosome_CLEAR_Broad", "genes"].split(";") if g.strip()]

need_genes = sorted(set(kegg_genes + clear_genes + [
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "AIFM2", "LAMP1", "LAMP2", "CTSB", "CTNS"
]))
expr = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in need_genes,
    index_col=0,
)
expr.columns = [c.split(" (")[0] for c in expr.columns]
expr = expr.loc[:, ~expr.columns.duplicated()]
z_pan = (expr - expr.mean(axis=0)) / expr.std(axis=0)  # ddof=1

kegg80 = [g for g in kegg_genes if g in expr.columns]
clear28 = [g for g in clear_genes if g in expr.columns]


def make_scores(mat):
    sc = pd.DataFrame(index=mat.index)
    sc["Pigmentation_Core5"] = mat[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean(axis=1)
    sc["Melanin_Enzymes3"] = mat[["TYR", "TYRP1", "DCT"]].mean(axis=1)
    sc["Lysosome_Core4"] = mat[["LAMP1", "LAMP2", "CTSB", "CTNS"]].mean(axis=1)
    sc["Lysosome_CLEAR_Broad"] = mat[clear28].mean(axis=1)
    sc["Lysosome_KEGG_Full"] = mat[kegg80].mean(axis=1)
    sc["CTNS_Single"] = mat["CTNS"]
    sc["FSP1_AIFM2_Single"] = mat["AIFM2"]
    return sc


sc_raw = make_scores(expr)
sc_panz = make_scores(z_pan)

mel_rna_ids = models[models["lineage_group"] == "Melanoma"].index.intersection(expr.index)

# 1. Supp. Fig. 4b DepMap medians & Mann-Whitney P vs melanoma (n=65)
s4b_rows = []
for cname, gset in [("Group1_MolecularGBM", g1_ids), ("Group12_IDHwt_H3wt", g12_ids), ("Original_DiffuseGlioma_64", all78_ids)]:
    g_ids = models[(models["lineage_group"] == "Glioma") & models.index.isin(gset)].index.intersection(expr.index)
    for feat in ["Pigmentation_Core5", "Melanin_Enzymes3", "Lysosome_Core4", "CTNS_Single"]:
        gv = sc_raw.loc[g_ids, feat]
        mv = sc_raw.loc[mel_rna_ids, feat]
        _, pv = stats.mannwhitneyu(gv, mv, alternative="two-sided")
        s4b_rows.append({
            "cohort": cname, "feature": feat, "n_gli": len(gv), "n_mel": len(mv),
            "med_gli": float(gv.median()), "med_mel": float(mv.median()), "MW_p": float(pv)
        })
pd.DataFrame(s4b_rows).to_csv(OUT_AN / "08_SuppFig4b_DepMap_medians_recomputed.csv", index=False)

# 2. Supp. Fig. 5c Unadjusted correlations in glioma (pan-Z & raw log2)
s5c_rows = []
for scale_lbl, sc_mat in [("pan_Z", sc_panz), ("raw_log2", sc_raw)]:
    for cname, gset in [("Group1_MolecularGBM", g1_ids), ("Group12_IDHwt_H3wt", g12_ids), ("Original_DiffuseGlioma_64", all78_ids)]:
        g_cr = models[(models["lineage_group"] == "Glioma") & models.index.isin(gset)][["GPX4"]].join(sc_mat, how="inner").dropna(subset=["GPX4"])
        g_ct = ctrp[(ctrp["lineage_group"] == "Glioma") & ctrp["ModelID"].isin(gset)].set_index("ModelID").join(sc_mat, how="inner")
        for feat in ["FSP1_AIFM2_Single", "Pigmentation_Core5", "Lysosome_Core4", "Lysosome_CLEAR_Broad", "Lysosome_KEGG_Full", "CTNS_Single"]:
            r, p = stats.spearmanr(g_cr[feat], g_cr["GPX4"])
            s5c_rows.append({"scale": scale_lbl, "cohort": cname, "endpoint": "GPX4_Chronos", "feature": feat, "n": len(g_cr), "rho": float(r), "p": float(p)})
            for drug in ["ML210", "RSL3", "ML162", "erastin"]:
                sub_d = g_ct[[feat, drug]].dropna()
                rd, pd_v = stats.spearmanr(sub_d[feat], sub_d[drug])
                s5c_rows.append({"scale": scale_lbl, "cohort": cname, "endpoint": drug, "feature": feat, "n": len(sub_d), "rho": float(rd), "p": float(pd_v)})
pd.DataFrame(s5c_rows).to_csv(OUT_AN / "09_SuppFig5c_glioma_correlations_recomputed.csv", index=False)

# 3. Treatment-response models (BT-40, STN-49, SU-aGBM5) exact marker check
tx_genes = ["BRAF", "IDH1", "IDH2", "H3F3A", "H3-3A", "HIST1H3B", "H3C2", "CDKN2A", "CDKN2B", "MTAP", "TP53", "RB1", "PTEN", "TERT", "EGFR", "ATRX", "GFAP", "OLIG2", "PDGFRA", "SOX10"]
tx_summary = {}

# BT-40 GSE249718 (3 DMSO + 3 5d dabrafenib)
man249 = pd.read_csv(SHARED / "GSE249718_file_manifest.tsv", sep="\t")
bt_tabs = []
for _, mr in man249[man249["filename"].str.contains("control-t0|treatment-t0", na=False)].iterrows():
    t = pd.read_csv(SHARED / mr["filename"], sep="\t")
    t["sym"] = t["name"].astype(str).str.strip().str.upper()
    cnt_col = [c for c in t.columns if "count" in c.lower() or "read" in c.lower()][0]
    sub = t[t["sym"].isin(tx_genes)].groupby("sym")[[cnt_col, "TPM", "FPKM"]].sum()
    sub = sub.rename(columns={cnt_col: "counts"})
    bt_tabs.append((mr["filename"][:10], sub))
bt_summary = {}
for g in tx_genes:
    vals_cnt = [tb.loc[g, "counts"] for _, tb in bt_tabs if g in tb.index]
    vals_tpm = [tb.loc[g, "TPM"] for _, tb in bt_tabs if g in tb.index]
    if vals_cnt:
        bt_summary[g] = {"counts_range_6libs": f"{min(vals_cnt):.0f}-{max(vals_cnt):.0f}", "TPM_range_6libs": f"{min(vals_tpm):.3f}-{max(vals_tpm):.3f}"}
tx_summary["BT-40_GSE249718"] = bt_summary

# STN-49 GSE287972
stn = pd.read_csv(SHARED / "GSE287972_STN49_gene_count.csv.gz")
stn["sym"] = stn["gene_name"].astype(str).str.strip().str.upper()
stn_cols = [c for c in stn.columns if "STN49" in c or "DMSO" in c or "BRAFi" in c or c.startswith("S")]
# identify numeric count columns
num_cols_stn = [c for c in stn.select_dtypes(include=[np.number]).columns if "id" not in c.lower() and "len" not in c.lower() and "start" not in c.lower() and "end" not in c.lower()]
stn_sub = stn[stn["sym"].isin(tx_genes)].groupby("sym")[num_cols_stn].sum()
tx_summary["STN-49_GSE287972_cols"] = num_cols_stn
tx_summary["STN-49_GSE287972"] = {
    g: f"{int(stn_sub.loc[g].min())}-{int(stn_sub.loc[g].max())}" for g in stn_sub.index
}

# SU-aGBM5 GSM8756617
agbm = pd.read_csv(ROOT / "reanalysis_20261110/data/geo/GSM8756617_aGBM5_gene_count.csv.gz")
agbm["sym"] = agbm["HGNC"].astype(str).str.strip().str.upper()
num_cols_agbm = [c for c in agbm.select_dtypes(include=[np.number]).columns if "id" not in c.lower() and "len" not in c.lower()]
agbm_sub = agbm[agbm["sym"].isin(tx_genes)].groupby("sym")[num_cols_agbm].sum()
tx_summary["SU-aGBM5_GSM8756617_cols"] = num_cols_agbm
tx_summary["SU-aGBM5_GSM8756617"] = {
    g: f"{int(agbm_sub.loc[g].min())}-{int(agbm_sub.loc[g].max())}" for g in agbm_sub.index
}

(OUT_AN / "10_treatment_3models_marker_counts.json").write_text(json.dumps(tx_summary, indent=2), encoding="utf-8")

print("=== SuppFig 4b DepMap Medians ===")
print(pd.DataFrame(s4b_rows).to_string(index=False))
print("\n=== SuppFig 5c Glioma Correlations (pan_Z) ===")
print(pd.DataFrame(s5c_rows).query("scale == 'pan_Z' and endpoint in ['GPX4_Chronos', 'ML210', 'RSL3', 'ML162']").to_string(index=False))
print("\n=== Treatment 3 Models Marker Counts ===")
print(json.dumps(tx_summary, indent=2))
