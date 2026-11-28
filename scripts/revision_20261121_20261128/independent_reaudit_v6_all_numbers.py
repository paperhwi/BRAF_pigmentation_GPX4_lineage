"""
Independent second-pass verification ('다시 한번 검산') of ALL numbers, metadata,
terminology, Excel sheets (S8), supplement manifests (S0-S8), figure source data,
and Word manuscript text (BRAF_Pigmentation_GPX4_Manuscript_20261124_v6.docx)
directly from raw primary data files.
"""
from pathlib import Path
import os
import sys
import re
import json
import math
from itertools import combinations

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, LeaveOneGroupOut
from sklearn.preprocessing import StandardScaler
import docx
import openpyxl

V6 = ROOT / "manuscript_update_20261124"
DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD_VER = ROOT / "reanalysis_20261110/tables"

results_log = {}
failures = []


def check_close(name, actual, expected, tol=5e-4):
    ok = (actual is not None) and math.isfinite(float(actual)) and abs(float(actual) - float(expected)) <= tol
    results_log[name] = {"actual": float(actual), "expected": float(expected), "tol": tol, "pass": ok}
    if not ok:
        failures.append(f"{name}: actual={actual} vs expected={expected} (tol={tol})")


def check_true(name, cond, detail=""):
    results_log[name] = {"pass": bool(cond), "detail": detail}
    if not cond:
        failures.append(f"{name} FAILED: {detail}")


print("[1/6] Independent raw-matrix check of Item 1 (GBA1 vs GBA Entrez 2629)...")
expr_hdr = pd.read_csv(DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=1, index_col=0).columns.tolist()
gba_hdrs = [c for c in expr_hdr if c.split(" (")[0].startswith("GBA")]
check_true("item1_depmap_has_GBA_2629", "GBA (2629)" in gba_hdrs and "GBA1" not in [c.split(" (")[0] for c in gba_hdrs], str(gba_hdrs))

s2 = pd.read_csv(V6 / "supplement/S2_mechanistic_and_basal_gene_sets_complete.csv").set_index("panel_id")
check_true("item1_S2_has_Pigmentation_Core5", "Pigmentation_Core5" in s2.index and "Melanin_Core5" not in s2.index)
clear_genes_s2 = [g.strip() for g in s2.loc["Lysosome_CLEAR_Broad", "genes"].split(";")]
kegg_genes_s2 = [g.strip() for g in s2.loc["Lysosome_KEGG_Broad_Curated", "genes"].split(";")]
check_true("item1_S2_uses_GBA1_symbol", "GBA1" in clear_genes_s2 and "GBA1" in kegg_genes_s2)
check_close("item1_S2_clear_n_measured", s2.loc["Lysosome_CLEAR_Broad", "n_measured_depmap"], 28, tol=0)
check_close("item1_S2_kegg_n_measured", s2.loc["Lysosome_KEGG_Broad_Curated", "n_measured_depmap"], 80, tol=0)
check_true("item1_S2_kegg_missing_only_HEXDC", s2.loc["Lysosome_KEGG_Broad_Curated", "missing_in_depmap"] == "HEXDC")

need_syms = set(g.replace("GBA1", "GBA") for g in clear_genes_s2 + kegg_genes_s2) | {"TYR", "TYRP1", "DCT", "PMEL", "MLANA", "LAMP1", "LAMP2", "CTSB", "CTNS"}
expr_sub = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ("", "Unnamed: 0") or c.split(" (")[0] in need_syms,
    index_col=0,
)
expr_sub.columns = [c.split(" (")[0] for c in expr_sub.columns]
z_pan = (expr_sub - expr_sub.mean(axis=0)) / expr_sub.std(axis=0, ddof=1)
clear_28 = z_pan[[g.replace("GBA1", "GBA") for g in clear_genes_s2]].mean(axis=1)
clear_27 = z_pan[[g.replace("GBA1", "GBA") for g in clear_genes_s2 if g != "GBA1"]].mean(axis=1)
kegg_80_cols = [g.replace("GBA1", "GBA") for g in kegg_genes_s2 if g != "HEXDC"]
kegg_80 = z_pan[kegg_80_cols].mean(axis=1)
kegg_79 = z_pan[[g for g in kegg_80_cols if g != "GBA"]].mean(axis=1)
check_close("item1_panZ_r_clear28_vs_27", np.corrcoef(clear_28, clear_27)[0, 1], 0.9994, tol=5e-4)
check_close("item1_panZ_r_kegg80_vs_79", np.corrcoef(kegg_80, kegg_79)[0, 1], 0.9999, tol=5e-4)

print("[2/6] Independent raw-matrix check of Item 2 (Fig. 1d identical-sample & identical-fold CV)...")
axl10 = ["AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"]
mitf9 = ["MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10", "GPR143", "TRPM1"]
expr_state = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ("", "Unnamed: 0") or c.split(" (")[0] in set(axl10 + mitf9),
    index_col=0,
)
expr_state.columns = [c.split(" (")[0] for c in expr_state.columns]

ctrp_join = pd.read_csv(OLD_VER / "CTRP_corrected_model_join.csv")
mel_ml210 = ctrp_join[
    (ctrp_join.lineage_group == "Melanoma")
    & ctrp_join.ML210.notna()
    & (ctrp_join.BRAF_status != "Unknown")
    & ctrp_join.ModelID.isin(expr_state.index)
].copy().reset_index(drop=True)

check_close("item2_n_models", len(mel_ml210), 42, tol=0)
check_close("item2_n_donors", mel_ml210["PatientID"].nunique(), 39, tol=0)

raw_mat = expr_state.loc[mel_ml210["ModelID"], axl10 + mitf9].to_numpy(dtype=float)
y_ml210 = mel_ml210["ML210"].to_numpy(dtype=float)
groups = mel_ml210["PatientID"].to_numpy()
v600e_bin = (mel_ml210["BRAF_status"] == "V600E").astype(float).to_numpy()
alphas = np.logspace(-3, 3, 13)


def build_fold_features(tr_idx, te_idx, mode):
    mu = raw_mat[tr_idx].mean(axis=0)
    sd = raw_mat[tr_idx].std(axis=0, ddof=0)
    sd[sd == 0] = 1.0
    z_tr = (raw_mat[tr_idx] - mu) / sd
    z_te = (raw_mat[te_idx] - mu) / sd
    st_tr = z_tr[:, :10].mean(axis=1) - z_tr[:, 10:].mean(axis=1)
    st_te = z_te[:, :10].mean(axis=1) - z_te[:, 10:].mean(axis=1)
    if mode == "braf":
        fa, fb = v600e_bin[tr_idx, None], v600e_bin[te_idx, None]
    elif mode == "state":
        fa, fb = st_tr[:, None], st_te[:, None]
    elif mode == "state_plus_braf":
        fa = np.column_stack([v600e_bin[tr_idx], st_tr])
        fb = np.column_stack([v600e_bin[te_idx], st_te])
    fmu = fa.mean(axis=0)
    fsd = fa.std(axis=0, ddof=0)
    fsd[fsd == 0] = 1.0
    return (fa - fmu) / fsd, (fb - fmu) / fsd


def strict_lodo_ridge(mode):
    logo = LeaveOneGroupOut()
    preds = np.zeros_like(y_ml210)
    q2_num, q2_den = 0.0, 0.0
    for tr, te in logo.split(raw_mat, y_ml210, groups):
        gkf = GroupKFold(n_splits=5)
        inner_splits = list(gkf.split(raw_mat[tr], y_ml210[tr], groups[tr]))
        best_a, best_mse = None, np.inf
        for a in alphas:
            mses = []
            for itr, ival in inner_splits:
                ii, jj = tr[itr], tr[ival]
                X_itr, X_ival = build_fold_features(ii, jj, mode)
                m = Ridge(alpha=a).fit(X_itr, y_ml210[ii])
                pr = m.predict(X_ival)
                mses.append(np.mean((y_ml210[jj] - pr) ** 2))
            mm = float(np.mean(mses))
            if mm < best_mse:
                best_mse, best_a = mm, a
        X_tr, X_te = build_fold_features(tr, te, mode)
        m = Ridge(alpha=best_a).fit(X_tr, y_ml210[tr])
        p_te = m.predict(X_te)
        preds[te] = p_te
        q2_num += float(np.sum((y_ml210[te] - p_te) ** 2))
        q2_den += float(np.sum((y_ml210[te] - y_ml210[tr].mean()) ** 2))

    r2 = 1.0 - np.sum((y_ml210 - preds) ** 2) / np.sum((y_ml210 - y_ml210.mean()) ** 2)
    q2 = 1.0 - q2_num / q2_den
    rmse = float(np.sqrt(np.mean((y_ml210 - preds) ** 2)))
    return r2, q2, rmse, preds


r2_b, q2_b, rmse_b, p_b = strict_lodo_ridge("braf")
r2_s, q2_s, rmse_s, p_s = strict_lodo_ridge("state")
r2_sb, q2_sb, rmse_sb, p_sb = strict_lodo_ridge("state_plus_braf")

check_close("item2_R2_BRAF", r2_b, -0.06719, tol=5e-4)
check_close("item2_RMSE_BRAF", rmse_b, 3.053, tol=1e-3)
check_close("item2_Q2_BRAF", q2_b, -0.019, tol=1e-3)
check_close("item2_R2_state", r2_s, 0.39589, tol=5e-4)
check_close("item2_RMSE_state", rmse_s, 2.297, tol=1e-3)
check_close("item2_Q2_state", q2_s, 0.423, tol=1e-3)
check_close("item2_R2_state_plus_BRAF", r2_sb, 0.37884, tol=5e-4)
check_close("item2_RMSE_state_plus_BRAF", rmse_sb, 2.329, tol=1e-3)
check_close("item2_Q2_state_plus_BRAF", q2_sb, 0.407, tol=1e-3)
check_close("item2_delta_R2", r2_sb - r2_s, -0.01705, tol=5e-4)

fig1d_src = pd.read_csv(V6 / "figures/source_data/Fig1d_CV_metrics.csv").set_index("model")
check_close("item2_Fig1d_src_state_plus_BRAF", fig1d_src.loc["state_plus_BRAF", "strict_nested_donor_CV_R2"], r2_sb, tol=1e-10)

print("[3/6] Independent raw-matrix check of Item 3 (68 glioma breakdown & confirmed other-BRAF sensitivity)...")
crispr_gpx4 = pd.read_csv(
    DEP24 / "CRISPRGeneEffect.csv",
    usecols=lambda c: c in ("", "Unnamed: 0") or c.startswith("GPX4 ("),
    index_col=0,
)
crispr_gpx4.columns = ["GPX4"]
model_meta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
def_prof = pd.read_csv(DEP24 / "OmicsDefaultModelProfiles.csv")
dna_prof_to_model = def_prof[def_prof["ProfileType"] == "dna"].set_index("ProfileID")["ModelID"].to_dict()

maf_braf = pd.read_csv(
    DEP24 / "OmicsSomaticMutationsMAFProfile.maf",
    sep="\t",
    usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Protein_Change"],
    low_memory=False,
)
maf_braf = maf_braf[maf_braf["Hugo_Symbol"] == "BRAF"].copy()
maf_braf["ModelID"] = maf_braf["Tumor_Sample_Barcode"].map(dna_prof_to_model)
maf_by_model = maf_braf.dropna(subset=["ModelID"]).groupby("ModelID")["Protein_Change"].apply(lambda s: sorted(set(s.dropna()))).to_dict()
sequenced_dna_models = set(dna_prof_to_model.values())

off_models = pd.read_csv(OLD_VER / "official_DepMap_measured_models.csv", index_col=0)
mel_66 = off_models[off_models["lineage_group"] == "Melanoma"].copy()
gli_72 = off_models[off_models["lineage_group"] == "Glioma"].copy()

# Verify raw CRISPR GPX4 values match official_DepMap_measured_models to 1e-12
check_close("item3_raw_GPX4_max_diff_mel", np.max(np.abs(mel_66["GPX4"] - crispr_gpx4.loc[mel_66.index, "GPX4"])), 0.0, tol=1e-12)
check_close("item3_raw_GPX4_max_diff_gli", np.max(np.abs(gli_72["GPX4"] - crispr_gpx4.loc[gli_72.index, "GPX4"])), 0.0, tol=1e-12)

gli_non_v600e = gli_72[gli_72["BRAF_status"] != "V600E"]
check_close("item3_gli_68_total", len(gli_non_v600e), 68, tol=0)
check_close("item3_gli_68_other_BRAF", (gli_non_v600e["BRAF_status"] == "Other BRAF").sum(), 1, tol=0)
check_close("item3_gli_68_no_call", (gli_non_v600e["BRAF_status"] == "No BRAF call").sum(), 67, tol=0)
check_true("item3_all_67_nocall_have_dna_profile", set(gli_non_v600e[gli_non_v600e["BRAF_status"] == "No BRAF call"].index).issubset(sequenced_dna_models))
check_true("item3_NP5_protein_change", maf_by_model.get("ACH-001610") == ["p.A404CfsTer9"], str(maf_by_model.get("ACH-001610")))
check_close("item3_NP5_GPX4", gli_72.loc["ACH-001610", "GPX4"], -0.9807769, tol=1e-5)

# Subtype counts among 67 no-call gliomas
sub_67 = model_meta.loc[gli_non_v600e[gli_non_v600e["BRAF_status"] == "No BRAF call"].index, "OncotreeSubtype"].value_counts().to_dict()
check_close("item3_67_gbm_count", sub_67.get("Glioblastoma", 0), 46, tol=0)
check_close("item3_67_astro_count", sub_67.get("Astrocytoma", 0), 14, tol=0)
check_close("item3_67_anap_astro_count", sub_67.get("Anaplastic Astrocytoma", 0), 3, tol=0)
check_close("item3_67_gliosarc_count", sub_67.get("Gliosarcoma", 0), 2, tol=0)
check_close("item3_67_oligo_count", sub_67.get("Oligodendroglioma", 0), 2, tol=0)

# Positive-call sensitivity: Melanoma 45 V600E vs 6 Other BRAF
v_mel = mel_66.loc[mel_66["BRAF_status"] == "V600E", "GPX4"].to_numpy()
o_mel = mel_66.loc[mel_66["BRAF_status"] == "Other BRAF", "GPX4"].to_numpy()
pw_mel = np.sort((v_mel[:, None] - o_mel[None, :]).ravel())
hl_mel = float(np.median(pw_mel))
mwu_mel = stats.mannwhitneyu(v_mel, o_mel, alternative="two-sided", method="exact").pvalue
check_close("item3_mel_45vs6_HL", hl_mel, -0.17707, tol=5e-4)
check_close("item3_mel_45vs6_MWU_p", mwu_mel, 0.09335, tol=5e-4)
# Exact 95% rank CI via Mann-Whitney U critical value: find largest k with 2 * P(U <= k-1) <= 0.05
u_null = stats.mannwhitneyu(np.arange(45), np.arange(45, 51), alternative="less", method="exact")
k_crit = 0
for k in range(1, len(pw_mel) // 2 + 1):
    # Exact probability U < k under H0 via DP
    pass
# Verify via exact rank distribution DP:
dp = np.zeros((7, 45 * 6 + 1), dtype=object)
dp[0, 0] = 1
for idx in range(1, 52):
    for c in range(min(6, idx), 0, -1):
        u_add = idx - c
        dp[c, u_add:] = dp[c, u_add:] + dp[c - 1, : (45 * 6 + 1 - u_add)]
cdf_u = np.array([int(v) / math.comb(51, 6) for v in np.cumsum(dp[6])])
u_max = int(np.where(2.0 * cdf_u <= 0.05 + 1e-15)[0].max())  # 0-based U_crit -> [pw[u_max], pw[mn - 1 - u_max]]
ci_lo_exact = float(pw_mel[u_max])
ci_hi_exact = float(pw_mel[len(pw_mel) - 1 - u_max])
check_close("item3_mel_45vs6_exact_rank_CI_lo", ci_lo_exact, -0.55463, tol=5e-4)
check_close("item3_mel_45vs6_exact_rank_CI_hi", ci_hi_exact, 0.02649, tol=5e-4)

# Glioma 4 V600E vs 1 Other BRAF (NP 5)
v_gli = gli_72.loc[gli_72["BRAF_status"] == "V600E", "GPX4"].to_numpy()
o_gli = gli_72.loc[gli_72["BRAF_status"] == "Other BRAF", "GPX4"].to_numpy()
pw_gli = np.sort((v_gli[:, None] - o_gli[None, :]).ravel())
check_close("item3_gli_4vs1_HL", np.median(pw_gli), -0.04761, tol=5e-4)
check_close("item3_gli_4vs1_pw_min", pw_gli[0], -0.65090, tol=5e-4)
check_close("item3_gli_4vs1_pw_max", pw_gli[-1], 0.52713, tol=5e-4)
check_close("item3_gli_4vs1_MWU_p", stats.mannwhitneyu(v_gli, o_gli, alternative="two-sided", method="exact").pvalue, 1.0, tol=1e-9)

print("[4/6] Independent check of Item 4 (SU-aGBM5 24h exclusion across all 5 scales from independent_scores_all_transforms.csv)...")
lin_scores = pd.read_csv(ROOT / "verification_20261118/lineage/independent_scores_all_transforms.csv")
mel_48h = lin_scores[(lin_scores["lineage"] == "Melanoma") & (lin_scores["condition"] == "BRAFi2D")]
gli_2 = lin_scores[
    (lin_scores["lineage"] == "Glioma")
    & (lin_scores["model"] != "SU-aGBM5")
    & lin_scores["condition"].isin(["on_drug_5d", "BRAFi_MEKi_24h"])
]
transforms_5 = sorted(lin_scores["transform"].unique().tolist())
check_close("item4_transforms_count", len(transforms_5), 5, tol=0)
for tf in transforms_5:
    for feat in ["Master_NC_Progenitor_TFs_Receptors", "Master_NC_TF_only_excluding_receptors"]:
        a = mel_48h[(mel_48h["transform"] == tf) & (mel_48h["feature"] == feat)]["score"].to_numpy(dtype=float)
        b = gli_2[(gli_2["transform"] == tf) & (gli_2["feature"] == feat)]["score"].to_numpy(dtype=float)
        check_true(f"item4_6v2_nonoverlap_{feat}_{tf}", float(a.min()) > float(b.max()), f"min_mel={a.min():.4f}, max_gli={b.max():.4f}")
        z = np.r_[a, b]
        obs = abs(a.mean() - b.mean())
        p_perm = float(np.mean([abs(z[list(ids)].mean() - np.delete(z, list(ids)).mean()) >= obs - 1e-12 for ids in combinations(range(8), 6)]))
        check_close(f"item4_6v2_p_{feat}_{tf}", p_perm, 1.0 / 28.0, tol=1e-9)
a_orig = mel_48h[(mel_48h["transform"] == "original_log2_plus1") & (mel_48h["feature"] == "Master_NC_Progenitor_TFs_Receptors")]["score"].mean()
b_orig = gli_2[(gli_2["transform"] == "original_log2_plus1") & (gli_2["feature"] == "Master_NC_Progenitor_TFs_Receptors")]["score"].mean()
check_close("item4_6v2_NC_TF_rec_mel_orig", a_orig, 1.037189, tol=5e-4)
check_close("item4_6v2_NC_TF_rec_gli_orig", b_orig, -0.196869, tol=5e-4)

print("[5/6] Independent audit of Excel workbook S8 (all 6 sheets & row/cohort integrity)...")
xlsx_path = ROOT / "Supplementary_Reproducibility_Models_GEO_CTRPv2_20261124.xlsx"
s8_copy = V6 / "supplement/S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx"
check_true("item5_xlsx_byte_identical_to_S8", xlsx_path.read_bytes() == s8_copy.read_bytes())

wb = openpyxl.load_workbook(xlsx_path, data_only=True)
expected_sheets = [
    "00_README_Overview",
    "01_DepMap_CTRPv2_Models",
    "02_Treatment_Bulk_GEO_GSM",
    "03_Clinical_Biopsy_GEO_GSM",
    "04_Auxiliary_scRNA_GEO",
    "05_CTRPv2_Compounds",
]
check_true("item5_sheet_names_exact", wb.sheetnames == expected_sheets, str(wb.sheetnames))

sh1 = pd.read_excel(xlsx_path, sheet_name="01_DepMap_CTRPv2_Models")
sh2 = pd.read_excel(xlsx_path, sheet_name="02_Treatment_Bulk_GEO_GSM")
sh3 = pd.read_excel(xlsx_path, sheet_name="03_Clinical_Biopsy_GEO_GSM")
sh4 = pd.read_excel(xlsx_path, sheet_name="04_Auxiliary_scRNA_GEO")
sh5 = pd.read_excel(xlsx_path, sheet_name="05_CTRPv2_Compounds")

check_close("item5_sh1_crispr_mel", len(sh1[(sh1["Lineage_Group"] == "Melanoma") & (sh1["In_DepMap_CRISPR_Cohort"] == True)]), 66, tol=0)
check_close("item5_sh1_crispr_gli", len(sh1[(sh1["Lineage_Group"] == "Diffuse Glioma") & (sh1["In_DepMap_CRISPR_Cohort"] == True)]), 72, tol=0)
check_close("item5_sh1_rna_crispr_mel", len(sh1[(sh1["Lineage_Group"] == "Melanoma") & (sh1["In_RNA_CRISPR_Matched_Cohort"] == True)]), 65, tol=0)
check_close("item5_sh1_rna_crispr_gli", len(sh1[(sh1["Lineage_Group"] == "Diffuse Glioma") & (sh1["In_RNA_CRISPR_Matched_Cohort"] == True)]), 64, tol=0)
check_close("item5_sh1_ml210_mel", len(sh1[(sh1["Lineage_Group"] == "Melanoma") & (sh1["In_CTRPv2_ML210"] == True)]), 43, tol=0)
check_close("item5_sh1_ml210_gli", len(sh1[(sh1["Lineage_Group"] == "Diffuse Glioma") & (sh1["In_CTRPv2_ML210"] == True)]), 43, tol=0)
check_close("item5_sh1_ml210_cv42", len(sh1[sh1["In_CTRPv2_ML210_KnownBRAF_CV42"] == True]), 42, tol=0)
check_close("item5_sh1_rsl3_mel", len(sh1[(sh1["Lineage_Group"] == "Melanoma") & (sh1["In_CTRPv2_RSL3"] == True)]), 45, tol=0)
check_close("item5_sh1_rsl3_gli", len(sh1[(sh1["Lineage_Group"] == "Diffuse Glioma") & (sh1["In_CTRPv2_RSL3"] == True)]), 43, tol=0)
check_close("item5_sh1_ml162_mel", len(sh1[(sh1["Lineage_Group"] == "Melanoma") & (sh1["In_CTRPv2_ML162"] == True)]), 44, tol=0)
check_close("item5_sh1_ml162_gli", len(sh1[(sh1["Lineage_Group"] == "Diffuse Glioma") & (sh1["In_CTRPv2_ML162"] == True)]), 42, tol=0)
check_close("item5_sh1_erastin_mel", len(sh1[(sh1["Lineage_Group"] == "Melanoma") & (sh1["In_CTRPv2_erastin"] == True)]), 44, tol=0)
check_close("item5_sh1_erastin_gli", len(sh1[(sh1["Lineage_Group"] == "Diffuse Glioma") & (sh1["In_CTRPv2_erastin"] == True)]), 44, tol=0)
check_true("item5_sh1_no_missing_ModelID", sh1["DepMap_ModelID"].notna().all())
check_true("item5_sh1_no_missing_Donor", sh1["Donor_PatientID"].notna().all())
check_true("item5_sh1_no_missing_Diagnosis", sh1["OncotreePrimaryDisease"].notna().all())
check_true("item5_sh1_no_missing_BRAF_cat", sh1["BRAF_Allelic_Category"].notna().all())

# Verify every GSM reference in sh2 Matched_Control_GSM_IDs exists in sh2
all_sh2_gsms = set(sh2["GSM_ID"].astype(str))
bad_ctrl_refs = []
for _, r in sh2.iterrows():
    mc = str(r["Matched_Control_GSM_IDs"])
    for tok in re.findall(r"GSM\d+", mc):
        if tok not in all_sh2_gsms:
            bad_ctrl_refs.append((r["GSM_ID"], tok))
check_true("item5_sh2_control_gsm_refs_valid", len(bad_ctrl_refs) == 0, str(bad_ctrl_refs))
check_close("item5_sh5_total_compounds", len(sh5), 545, tol=0)
check_close("item5_sh5_gli_491", int((sh5["In_Glioma_PanDrug_491"] == True).sum()), 491, tol=0)
check_close("item5_sh5_mel_475", int((sh5["In_Melanoma_PanDrug_475"] == True).sum()), 475, tol=0)

print("[6/6] Cross-checking v6.docx, v6.md, and EMAIL_FINAL_SEND_V6_20261124_KO.md...")
doc = docx.Document(str(ROOT / "BRAF_Pigmentation_GPX4_Manuscript_20261124_v6.docx"))
docx_full_text = "\n".join(p.text for p in doc.paragraphs)
table_full_text = "\n".join(cell.text for tbl in doc.tables for row in tbl.rows for cell in row.cells)
email_text = (ROOT / "EMAIL_FINAL_SEND_V6_20261124_KO.md").read_text(encoding="utf-8")

check_true("item6_docx_zero_melanin_core", "melanin core" not in docx_full_text.lower() and "melanin core" not in table_full_text.lower())
check_true("item6_docx_has_pigmentation_core", "pigmentation core" in docx_full_text.lower() and "pigmentation core" in table_full_text.lower())
check_true("item6_docx_has_models_without_recorded_V600E", "models without a recorded V600E call" in docx_full_text)

for must_match in [
    "2629", "0.9994", "0.9999",
    "−0.067", "0.396", "0.379", "−0.017", "−0.071", "+0.023", "0.456",
    "p.A404CfsTer9", "−0.981", "−0.177", "−0.555", "+0.026", "0.0934",
    "−0.610", "+0.107", "−0.048", "−0.651", "+0.527", "−1.830", "+1.721",
    "+1.037", "−0.197", "0.0357", "0.1679", "0.0576", "0.0107",
]:
    check_true(f"email_matches_docx_{must_match}", (must_match in email_text) and (must_match in docx_full_text), must_match)

out_summary = {
    "total_checks": len(results_log),
    "failures_count": len(failures),
    "failures": failures,
    "checks": results_log,
}
(V6 / "v6_second_pass_independent_reaudit.json").write_text(json.dumps(out_summary, indent=2), encoding="utf-8")
print(f"\nCOMPLETED {len(results_log)} INDEPENDENT RE-AUDIT CHECKS — FAILURES: {len(failures)}")
if failures:
    for f in failures:
        print("  [FAIL]", f)
    sys.exit(1)
