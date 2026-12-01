"""
Step 1 (v9, 2026-12-01):
Complete recomputation of ALL WHO 2021 CNS5 cohorts and sensitivities with
Cellosaurus-confirmed ACN melanoma cross-contaminant LN-464 (ACH-000676)
STRICTLY EXCLUDED from every cohort and pan-cancer analysis.

10 Glioma Cohorts Evaluated (ALL exclude ACH-000676):
  1. Group1_MolecularGBM               : Primary cohort (n=55 CRISPR, 50 RNA, 35-36 CTRPv2)
  2. Group12_IDHwt_H3wt                : Secondary cohort (n=69 CRISPR, 61 RNA, 40-42 CTRPv2)
  3. Sens_BroadGlioma_Excl_LN464_n71   : Legacy broad cohort without LN-464 (n=71 CRISPR, 63 RNA, 42-44 CTRPv2)
  4. Sens_Group1_CleanNoProblematic    : Group 1 excl. 8 Cellosaurus problematic lines (n=49 CRISPR, 45 RNA, 31-32 CTRPv2)
  5. Sens_Group12_CleanNoProblematic   : Group 1+2 excl. 8 Cellosaurus problematic lines (n=62 CRISPR, 55 RNA, 36-38 CTRPv2)
  6. Sens_Broad71_CleanNoProblematic   : Broad n=71 excl. 8 Cellosaurus problematic lines (n=64 CRISPR, 57 RNA, 38-40 CTRPv2)
  7. Sens_Group1_Excl_AM38_DBTRG       : Group 1 excl. AM-38 & DBTRG-05MG (epithelioid GBM vs PXA overlap; n=53 CRISPR, 48 RNA, 34 CTRPv2)
  8. Sens_Group12_Excl_AM38_DBTRG      : Group 1+2 excl. AM-38 & DBTRG-05MG (n=67 CRISPR, 59 RNA, 38-40 CTRPv2)
  9. Sens_Group12_Excl_AM38_DBTRG_NMCG1: Group 1+2 excl. AM-38, DBTRG-05MG & NMC-G1 (n=66 CRISPR, 58 RNA, 38-39 CTRPv2)
 10. Sens_Group1_DepMapOnlyStrict      : Strict DepMap-24Q4-only Group 1 (n=47 CRISPR, 45 RNA, 32 CTRPv2)
"""
import json
import math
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
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

V8 = ROOT / "manuscript_update_20261130"
V8_AN = V8 / "analysis"
BASE = ROOT / "manuscript_update_20261201"
OUT_AN = BASE / "analysis"
OUT_AN.mkdir(parents=True, exist_ok=True)

DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD_TAB = ROOT / "reanalysis_20261110/tables"
MECH = ROOT / "mechanistic_dissection_20261120"

SEED = 20261117
LN464_ID = "ACH-000676"
EXPECTED_8_PROBLEMATIC = {"U-87 MG", "SF268", "SF-172", "U-118 MG", "SK-MG-1", "LN-319", "LN-443", "GOS-3"}

who = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
models = pd.read_csv(OLD_TAB / "official_DepMap_measured_models.csv", index_col=0)
mmeta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
models["OnboardedMedia"] = models.index.map(mmeta["OnboardedMedia"])
state_join = pd.read_csv(OLD_TAB / "dependency_state_expression_join.csv", index_col=0)
ctrp = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv")
mz_raw = pd.read_csv(MECH / "master_depmap_scores_rawLog2TPM.csv", index_col=0)

la = pd.read_csv(OLD_TAB / "DepMap_screen_library_audit.csv", index_col=0)
screen_lib_map = la["passing_library_membership"].fillna("Unknown")
has_avana = set(la[la["passing_library_membership"].astype(str).str.contains("Avana", na=False)].index)
only_avana = set(la[la["passing_library_membership"].astype(str).eq("Avana")].index)

# Verify exact 8 intra-glioma Cellosaurus problematic lines
flagged_non_ln = set(who[(who["Has_Any_Cellosaurus_Problematic_Flag"] == True) & (who.index != LN464_ID)]["CellLineName"])
assert flagged_non_ln == EXPECTED_8_PROBLEMATIC, f"Mismatch in 8 problematic lines: {flagged_non_ln}"

genes_def = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH"]
genes_selen = ["EEFSEC", "PSTK", "SEPSECS", "SEPHS2", "SECISBP2"]
cr_all = pd.read_csv(
    DEP24 / "CRISPRGeneEffect.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in (genes_def + genes_selen),
    index_col=0,
)
cr_all.columns = [c.split(" (")[0] for c in cr_all.columns]

s2 = pd.read_csv(ROOT / "manuscript_update_20261124/supplement/S2_mechanistic_and_basal_gene_sets_complete.csv")
kegg_genes_raw = [g.strip() for g in s2.set_index("panel_id").loc["Lysosome_KEGG_Broad_Curated", "genes"].split(";") if g.strip()]
kegg_genes_dep = ["GBA" if g == "GBA1" else g for g in kegg_genes_raw]
clear_genes_raw = [g.strip() for g in s2.set_index("panel_id").loc["Lysosome_CLEAR_Broad", "genes"].split(";") if g.strip()]
clear_genes_dep = ["GBA" if g == "GBA1" else g for g in clear_genes_raw]

need_genes = sorted(set(kegg_genes_dep + clear_genes_dep + [
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "AIFM2",
    "LAMP1", "LAMP2", "CTSB", "CTNS", "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"
]))
expr_all = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in need_genes,
    index_col=0,
)
expr_all.columns = [c.split(" (")[0] for c in expr_all.columns]
expr_all = expr_all.loc[:, ~expr_all.columns.duplicated()]
z_pan = (expr_all - expr_all.mean(axis=0)) / expr_all.std(axis=0)  # ddof=1

kegg80 = [g for g in kegg_genes_dep if g in expr_all.columns]
clear28 = [g for g in clear_genes_dep if g in expr_all.columns]
assert len(kegg80) == 80 and len(clear28) == 28


def make_scores(mat):
    sc = pd.DataFrame(index=mat.index)
    sc["Pigmentation_Core5"] = mat[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean(axis=1)
    sc["Melanin_Enzymes3"] = mat[["TYR", "TYRP1", "DCT"]].mean(axis=1)
    sc["MITF_Single"] = mat["MITF"]
    sc["FSP1_AIFM2_Single"] = mat["AIFM2"]
    sc["Lysosome_Core4"] = mat[["LAMP1", "LAMP2", "CTSB", "CTNS"]].mean(axis=1)
    sc["Lysosome_CLEAR_Broad"] = mat[clear28].mean(axis=1)
    sc["Lysosome_KEGG_Full"] = mat[kegg80].mean(axis=1)
    sc["Cys_GSH_Core"] = mat[["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"]].mean(axis=1)
    sc["CTNS_Single"] = mat["CTNS"]
    return sc


cov_raw = make_scores(expr_all)
cov_raw["Pigmentation_Core5_raw"] = cov_raw["Pigmentation_Core5"]
sc_panz = make_scores(z_pan)

g1_ids = set(who[who["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
g2_ids = set(who[who["WHO2021_Group"] == "Group 2: IDH-wt/H3-wt Unconfirmed"].index)
g12_ids = g1_ids | g2_ids
broad71_ids = set(who.index) - {LN464_ID}
clean_ids = set(who[~who["Has_Any_Cellosaurus_Problematic_Flag"]].index)
am_db_ids = {"ACH-000269", "ACH-000863"}  # AM-38, DBTRG-05MG
pxa3_ids = {"ACH-000269", "ACH-000863", "ACH-000200"}  # + NMC-G1
dep_strict_ids = set(who[who["WHO2021_Group_DepMapOnly_Strict"] == "Group 1: Molecular GBM"].index)

COHORTS = {
    "Group1_MolecularGBM": g1_ids,
    "Group12_IDHwt_H3wt": g12_ids,
    "Sens_BroadGlioma_Excl_LN464_n71": broad71_ids,
    "Sens_Group1_CleanNoProblematic": g1_ids & clean_ids,
    "Sens_Group12_CleanNoProblematic": g12_ids & clean_ids,
    "Sens_Broad71_CleanNoProblematic": broad71_ids & clean_ids,
    "Sens_Group1_Excl_AM38_DBTRG": g1_ids - am_db_ids,
    "Sens_Group12_Excl_AM38_DBTRG": g12_ids - am_db_ids,
    "Sens_Group12_Excl_AM38_DBTRG_NMCG1": g12_ids - pxa3_ids,
    "Sens_Group1_DepMapOnlyStrict": dep_strict_ids,
}


def hl_est(a, b):
    return float(np.median(np.asarray(a)[:, None] - np.asarray(b)[None, :]))


def exact_hl_ci_95(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m, n = len(x), len(y)
    diffs = np.sort((x[:, None] - y[None, :]).ravel())
    mn = m * n
    dp = [[0] * (mn + 1) for _ in range(m + 1)]
    dp[0][0] = 1
    for i in range(1, m + n + 1):
        for j in range(min(i, m), 0, -1):
            add = i - j
            row_j = dp[j]
            row_jm1 = dp[j - 1]
            for u in range(mn, add - 1, -1):
                row_j[u] += row_jm1[u - add]
    counts = dp[m]
    total = math.comb(m + n, m)
    alpha_half = 0.025 * total
    cum = 0
    k = 0
    for u_val, c in enumerate(counts):
        if cum + c > alpha_half:
            k = u_val
            break
        cum += c
    cov = 1.0 - 2.0 * cum / total
    return float(diffs[k]), float(diffs[mn - 1 - k]), float(cov)


def diffstats(a, b, rng):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if len(a) == 0 or len(b) == 0:
        return dict(
            n_a=int(len(a)), n_b=int(len(b)), median_a=np.nan, q25_a=np.nan, q75_a=np.nan,
            median_b=np.nan, q25_b=np.nan, q75_b=np.nan, median_diff=np.nan,
            HL=np.nan, HL_boot_CI_low=np.nan, HL_boot_CI_high=np.nan,
            HL_exact_CI_low=np.nan, HL_exact_CI_high=np.nan, HL_exact_coverage=np.nan,
            MW_p=np.nan, rank_biserial=np.nan,
        )
    ab = rng.choice(a, (10000, len(a)))
    bb = rng.choice(b, (10000, len(b)))
    hls = np.empty(10000, dtype=float)
    for s_i in range(0, 10000, 500):
        e_i = s_i + 500
        hls[s_i:e_i] = np.median((ab[s_i:e_i, :, None] - bb[s_i:e_i, None, :]).reshape(500, -1), axis=1)
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    ex_lo, ex_hi, ex_cov = (np.nan, np.nan, np.nan)
    if len(a) * len(b) <= 6000 and len(a) + len(b) <= 95:
        ex_lo, ex_hi, ex_cov = exact_hl_ci_95(a, b)
    return dict(
        n_a=int(len(a)), n_b=int(len(b)),
        median_a=float(np.median(a)), q25_a=float(np.quantile(a, 0.25)), q75_a=float(np.quantile(a, 0.75)),
        median_b=float(np.median(b)), q25_b=float(np.quantile(b, 0.25)), q75_b=float(np.quantile(b, 0.75)),
        median_diff=float(np.median(a) - np.median(b)),
        HL=hl_est(a, b),
        HL_boot_CI_low=float(np.percentile(hls, 2.5)),
        HL_boot_CI_high=float(np.percentile(hls, 97.5)),
        HL_exact_CI_low=ex_lo, HL_exact_CI_high=ex_hi, HL_exact_coverage=ex_cov,
        MW_p=float(p), rank_biserial=float(2 * u / (len(a) * len(b)) - 1),
    )


def bootrho(a, b, rng, n=10000):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    ix = rng.integers(0, len(a), (n, len(a)))
    x = stats.rankdata(a[ix], axis=1)
    y = stats.rankdata(b[ix], axis=1)
    x -= x.mean(axis=1, keepdims=True)
    y -= y.mean(axis=1, keepdims=True)
    rho = (x * y).sum(axis=1) / np.sqrt((x * x).sum(axis=1) * (y * y).sum(axis=1))
    lo, hi = np.nanpercentile(rho, [2.5, 97.5])
    return float(lo), float(hi)


def cluster_ols_glioma_beta(df_sub, y_col, extra_cols, add_lib=False, group_col="PatientID"):
    cols = ["is_glioma"] + extra_cols
    sub = df_sub[[y_col, group_col] + cols + (["ScreenLibrary"] if add_lib else [])].dropna()
    X = sub[cols].copy()
    if add_lib:
        dummies = pd.get_dummies(sub["ScreenLibrary"], drop_first=True, dtype=float)
        X = pd.concat([X, dummies], axis=1)
    X = sm.add_constant(X.astype(float))
    y = sub[y_col].astype(float)
    groups = sub[group_col].astype(str)
    fit_t = sm.OLS(y, X).fit(cov_type="cluster", cov_kwds={"groups": groups}, use_t=True)
    ci = fit_t.conf_int().loc["is_glioma"]
    return dict(
        n=int(len(sub)), n_donors=int(groups.nunique()),
        beta=float(fit_t.params["is_glioma"]), se=float(fit_t.bse["is_glioma"]),
        ci_low=float(ci.iloc[0]), ci_high=float(ci.iloc[1]),
        p_cluster=float(fit_t.pvalues["is_glioma"]),
    )


mel_crispr = models[models["lineage_group"] == "Melanoma"].copy()
mel_rna_crispr = state_join[state_join["lineage_group"] == "Melanoma"].join(models[["PatientID"]])
mel_ctrp = ctrp[ctrp["lineage_group"] == "Melanoma"].copy()
mel_rna_ids = mel_crispr.index.intersection(expr_all.index)

cohort_summary_rows = [
    {
        "cohort": "Melanoma_Reference",
        "role": "Comparator Lineage",
        "union_n_models": int(len(mel_crispr.index.union(mel_ctrp["ModelID"]))),
        "CRISPR_n_models": int(len(mel_crispr)),
        "CRISPR_n_donors": int(mel_crispr["PatientID"].nunique()),
        "Fig1a_V600E_n": int((mel_crispr["BRAF_status"] == "V600E").sum()),
        "Fig1a_OtherBRAF_n": int((mel_crispr["BRAF_status"] == "Other BRAF").sum()),
        "Fig1a_NoCall_n": int((mel_crispr["BRAF_status"] == "No BRAF call").sum()),
        "Fig1a_WithoutV600E_n": int((mel_crispr["BRAF_status"] != "V600E").sum()),
        "RNA_CRISPR_n_models": int(len(mel_rna_crispr)),
        "RNA_CRISPR_n_donors": int(mel_rna_crispr["PatientID"].nunique()),
        "Avana_member_n": int(mel_crispr.index.isin(has_avana).sum()),
        "Avana_only_n": int(mel_crispr.index.isin(only_avana).sum()),
        "CTRP_unique_n_models": int(mel_ctrp["ModelID"].nunique()),
        "CTRP_unique_n_donors": int(mel_ctrp["PatientID"].nunique()),
        "CTRP_ML210_n": int(mel_ctrp["ML210"].notna().sum()),
        "CTRP_RSL3_n": int(mel_ctrp["RSL3"].notna().sum()),
        "CTRP_ML162_n": int(mel_ctrp["ML162"].notna().sum()),
        "CTRP_erastin_n": int(mel_ctrp["erastin"].notna().sum()),
        "SuppFig5a_CRISPR_combined_n": np.nan,
        "SuppFig5a_ML210_combined_n": np.nan,
        "SuppFig5a_RSL3_combined_n": np.nan,
        "SuppFig5a_ML162_combined_n": np.nan,
        "SuppFig5b_GPX4_lt_neg05_n": int((mel_crispr["GPX4"] < -0.5).sum()),
        "SuppFig5b_GPX4_lt_neg05_pct": float(100.0 * (mel_crispr["GPX4"] < -0.5).mean()),
    }
]

fig1a_rows, fig1b_rows, fig1c_rows, fig5c_rows, fig6d_rows = [], [], [], [], []
s5a_rows, s5b_rows, s4b_rows, s5c_rows = [], [], [], []

for cname, gli_set in COHORTS.items():
    assert LN464_ID not in gli_set, f"FATAL: {LN464_ID} (LN-464) found in {cname}!"

    gli_crispr = models[(models["lineage_group"] == "Glioma") & (models.index.isin(gli_set))].copy()
    gli_rna_crispr = state_join[(state_join["lineage_group"] == "Glioma") & (state_join.index.isin(gli_set))].join(models[["PatientID"]])
    gli_ctrp = ctrp[(ctrp["lineage_group"] == "Glioma") & (ctrp["ModelID"].isin(gli_set))].copy()

    role_lbl = (
        "Primary CNS Cohort" if cname == "Group1_MolecularGBM"
        else ("Secondary CNS Cohort (Group 1+2)" if cname == "Group12_IDHwt_H3wt" else "Sensitivity")
    )

    # Compute exact combined OLS counts for S5a
    gpx_base = models[
        (models["lineage_group"] == "Melanoma") | ((models["lineage_group"] == "Glioma") & models.index.isin(gli_set))
    ][["PatientID", "lineage_group", "GPX4"]].join(cov_raw, how="inner").dropna(subset=["GPX4", "Pigmentation_Core5"])
    gpx_base["is_glioma"] = (gpx_base["lineage_group"] == "Glioma").astype(float)
    gpx_base["ScreenLibrary"] = gpx_base.index.map(screen_lib_map).fillna("Unknown")

    ctrp_att_base = ctrp[
        (ctrp["lineage_group"] == "Melanoma") | ((ctrp["lineage_group"] == "Glioma") & ctrp["ModelID"].isin(gli_set))
    ].set_index("ModelID").join(cov_raw, how="inner").rename_axis("ModelID").reset_index()
    ctrp_att_base["is_glioma"] = (ctrp_att_base["lineage_group"] == "Glioma").astype(float)

    cohort_summary_rows.append({
        "cohort": cname,
        "role": role_lbl,
        "union_n_models": int(len(gli_set)),
        "CRISPR_n_models": int(len(gli_crispr)),
        "CRISPR_n_donors": int(gli_crispr["PatientID"].nunique()),
        "Fig1a_V600E_n": int((gli_crispr["BRAF_status"] == "V600E").sum()),
        "Fig1a_OtherBRAF_n": int((gli_crispr["BRAF_status"] == "Other BRAF").sum()),
        "Fig1a_NoCall_n": int((gli_crispr["BRAF_status"] == "No BRAF call").sum()),
        "Fig1a_WithoutV600E_n": int((gli_crispr["BRAF_status"] != "V600E").sum()),
        "RNA_CRISPR_n_models": int(len(gli_rna_crispr)),
        "RNA_CRISPR_n_donors": int(gli_rna_crispr["PatientID"].nunique()),
        "Avana_member_n": int(gli_crispr.index.isin(has_avana).sum()),
        "Avana_only_n": int(gli_crispr.index.isin(only_avana).sum()),
        "CTRP_unique_n_models": int(gli_ctrp["ModelID"].nunique()),
        "CTRP_unique_n_donors": int(gli_ctrp["PatientID"].nunique()),
        "CTRP_ML210_n": int(gli_ctrp["ML210"].notna().sum()),
        "CTRP_RSL3_n": int(gli_ctrp["RSL3"].notna().sum()),
        "CTRP_ML162_n": int(gli_ctrp["ML162"].notna().sum()),
        "CTRP_erastin_n": int(gli_ctrp["erastin"].notna().sum()),
        "SuppFig5a_CRISPR_combined_n": int(len(gpx_base)),
        "SuppFig5a_ML210_combined_n": int(ctrp_att_base.dropna(subset=["ML210", "Pigmentation_Core5"]).shape[0]),
        "SuppFig5a_RSL3_combined_n": int(ctrp_att_base.dropna(subset=["RSL3", "Pigmentation_Core5"]).shape[0]),
        "SuppFig5a_ML162_combined_n": int(ctrp_att_base.dropna(subset=["ML162", "Pigmentation_Core5"]).shape[0]),
        "SuppFig5b_GPX4_lt_neg05_n": int((gli_crispr["GPX4"] < -0.5).sum()),
        "SuppFig5b_GPX4_lt_neg05_pct": float(100.0 * (gli_crispr["GPX4"] < -0.5).mean()),
    })

    rng = np.random.default_rng(SEED)

    # ---- FIG. 1a ----
    for lin, sub_df in [("Melanoma", mel_crispr), ("Glioma", gli_crispr)]:
        for unit in ["model", "patient_median"]:
            b = sub_df.copy()
            if unit == "patient_median":
                b = b.groupby(["PatientID", "BRAF_status"], as_index=False)["GPX4"].median()
            v6 = b[b["BRAF_status"].eq("V600E")]["GPX4"].dropna()
            nv = b[~b["BRAF_status"].eq("V600E")]["GPX4"].dropna()
            st_1a = diffstats(v6, nv, rng)
            if len(v6) >= 2 and len(nv) >= 2:
                sd_p = np.sqrt(((len(v6) - 1) * v6.std(ddof=1) ** 2 + (len(nv) - 1) * nv.std(ddof=1) ** 2) / (len(v6) + len(nv) - 2))
                st_1a["MDE_80pct"] = float((stats.norm.ppf(0.975) + stats.norm.ppf(0.80)) * sd_p * np.sqrt(1.0 / len(v6) + 1.0 / len(nv)))
            else:
                st_1a["MDE_80pct"] = np.nan
            fig1a_rows.append(dict(cohort=cname, lineage=lin, unit=unit, comparison="V600E_vs_without_V600E_call", **st_1a))

    rng_pos = np.random.default_rng(SEED + 99)
    v6_g = gli_crispr[gli_crispr["BRAF_status"].eq("V600E")]["GPX4"].dropna()
    ot_g = gli_crispr[gli_crispr["BRAF_status"].eq("Other BRAF")]["GPX4"].dropna()
    st_pos = diffstats(v6_g, ot_g, rng_pos)
    st_pos["MDE_80pct"] = np.nan
    fig1a_rows.append(dict(cohort=cname, lineage="Glioma", unit="model", comparison="V600E_vs_confirmed_OtherBRAF", **st_pos))

    # ---- FIG. 1b ----
    b_rows_tmp = []
    for g in ["GPX4", "SLC7A11"]:
        a_vals = gli_crispr[g].dropna()
        b_vals = mel_crispr[g].dropna()
        b_rows_tmp.append(dict(cohort=cname, gene=g, unit="model", **diffstats(a_vals, b_vals, rng)))
    b_df_tmp = pd.DataFrame(b_rows_tmp)
    b_df_tmp["BH_q_2_genes"] = multipletests(b_df_tmp["MW_p"], method="fdr_bh")[1]

    rng_dm = np.random.default_rng(SEED + 101)
    comb_cr = pd.concat([gli_crispr.assign(is_glioma=1.0), mel_crispr.assign(is_glioma=0.0)])
    comb_cr["ScreenLibrary"] = comb_cr.index.map(screen_lib_map).fillna("Unknown")

    for _, rr in b_df_tmp.iterrows():
        g = rr["gene"]
        g_dm = gli_crispr.groupby("PatientID")[g].median().dropna()
        m_dm = mel_crispr.groupby("PatientID")[g].median().dropna()
        dm_st = diffstats(g_dm, m_dm, rng_dm)
        ols_lib = cluster_ols_glioma_beta(comb_cr, g, [], add_lib=True)
        av_m = comb_cr[comb_cr.index.isin(has_avana)].dropna(subset=[g])
        av_o = comb_cr[comb_cr.index.isin(only_avana)].dropna(subset=[g])
        _, p_avm = stats.mannwhitneyu(av_m[av_m["is_glioma"] == 1][g], av_m[av_m["is_glioma"] == 0][g])
        _, p_avo = stats.mannwhitneyu(av_o[av_o["is_glioma"] == 1][g], av_o[av_o["is_glioma"] == 0][g])
        # Shared-medium P summary for GPX4
        med_str = []
        if g == "GPX4":
            for med_name, mdf in comb_cr.dropna(subset=["OnboardedMedia", "GPX4"]).groupby("OnboardedMedia"):
                gv = mdf[mdf["is_glioma"] == 1]["GPX4"]
                mv = mdf[mdf["is_glioma"] == 0]["GPX4"]
                if len(gv) >= 4 and len(mv) >= 4:
                    _, mpv = stats.mannwhitneyu(gv, mv, alternative="two-sided")
                    med_str.append(f"{med_name}({len(gv)}v{len(mv)}):P={mpv:.4g}")
        row_out = rr.to_dict()
        row_out.update({
            "donor_n_gli": dm_st["n_a"], "donor_n_mel": dm_st["n_b"],
            "donor_HL": dm_st["HL"], "donor_MW_p": dm_st["MW_p"],
            "lib_adj_OLS_beta": ols_lib["beta"], "lib_adj_OLS_ci_low": ols_lib["ci_low"],
            "lib_adj_OLS_ci_high": ols_lib["ci_high"], "lib_adj_OLS_p": ols_lib["p_cluster"],
            "Avana_member_n_gli": int((av_m["is_glioma"] == 1).sum()),
            "Avana_member_n_mel": int((av_m["is_glioma"] == 0).sum()),
            "Avana_member_MW_p": float(p_avm),
            "Avana_only_n_gli": int((av_o["is_glioma"] == 1).sum()),
            "Avana_only_n_mel": int((av_o["is_glioma"] == 0).sum()),
            "Avana_only_MW_p": float(p_avo),
            "shared_media_p": "; ".join(med_str),
        })
        fig1b_rows.append(row_out)

    # ---- FIG. 5c ----
    s_rows_tmp = []
    for lin, sub_s, feats in [
        ("Melanoma", mel_rna_crispr, ["dediff", "Mel_NCSC", "NRF2_disjoint", "GSH_defense"]),
        ("Glioma", gli_rna_crispr, ["Glioma_AC", "Glioma_MES", "Glioma_OPC", "Glioma_NPC", "NRF2_disjoint", "GSH_defense"]),
    ]:
        for f in feats:
            b = sub_s.dropna(subset=[f, "GPX4"])
            r_val, p_val = stats.spearmanr(b[f], b["GPX4"])
            lo, hi = bootrho(b[f], b["GPX4"], rng)
            bdm = b.groupby("PatientID")[[f, "GPX4"]].median()
            r_dm, p_dm = stats.spearmanr(bdm[f], bdm["GPX4"])
            s_rows_tmp.append(dict(
                cohort=cname, lineage=lin, feature=f, n=int(len(b)), n_donors=int(bdm.shape[0]),
                rho=float(r_val), p=float(p_val), CI_low=lo, CI_high=hi,
                donor_rho=float(r_dm), donor_p=float(p_dm),
            ))
    s_df_tmp = pd.DataFrame(s_rows_tmp)
    s_df_tmp["BH_q_10_tests"] = multipletests(s_df_tmp["p"], method="fdr_bh")[1]
    fig5c_rows.extend(s_df_tmp.to_dict(orient="records"))

    # ---- FIG. 1c ----
    rng_ctrp = np.random.default_rng(SEED + 202)
    c_rows_tmp = []
    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        a_v = gli_ctrp[drug].dropna()
        b_v = mel_ctrp[drug].dropna()
        st = diffstats(a_v, b_v, rng_ctrp)
        adm = gli_ctrp.dropna(subset=[drug]).groupby("PatientID")[drug].median()
        bdm = mel_ctrp.dropna(subset=[drug]).groupby("PatientID")[drug].median()
        st_dm = diffstats(adm, bdm, rng_ctrp)
        row_c = dict(cohort=cname, drug=drug, **st)
        row_c.update({
            "donor_n_gli": st_dm["n_a"], "donor_n_mel": st_dm["n_b"],
            "donor_HL": st_dm["HL"], "donor_MW_p": st_dm["MW_p"],
        })
        c_rows_tmp.append(row_c)
    c_df_tmp = pd.DataFrame(c_rows_tmp)
    c_df_tmp["BH_q_4_drugs"] = multipletests(c_df_tmp["MW_p"], method="fdr_bh")[1]
    fig1c_rows.extend(c_df_tmp.to_dict(orient="records"))

    # ---- FIG. 6d ----
    rng_6d = np.random.default_rng(SEED + 303)
    gli_gpx_rna = mz_raw[(mz_raw["lineage_group"] == "Glioma") & (mz_raw.index.isin(gli_set))]["GPX4_Chronos"].dropna()
    mel_m = mz_raw[mz_raw["lineage_group"] == "Melanoma"].dropna(subset=["GPX4_Chronos", "Melanin_Core5"])
    mel_lo_gpx = mel_m[mel_m["Melanin_Core5"] < 5.0]["GPX4_Chronos"]
    mel_hi_gpx = mel_m[mel_m["Melanin_Core5"] >= 5.0]["GPX4_Chronos"]
    fig6d_rows.append(dict(cohort=cname, endpoint="GPX4_Chronos", comparison="LowPigmentMel_lt5_vs_Glioma", **diffstats(mel_lo_gpx, gli_gpx_rna, rng_6d)))
    fig6d_rows.append(dict(cohort=cname, endpoint="GPX4_Chronos", comparison="HighPigmentMel_ge5_vs_Glioma", **diffstats(mel_hi_gpx, gli_gpx_rna, rng_6d)))

    ctrp_pig = ctrp.set_index("ModelID").join(cov_raw[["Pigmentation_Core5_raw"]], how="inner").rename_axis("ModelID").reset_index()
    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        g_d = ctrp_pig[(ctrp_pig["lineage_group"] == "Glioma") & (ctrp_pig["ModelID"].isin(gli_set))][drug].dropna()
        m_d = ctrp_pig[ctrp_pig["lineage_group"] == "Melanoma"].dropna(subset=[drug, "Pigmentation_Core5_raw"])
        m_lo = m_d[m_d["Pigmentation_Core5_raw"] < 5.0][drug]
        m_hi = m_d[m_d["Pigmentation_Core5_raw"] >= 5.0][drug]
        fig6d_rows.append(dict(cohort=cname, endpoint=drug, comparison="LowPigmentMel_lt5_vs_Glioma", **diffstats(m_lo, g_d, rng_6d)))
        fig6d_rows.append(dict(cohort=cname, endpoint=drug, comparison="HighPigmentMel_ge5_vs_Glioma", **diffstats(m_hi, g_d, rng_6d)))

    # ---- SUPP. FIG. S5a ----
    att_adjustments = [
        ("Unadjusted", []),
        ("Pigmentation_Core5", ["Pigmentation_Core5"]),
        ("Melanin_Enzymes3", ["Melanin_Enzymes3"]),
        ("MITF_Single", ["MITF_Single"]),
        ("FSP1_AIFM2_Single", ["FSP1_AIFM2_Single"]),
        ("Pigmentation_Core5 + FSP1_AIFM2_Single", ["Pigmentation_Core5", "FSP1_AIFM2_Single"]),
        ("Lysosome_Core4", ["Lysosome_Core4"]),
        ("Lysosome_KEGG_Full", ["Lysosome_KEGG_Full"]),
        ("Cys_GSH_Core", ["Cys_GSH_Core"]),
    ]
    for sub_lbl, sub_df, use_lib in [
        ("all_lib_adj", gpx_base, True),
        ("Avana_member", gpx_base[gpx_base.index.isin(has_avana)], False),
        ("Avana_only_literal", gpx_base[gpx_base.index.isin(only_avana)], False),
    ]:
        unadj = cluster_ols_glioma_beta(sub_df, "GPX4", [], add_lib=use_lib)
        b0 = unadj["beta"]
        for adj_name, extra_covs in att_adjustments:
            res = cluster_ols_glioma_beta(sub_df, "GPX4", extra_covs, add_lib=use_lib)
            att_pct = 100.0 * (1.0 - res["beta"] / b0)
            s5a_rows.append(dict(cohort=cname, endpoint="GPX4_Chronos", subset=sub_lbl, adjustment=adj_name, **res, attenuation_pct=float(att_pct)))

    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        sub_d = ctrp_att_base.dropna(subset=[drug, "Pigmentation_Core5"]).copy()
        unadj_d = cluster_ols_glioma_beta(sub_d, drug, [], add_lib=False)
        b0_d = unadj_d["beta"]
        for adj_name, extra_covs in att_adjustments:
            res_d = cluster_ols_glioma_beta(sub_d, drug, extra_covs, add_lib=False)
            att_pct_d = 100.0 * (1.0 - res_d["beta"] / b0_d)
            s5a_rows.append(dict(cohort=cname, endpoint=drug, subset="full_CTRP", adjustment=adj_name, **res_d, attenuation_pct=float(att_pct_d)))

    # ---- SUPP. FIG. S5b ----
    for g in genes_def:
        gv = cr_all.loc[gli_crispr.index, g].dropna()
        mv = cr_all.loc[mel_crispr.index, g].dropna()
        _, pv = stats.mannwhitneyu(gv, mv, alternative="two-sided")
        s5b_rows.append({
            "cohort": cname, "gene": g, "n_gli": int(len(gv)), "n_mel": int(len(mv)),
            "med_gli": float(np.median(gv)), "q25_gli": float(np.quantile(gv, 0.25)), "q75_gli": float(np.quantile(gv, 0.75)),
            "med_mel": float(np.median(mv)), "q25_mel": float(np.quantile(mv, 0.25)), "q75_mel": float(np.quantile(mv, 0.75)),
            "gli_lt_neg05_n": int((gv < -0.5).sum()), "gli_lt_neg05_pct": float(100.0 * (gv < -0.5).mean()),
            "mel_lt_neg05_n": int((mv < -0.5).sum()), "mel_lt_neg05_pct": float(100.0 * (mv < -0.5).mean()),
            "HL_gli_minus_mel": hl_est(gv, mv), "MW_p": float(pv),
        })

    # ---- SUPP. FIG. 4b & SUPP. FIG. 5c ----
    g_rna_ids = gli_crispr.index.intersection(expr_all.index)
    for feat in ["Pigmentation_Core5", "Melanin_Enzymes3", "Lysosome_Core4", "CTNS_Single"]:
        gv = cov_raw.loc[g_rna_ids, feat]
        mv = cov_raw.loc[mel_rna_ids, feat]
        _, pv = stats.mannwhitneyu(gv, mv, alternative="two-sided")
        s4b_rows.append({
            "cohort": cname, "feature": feat, "n_gli": int(len(gv)), "n_mel": int(len(mv)),
            "med_gli": float(gv.median()), "med_mel": float(mv.median()), "MW_p": float(pv),
        })

    for scale_lbl, sc_mat in [("pan_Z", sc_panz), ("raw_log2", cov_raw)]:
        g_cr = gli_crispr[["GPX4"]].join(sc_mat, how="inner").dropna(subset=["GPX4"])
        g_ct = gli_ctrp.set_index("ModelID").join(sc_mat, how="inner")
        for feat in ["FSP1_AIFM2_Single", "Pigmentation_Core5", "Lysosome_Core4", "Lysosome_CLEAR_Broad", "Lysosome_KEGG_Full", "CTNS_Single"]:
            r_v, p_v = stats.spearmanr(g_cr[feat], g_cr["GPX4"])
            s5c_rows.append({"scale": scale_lbl, "cohort": cname, "endpoint": "GPX4_Chronos", "feature": feat, "n": int(len(g_cr)), "rho": float(r_v), "p": float(p_v)})
            for drug in ["ML210", "RSL3", "ML162", "erastin"]:
                sub_d = g_ct[[feat, drug]].dropna()
                rd, pd_v = stats.spearmanr(sub_d[feat], sub_d[drug])
                s5c_rows.append({"scale": scale_lbl, "cohort": cname, "endpoint": drug, "feature": feat, "n": int(len(sub_d)), "rho": float(rd), "p": float(pd_v)})

# Save cohort tables
pd.DataFrame(cohort_summary_rows).to_csv(OUT_AN / "00_final_model_counts_master.csv", index=False)
pd.DataFrame(fig1a_rows).to_csv(OUT_AN / "01_Fig1a_within_lineage_BRAF_recomputed.csv", index=False)
pd.DataFrame(fig1b_rows).to_csv(OUT_AN / "02_Fig1b_between_lineage_CRISPR_recomputed.csv", index=False)
pd.DataFrame(fig1c_rows).to_csv(OUT_AN / "03_Fig1c_between_lineage_CTRPv2_recomputed.csv", index=False)
pd.DataFrame(fig5c_rows).to_csv(OUT_AN / "04_Fig5c_basal_state_correlations_recomputed.csv", index=False)
pd.DataFrame(fig6d_rows).to_csv(OUT_AN / "05_Fig6d_pigmentation_strata_vs_glioma_recomputed.csv", index=False)
pd.DataFrame(s5a_rows).to_csv(OUT_AN / "06_SuppFig5a_attenuation_recomputed.csv", index=False)
pd.DataFrame(s5b_rows).to_csv(OUT_AN / "07_SuppFig5b_five_defense_genes_recomputed.csv", index=False)
pd.DataFrame(s4b_rows).to_csv(OUT_AN / "08_SuppFig4b_DepMap_medians_recomputed.csv", index=False)
pd.DataFrame(s5c_rows).to_csv(OUT_AN / "09_SuppFig5c_glioma_correlations_recomputed.csv", index=False)

# ---- PAN-CANCER EXCLUDING LN-464 (ACH-000676) ----
cr_pan = cr_all.drop(LN464_ID, errors="ignore").join(mmeta[["OncotreeLineage"]], how="inner")
cr_pan["library"] = cr_pan.index.map(screen_lib_map).fillna("Unknown")
cr_gpx = cr_pan.dropna(subset=["GPX4"])
assert LN464_ID not in cr_gpx.index and len(cr_gpx) == 1177

pc_rank = cr_gpx.groupby("OncotreeLineage")["GPX4"].agg(["count", "median", "mean"]).reset_index()
pc_ge10 = pc_rank[pc_rank["count"] >= 10].sort_values("median").reset_index(drop=True)
pc_ge10["rank"] = np.arange(1, len(pc_ge10) + 1)
pc_ge10.to_csv(OUT_AN / "10a_pancancer_Oncotree_rank_excl_LN464.csv", index=False)

aif_rank = cr_pan.dropna(subset=["AIFM2"]).groupby("OncotreeLineage")["AIFM2"].agg(["count", "median"]).reset_index()
aif_ge10 = aif_rank[aif_rank["count"] >= 10].sort_values("median").reset_index(drop=True)
aif_ge10["rank"] = np.arange(1, len(aif_ge10) + 1)

# Selenoprotein co-essentiality (Oncotree-centered & Oncotree+library residualized) excl LN-464
cr_res_df = cr_all.drop(LN464_ID, errors="ignore").join(mmeta[["OncotreeLineage"]], how="inner")
cr_res_df["OncotreeLineage"] = cr_res_df["OncotreeLineage"].fillna("Unknown")
cr_res_df["library"] = cr_res_df.index.map(screen_lib_map).fillna("Unknown")
resid_map = {g: smf.ols(f"{g} ~ C(OncotreeLineage) + C(library)", data=cr_res_df).fit().resid for g in (["GPX4"] + genes_selen)}

co_rows = []
for g in genes_selen:
    sub = cr_pan[["GPX4", g, "OncotreeLineage"]].dropna()
    xc = sub["GPX4"] - sub.groupby("OncotreeLineage")["GPX4"].transform("mean")
    yc = sub[g] - sub.groupby("OncotreeLineage")[g].transform("mean")
    r_cent, p_cent = stats.pearsonr(xc, yc)
    rr = pd.concat([resid_map[g].rename("x"), resid_map["GPX4"].rename("y")], axis=1).dropna()
    r_lib, p_lib = stats.pearsonr(rr["x"], rr["y"])
    co_rows.append({
        "gene": g, "n": int(len(sub)), "lineage_centered_r": float(r_cent), "p_centered": float(p_cent),
        "Oncotree_plus_library_residual_r": float(r_lib), "p_residual": float(p_lib),
    })
co_df = pd.DataFrame(co_rows).sort_values("lineage_centered_r", ascending=False).reset_index(drop=True)
co_df.to_csv(OUT_AN / "10b_selenoprotein_coessentiality_excl_LN464.csv", index=False)

# Non-skin pan-cancer & pan-cancer AIFM2 vs GPX4 excl LN-464
pan_ex = cr_gpx[["GPX4", "OncotreeLineage"]].join(
    pd.DataFrame({
        "kegg_panz": sc_panz["Lysosome_KEGG_Full"],
        "kegg_raw": cov_raw["Lysosome_KEGG_Full"],
        "lyso4_panz": sc_panz["Lysosome_Core4"],
        "ctns_panz": sc_panz["CTNS_Single"],
        "aifm2_expr": expr_all["AIFM2"],
    }), how="inner"
).dropna()
assert LN464_ID not in pan_ex.index
ns_ex = pan_ex[pan_ex["OncotreeLineage"] != "Skin"].copy()

r_kz, p_kz = stats.spearmanr(ns_ex["kegg_panz"], ns_ex["GPX4"])
r_kr, p_kr = stats.spearmanr(ns_ex["kegg_raw"], ns_ex["GPX4"])
r_l4, p_l4 = stats.spearmanr(ns_ex["lyso4_panz"] - ns_ex.groupby("OncotreeLineage")["lyso4_panz"].transform("mean"),
                             ns_ex["GPX4"] - ns_ex.groupby("OncotreeLineage")["GPX4"].transform("mean"))
r_ct, p_ct = stats.spearmanr(ns_ex["ctns_panz"] - ns_ex.groupby("OncotreeLineage")["ctns_panz"].transform("mean"),
                             ns_ex["GPX4"] - ns_ex.groupby("OncotreeLineage")["GPX4"].transform("mean"))
r_aif_pan, p_aif_pan = stats.spearmanr(pan_ex["aifm2_expr"], pan_ex["GPX4"])

pancancer_sum = {
    "LN464_excluded": True,
    "total_measured_GPX4_models": int(len(cr_gpx)),
    "categories_total": int(len(pc_rank)),
    "models_in_categories_ge10": int(pc_ge10["count"].sum()),
    "categories_ge10": int(len(pc_ge10)),
    "CNS_Brain_n": int(pc_ge10.set_index("OncotreeLineage").loc["CNS/Brain", "count"]),
    "CNS_Brain_median_GPX4": float(pc_ge10.set_index("OncotreeLineage").loc["CNS/Brain", "median"]),
    "CNS_Brain_rank_GPX4": int(pc_ge10.set_index("OncotreeLineage").loc["CNS/Brain", "rank"]),
    "Skin_n": int(pc_ge10.set_index("OncotreeLineage").loc["Skin", "count"]),
    "Skin_median_GPX4": float(pc_ge10.set_index("OncotreeLineage").loc["Skin", "median"]),
    "Skin_rank_GPX4": int(pc_ge10.set_index("OncotreeLineage").loc["Skin", "rank"]),
    "AIFM2_CNS_Brain_rank": int(aif_ge10.set_index("OncotreeLineage").loc["CNS/Brain", "rank"]),
    "AIFM2_Skin_rank": int(aif_ge10.set_index("OncotreeLineage").loc["Skin", "rank"]),
    "coessentiality_n": int(co_df["n"].iloc[0]),
    "coessentiality_resid_min_r": float(co_df["Oncotree_plus_library_residual_r"].min()),
    "coessentiality_resid_max_r": float(co_df["Oncotree_plus_library_residual_r"].max()),
    "nonskin_pancancer_n": int(len(ns_ex)),
    "nonskin_kegg_panz_rho": float(r_kz), "nonskin_kegg_panz_p": float(p_kz),
    "nonskin_kegg_raw_rho": float(r_kr), "nonskin_kegg_raw_p": float(p_kr),
    "nonskin_lyso4_centered_rho": float(r_l4), "nonskin_ctns_centered_rho": float(r_ct),
    "pancancer_AIFM2_mRNA_n": int(len(pan_ex)),
    "pancancer_AIFM2_mRNA_rho": float(r_aif_pan), "pancancer_AIFM2_mRNA_p": float(p_aif_pan),
}
(OUT_AN / "10_pancancer_excl_LN464_summary.json").write_text(json.dumps(pancancer_sum, indent=2), encoding="utf-8")

# ---- Verify < 1e-12 match on Group1 & Group12 against v8 analysis CSVs ----
for fn, num_cols in [
    ("01_Fig1a_within_lineage_BRAF_recomputed.csv", ["median_a", "median_b", "HL", "MW_p"]),
    ("02_Fig1b_between_lineage_CRISPR_recomputed.csv", ["median_a", "median_b", "HL", "MW_p", "lib_adj_OLS_beta"]),
    ("03_Fig1c_between_lineage_CTRPv2_recomputed.csv", ["median_a", "median_b", "HL", "MW_p", "BH_q_4_drugs"]),
    ("04_Fig5c_basal_state_correlations_recomputed.csv", ["rho", "p"]),
    ("05_Fig6d_pigmentation_strata_vs_glioma_recomputed.csv", ["median_a", "median_b", "MW_p"]),
    ("06_SuppFig5a_attenuation_recomputed.csv", ["beta", "ci_low", "ci_high", "attenuation_pct"]),
]:
    v8_df = pd.read_csv(V8_AN / fn).query("cohort in ['Group1_MolecularGBM', 'Group12_IDHwt_H3wt']").reset_index(drop=True)
    v9_df = pd.read_csv(OUT_AN / fn).query("cohort in ['Group1_MolecularGBM', 'Group12_IDHwt_H3wt']").reset_index(drop=True)
    for col in num_cols:
        assert np.allclose(v8_df[col].fillna(0).to_numpy(), v9_df[col].fillna(0).to_numpy(), atol=1e-12), f"Mismatch in {fn}:{col}!"
print("[VERIFIED] Group1_MolecularGBM and Group12_IDHwt_H3wt match v8 (<1e-12) across all tables!")

print("\n=== MASTER MODEL COUNTS TABLE ===")
print(pd.DataFrame(cohort_summary_rows)[
    ["cohort", "union_n_models", "CRISPR_n_models", "CRISPR_n_donors", "Fig1a_V600E_n", "Fig1a_OtherBRAF_n", "Fig1a_NoCall_n", "RNA_CRISPR_n_models", "CTRP_unique_n_models", "CTRP_ML210_n", "CTRP_RSL3_n", "CTRP_ML162_n", "CTRP_erastin_n"]
].to_string(index=False))
print("\n=== PAN-CANCER EXCL LN-464 ===")
print(json.dumps(pancancer_sum, indent=2))
print(co_df.to_string(index=False))
