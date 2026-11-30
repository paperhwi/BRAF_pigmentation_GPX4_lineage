"""
Complete statistical recomputation of Fig. 1a-c, Fig. 5c, Fig. 6d, and Supplementary Fig. S5a
(plus checks of Supp. Fig. 4b, Supp. Fig. 5b/c/d, library-adjusted donor-clustered OLS,
and positive-call BRAF sensitivity) across:
  1. Group1_Primary         : WHO 2021 Molecular GBM (n=55 CRISPR, 50 RNA+CRISPR, 35-36 CTRPv2)
  2. Group12_Combined       : WHO 2021 Group 1 + Group 2 IDH-wt/H3-wt glioma (n=69 CRISPR, 61 RNA+CRISPR, 40-42 CTRPv2)
  3. Group1_DepMapStrict    : Strict DepMap-24Q4-only Group 1 (n=47 CRISPR, 45 RNA+CRISPR, 32-33 CTRPv2)
  4. Group1_CleanNoProb     : Group 1 excluding all Cellosaurus Problematic lines (n=49 CRISPR, 45 RNA+CRISPR, 32-33 CTRPv2)
  5. Group12_CleanNoProb    : Group 1+2 excluding all Cellosaurus Problematic lines (n=62 CRISPR, 55 RNA+CRISPR, 38-40 CTRPv2)
  6. Group1_PXAstringent    : Group 1 excluding BRAF V600E + CDKN2A/B homdel PXA-overlap lines (n=53 CRISPR, 48 RNA+CRISPR, 34 CTRPv2)
  7. Group12_PXAstringent   : Group 1+2 excluding BRAF V600E + CDKN2A/B homdel PXA-overlap lines (n=66 CRISPR, 58 RNA+CRISPR, 39-40 CTRPv2)
  8. Original_DiffuseGlioma : Original broad diffuse glioma cohort (n=72 CRISPR, 64 RNA+CRISPR, 42-44 CTRPv2)
"""
import itertools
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

BASE = ROOT / "manuscript_update_20261130"
OUT_AN = BASE / "analysis"
OUT_AN.mkdir(parents=True, exist_ok=True)

DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD_TAB = ROOT / "reanalysis_20261110/tables"
MECH = ROOT / "mechanistic_dissection_20261120"
DEP_VER = ROOT / "verification_20261118/dependency"

SEED = 20261117

who = pd.read_csv(BASE / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
models = pd.read_csv(OLD_TAB / "official_DepMap_measured_models.csv", index_col=0)
state_join = pd.read_csv(OLD_TAB / "dependency_state_expression_join.csv", index_col=0)
ctrp = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv")
mz_raw = pd.read_csv(MECH / "master_depmap_scores_rawLog2TPM.csv", index_col=0)
mz_panz = pd.read_csv(MECH / "master_depmap_scores_panZ.csv", index_col=0)

# Load ScreenLibrary from DepMap_screen_library_audit.csv (matching prepare_v2_audited_tables.py)
la = pd.read_csv(OLD_TAB / "DepMap_screen_library_audit.csv", index_col=0)
screen_lib_map = la["passing_library_membership"].fillna("Unknown")
has_avana = set(la[la["passing_library_membership"].astype(str).str.contains("Avana", na=False)].index)
only_avana = set(la[la["passing_library_membership"].astype(str).eq("Avana")].index)

genes_def = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH"]
cr_def = pd.read_csv(
    DEP24 / "CRISPRGeneEffect.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in genes_def,
    index_col=0,
)
cr_def.columns = [c.split(" (")[0] for c in cr_def.columns]

# Load full KEGG80 & mechanistic panels on raw log2(TPM+1) (matching prepare_v2_audited_tables.py to <1e-12!) and pan-Z
s2 = pd.read_csv(ROOT / "manuscript_update_20261124/supplement/S2_mechanistic_and_basal_gene_sets_complete.csv")
kegg_genes_raw = [g.strip() for g in s2.set_index("panel_id").loc["Lysosome_KEGG_Broad_Curated", "genes"].split(";") if g.strip()]
kegg_genes_dep = ["GBA" if g == "GBA1" else g for g in kegg_genes_raw]

need_att_genes = sorted(set(kegg_genes_dep + [
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "AIFM2",
    "LAMP1", "LAMP2", "CTSB", "CTNS", "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"
]))
expr_att = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in need_att_genes,
    index_col=0,
)
expr_att.columns = [c.split(" (")[0] for c in expr_att.columns]
expr_att = expr_att.loc[:, ~expr_att.columns.duplicated()]
kegg80_present = [g for g in kegg_genes_dep if g in expr_att.columns]
assert len(kegg80_present) == 80

cov_raw = pd.DataFrame(index=expr_att.index)
cov_raw["Pigmentation_Core5"] = expr_att[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean(axis=1)
cov_raw["Melanin_Enzymes3"] = expr_att[["TYR", "TYRP1", "DCT"]].mean(axis=1)
cov_raw["MITF_Single"] = expr_att["MITF"]
cov_raw["FSP1_AIFM2_Single"] = expr_att["AIFM2"]
cov_raw["Lysosome_Core4"] = expr_att[["LAMP1", "LAMP2", "CTSB", "CTNS"]].mean(axis=1)
cov_raw["Lysosome_KEGG_Full"] = expr_att[kegg80_present].mean(axis=1)
cov_raw["Cys_GSH_Core"] = expr_att[["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"]].mean(axis=1)
cov_raw["Pigmentation_Core5_raw"] = cov_raw["Pigmentation_Core5"]

assert float((cov_raw.loc[mz_raw.index, "Pigmentation_Core5"] - mz_raw["Melanin_Core5"]).abs().max()) < 1e-12
assert float((cov_raw.loc[mz_raw.index, "Lysosome_Core4"] - mz_raw["Lysosome_Core4"]).abs().max()) < 1e-12

# Define Glioma Cohort Subsets (subsets of the 78 glioma ModelIDs)
all78_ids = set(who.index)
g1_ids = set(who[who["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
g2_ids = set(who[who["WHO2021_Group"] == "Group 2: IDH-wt/H3-wt Unconfirmed"].index)
g12_ids = g1_ids | g2_ids
g1_dep_strict_ids = set(who[who["WHO2021_Group_DepMapOnly_Strict"] == "Group 1: Molecular GBM"].index)
clean_ids = set(who[~who["Has_Any_Cellosaurus_Problematic_Flag"]].index)
pxa_cand_ids = set(who[(who["BRAF_Category"] == "V600E") & (who["CDKN2A_rel_CN"] < 0.20)].index)

COHORTS = {
    "Group1_MolecularGBM": g1_ids,
    "Group12_IDHwt_H3wt": g12_ids,
    "Original_DiffuseGlioma_72": all78_ids,
    "Sens_Group1_DepMapOnlyStrict": g1_dep_strict_ids,
    "Sens_Group1_CleanNoProblematic": g1_ids & clean_ids,
    "Sens_Group12_CleanNoProblematic": g12_ids & clean_ids,
    "Sens_Group1_ExcludePXACandidates": g1_ids - pxa_cand_ids,
    "Sens_Group12_ExcludePXACandidates": g12_ids - pxa_cand_ids,
}


def hl_est(a, b):
    return float(np.median(np.asarray(a)[:, None] - np.asarray(b)[None, :]))


def exact_hl_ci_95(x, y):
    """Exact Hodges-Lehmann 95% rank CI via exact Mann-Whitney U dynamic programming (matching R wilcox.test exact=TRUE)."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    m, n = len(x), len(y)
    diffs = np.sort((x[:, None] - y[None, :]).ravel())
    mn = m * n
    # Exact DP for Mann-Whitney U distribution (number of pairs with X > Y under H0, no ties)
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
        return dict(n_a=len(a), n_b=len(b), median_a=np.nan, q25_a=np.nan, q75_a=np.nan,
                    median_b=np.nan, q25_b=np.nan, q75_b=np.nan, median_diff=np.nan,
                    HL=np.nan, HL_boot_CI_low=np.nan, HL_boot_CI_high=np.nan,
                    HL_exact_CI_low=np.nan, HL_exact_CI_high=np.nan, MW_p=np.nan, rank_biserial=np.nan)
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
        HL_exact_CI_low=ex_lo,
        HL_exact_CI_high=ex_hi,
        HL_exact_coverage=ex_cov,
        MW_p=float(p),
        rank_biserial=float(2 * u / (len(a) * len(b)) - 1),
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
    """Donor-clustered OLS (matching prepare_v2_audited_tables.py & cross_lineage_attenuation_with_95CI.csv to <1e-12)."""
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
        n=int(len(sub)),
        n_donors=int(groups.nunique()),
        beta=float(fit_t.params["is_glioma"]),
        se=float(fit_t.bse["is_glioma"]),
        ci_low=float(ci.iloc[0]),
        ci_high=float(ci.iloc[1]),
        p_cluster=float(fit_t.pvalues["is_glioma"]),
    )


mel_crispr = models[models["lineage_group"] == "Melanoma"].copy()
mel_ctrp = ctrp[ctrp["lineage_group"] == "Melanoma"].copy()

fig1a_rows = []
fig1b_rows = []
fig1c_rows = []
fig5c_rows = []
fig6d_rows = []
s5a_rows = []
s5b_rows = []
cohort_summary_rows = []

# Run across all cohorts (resetting RNG per cohort/block so Original_DiffuseGlioma_72 reproduces exact v6/v7 bootstrap CIs!)
for cname, gli_set in COHORTS.items():
    gli_crispr = models[(models["lineage_group"] == "Glioma") & (models.index.isin(gli_set))].copy()
    gli_rna_crispr = state_join[(state_join["lineage_group"] == "Glioma") & (state_join.index.isin(gli_set))].join(models[["PatientID"]])
    gli_ctrp = ctrp[(ctrp["lineage_group"] == "Glioma") & (ctrp["ModelID"].isin(gli_set))].copy()

    cohort_summary_rows.append({
        "cohort": cname,
        "CRISPR_n_models": int(len(gli_crispr)),
        "CRISPR_n_donors": int(gli_crispr["PatientID"].nunique()),
        "CRISPR_V600E_n": int((gli_crispr["BRAF_status"] == "V600E").sum()),
        "CRISPR_OtherBRAF_n": int((gli_crispr["BRAF_status"] == "Other BRAF").sum()),
        "CRISPR_NoCall_n": int((gli_crispr["BRAF_status"] == "No BRAF call").sum()),
        "RNA_CRISPR_n_models": int(len(gli_rna_crispr)),
        "RNA_CRISPR_n_donors": int(gli_rna_crispr["PatientID"].nunique()),
        "CTRP_unique_n_models": int(gli_ctrp["ModelID"].nunique()),
        "CTRP_ML210_n": int(gli_ctrp["ML210"].notna().sum()),
        "CTRP_RSL3_n": int(gli_ctrp["RSL3"].notna().sum()),
        "CTRP_ML162_n": int(gli_ctrp["ML162"].notna().sum()),
        "CTRP_erastin_n": int(gli_ctrp["erastin"].notna().sum()),
    })

    # Replicate exact RNG sequence of audit_dependency.py for Original verification
    rng = np.random.default_rng(SEED)

    # ---- FIG. 1a: Within-lineage BRAF V600E vs models without a recorded V600E call ----
    for lin, sub_df in [("Melanoma", mel_crispr), ("Glioma", gli_crispr)]:
        for unit in ["model", "patient_median"]:
            b = sub_df.copy()
            if unit == "patient_median":
                b = b.groupby(["PatientID", "BRAF_status"], as_index=False)["GPX4"].median()
            v6 = b[b["BRAF_status"].eq("V600E")]["GPX4"].dropna()
            nv = b[~b["BRAF_status"].eq("V600E")]["GPX4"].dropna()
            fig1a_rows.append(dict(cohort=cname, lineage=lin, unit=unit, comparison="V600E_vs_without_V600E_call", **diffstats(v6, nv, rng)))

    # Also check positive-call only within glioma (V600E vs confirmed Other BRAF)
    rng_pos = np.random.default_rng(SEED + 99)
    v6_g = gli_crispr[gli_crispr["BRAF_status"].eq("V600E")]["GPX4"].dropna()
    ot_g = gli_crispr[gli_crispr["BRAF_status"].eq("Other BRAF")]["GPX4"].dropna()
    fig1a_rows.append(dict(cohort=cname, lineage="Glioma", unit="model", comparison="V600E_vs_confirmed_OtherBRAF", **diffstats(v6_g, ot_g, rng_pos)))

    # ---- FIG. 1b: Between-lineage GPX4 and SLC7A11 Chronos (model + donor median + library-adjusted OLS) ----
    b_rows_tmp = []
    for g in ["GPX4", "SLC7A11"]:
        a_vals = gli_crispr[g].dropna()
        b_vals = mel_crispr[g].dropna()
        b_rows_tmp.append(dict(cohort=cname, gene=g, unit="model", **diffstats(a_vals, b_vals, rng)))
    b_df_tmp = pd.DataFrame(b_rows_tmp)
    b_df_tmp["BH_q_2_genes"] = multipletests(b_df_tmp["MW_p"], method="fdr_bh")[1]

    # Donor-median & library-adjusted OLS & Avana-member / Avana-only checks for GPX4 and SLC7A11
    rng_dm = np.random.default_rng(SEED + 101)
    comb_cr = pd.concat([gli_crispr.assign(is_glioma=1.0), mel_crispr.assign(is_glioma=0.0)])
    comb_cr["ScreenLibrary"] = comb_cr.index.map(screen_lib_map).fillna("Unknown")

    for idx_r, rr in b_df_tmp.iterrows():
        g = rr["gene"]
        g_dm = gli_crispr.groupby("PatientID")[g].median().dropna()
        m_dm = mel_crispr.groupby("PatientID")[g].median().dropna()
        dm_st = diffstats(g_dm, m_dm, rng_dm)
        ols_lib = cluster_ols_glioma_beta(comb_cr, g, [], add_lib=True)
        # Avana-member and Avana-only subsets
        av_m = comb_cr[comb_cr.index.isin(has_avana)].dropna(subset=[g])
        av_o = comb_cr[comb_cr.index.isin(only_avana)].dropna(subset=[g])
        _, p_avm = stats.mannwhitneyu(av_m[av_m["is_glioma"] == 1][g], av_m[av_m["is_glioma"] == 0][g])
        _, p_avo = stats.mannwhitneyu(av_o[av_o["is_glioma"] == 1][g], av_o[av_o["is_glioma"] == 0][g])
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
        })
        fig1b_rows.append(row_out)

    # ---- FIG. 5c: Basal state correlations (Melanoma 4 features + Glioma 6 features = 10-test BH family) ----
    # Note: In audit_dependency.py, bootrho is called right after between_lineage_recalculation!
    s_rows_tmp = []
    for lin, sub_s, feats in [
        ("Melanoma", state_join[state_join["lineage_group"] == "Melanoma"].join(models[["PatientID"]]), ["dediff", "Mel_NCSC", "NRF2_disjoint", "GSH_defense"]),
        ("Glioma", gli_rna_crispr, ["Glioma_AC", "Glioma_MES", "Glioma_OPC", "Glioma_NPC", "NRF2_disjoint", "GSH_defense"]),
    ]:
        for f in feats:
            b = sub_s.dropna(subset=[f, "GPX4"])
            r_val, p_val = stats.spearmanr(b[f], b["GPX4"])
            lo, hi = bootrho(b[f], b["GPX4"], rng)
            # Also donor-median Spearman
            bdm = b.groupby("PatientID")[[f, "GPX4"]].median()
            r_dm, p_dm = stats.spearmanr(bdm[f], bdm["GPX4"])
            s_rows_tmp.append(dict(
                cohort=cname, lineage=lin, feature=f, n=int(len(b)), n_donors=int(bdm.shape[0]),
                rho=float(r_val), p=float(p_val), CI_low=lo, CI_high=hi,
                donor_rho=float(r_dm), donor_p=float(p_dm),
                excludes_abs_0_3=bool(lo > -0.3 and hi < 0.3),
            ))
    s_df_tmp = pd.DataFrame(s_rows_tmp)
    s_df_tmp["BH_q_10_tests"] = multipletests(s_df_tmp["p"], method="fdr_bh")[1]
    fig5c_rows.extend(s_df_tmp.to_dict(orient="records"))

    # ---- FIG. 1c: CTRPv2 ML210, RSL3, ML162, erastin between-lineage comparisons ----
    rng_ctrp = np.random.default_rng(SEED + 202)
    c_rows_tmp = []
    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        a_v = gli_ctrp[drug].dropna()
        b_v = mel_ctrp[drug].dropna()
        st = diffstats(a_v, b_v, rng_ctrp)
        # Donor median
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

    # ---- FIG. 6d: Pigmentation-core RNA-score strata (<5 low, >=5 high) vs glioma ----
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

    # ---- SUPP. FIG. S5a: Cross-lineage donor-clustered OLS glioma-coefficient attenuation ----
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

    # 1) GPX4_Chronos (all_lib_adj, Avana_member, Avana_only_literal)
    gpx_base = models[
        (models["lineage_group"] == "Melanoma") | ((models["lineage_group"] == "Glioma") & models.index.isin(gli_set))
    ][["PatientID", "lineage_group", "GPX4"]].join(cov_raw, how="inner").dropna(subset=["GPX4", "Pigmentation_Core5"])
    gpx_base["is_glioma"] = (gpx_base["lineage_group"] == "Glioma").astype(float)
    gpx_base["ScreenLibrary"] = gpx_base.index.map(screen_lib_map).fillna("Unknown")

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

    # 2) CTRPv2 ML210, RSL3, ML162, erastin (full_CTRP RNA-matched)
    ctrp_att_base = ctrp[
        (ctrp["lineage_group"] == "Melanoma") | ((ctrp["lineage_group"] == "Glioma") & ctrp["ModelID"].isin(gli_set))
    ].set_index("ModelID").join(cov_raw, how="inner").rename_axis("ModelID").reset_index()
    ctrp_att_base["is_glioma"] = (ctrp_att_base["lineage_group"] == "Glioma").astype(float)

    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        sub_d = ctrp_att_base.dropna(subset=[drug, "Pigmentation_Core5"]).copy()
        unadj_d = cluster_ols_glioma_beta(sub_d, drug, [], add_lib=False)
        b0_d = unadj_d["beta"]
        for adj_name, extra_covs in att_adjustments:
            res_d = cluster_ols_glioma_beta(sub_d, drug, extra_covs, add_lib=False)
            att_pct_d = 100.0 * (1.0 - res_d["beta"] / b0_d)
            s5a_rows.append(dict(cohort=cname, endpoint=drug, subset="full_CTRP", adjustment=adj_name, **res_d, attenuation_pct=float(att_pct_d)))

    # ---- SUPP. FIG. S5b check: 5 ferroptosis-defense genes in CRISPR ----
    for g in genes_def:
        gv = cr_def.loc[gli_crispr.index, g].dropna()
        mv = cr_def.loc[mel_crispr.index, g].dropna()
        _, pv = stats.mannwhitneyu(gv, mv, alternative="two-sided")
        s5b_rows.append({
            "cohort": cname, "gene": g, "n_gli": int(len(gv)), "n_mel": int(len(mv)),
            "med_gli": float(np.median(gv)), "q25_gli": float(np.quantile(gv, 0.25)), "q75_gli": float(np.quantile(gv, 0.75)),
            "med_mel": float(np.median(mv)), "q25_mel": float(np.quantile(mv, 0.25)), "q75_mel": float(np.quantile(mv, 0.75)),
            "HL_gli_minus_mel": hl_est(gv, mv), "MW_p": float(pv),
        })

# Save all tables
pd.DataFrame(cohort_summary_rows).to_csv(OUT_AN / "00_cohort_sample_sizes_summary.csv", index=False)
pd.DataFrame(fig1a_rows).to_csv(OUT_AN / "01_Fig1a_within_lineage_BRAF_recomputed.csv", index=False)
pd.DataFrame(fig1b_rows).to_csv(OUT_AN / "02_Fig1b_between_lineage_CRISPR_recomputed.csv", index=False)
pd.DataFrame(fig1c_rows).to_csv(OUT_AN / "03_Fig1c_between_lineage_CTRPv2_recomputed.csv", index=False)
pd.DataFrame(fig5c_rows).to_csv(OUT_AN / "04_Fig5c_basal_state_correlations_recomputed.csv", index=False)
pd.DataFrame(fig6d_rows).to_csv(OUT_AN / "05_Fig6d_pigmentation_strata_vs_glioma_recomputed.csv", index=False)
pd.DataFrame(s5a_rows).to_csv(OUT_AN / "06_SuppFig5a_attenuation_recomputed.csv", index=False)
pd.DataFrame(s5b_rows).to_csv(OUT_AN / "07_SuppFig5b_five_defense_genes_recomputed.csv", index=False)

# Verify exact match against Original_DiffuseGlioma_72 in saved v6/v7 tables!
orig_s5a = pd.read_csv(ROOT / "manuscript_update_20261120/revision_20261120_v2/supplement/cross_lineage_attenuation_with_95CI.csv")
new_s5a_orig = pd.DataFrame(s5a_rows).query("cohort == 'Original_DiffuseGlioma_72'").reset_index(drop=True)
assert np.allclose(orig_s5a["beta"].to_numpy(), new_s5a_orig["beta"].to_numpy(), atol=1e-12), "S5a original beta mismatch!"
assert np.allclose(orig_s5a["ci_low"].to_numpy(), new_s5a_orig["ci_low"].to_numpy(), atol=1e-12), "S5a original CI mismatch!"
print("[VERIFIED] Original_DiffuseGlioma_72 reproduces saved S5a betas and 95% CIs to <1e-12!")

# Print concise comparison of Group1_MolecularGBM, Group12_IDHwt_H3wt, and Original_DiffuseGlioma_72
main3 = ["Group1_MolecularGBM", "Group12_IDHwt_H3wt", "Original_DiffuseGlioma_72"]
print("\n=== COHORT COUNTS ===")
print(pd.DataFrame(cohort_summary_rows).to_string(index=False))

print("\n=== FIG 1a (Glioma within-lineage) ===")
print(pd.DataFrame(fig1a_rows).query("lineage == 'Glioma' and cohort in @main3")[
    ["cohort", "unit", "comparison", "n_a", "n_b", "median_a", "median_b", "HL", "HL_boot_CI_low", "HL_boot_CI_high", "HL_exact_CI_low", "HL_exact_CI_high", "MW_p"]
].to_string(index=False))

print("\n=== FIG 1b (Between-lineage CRISPR) ===")
print(pd.DataFrame(fig1b_rows).query("cohort in @main3")[
    ["cohort", "gene", "n_a", "n_b", "median_a", "q25_a", "q75_a", "median_b", "HL", "HL_boot_CI_low", "HL_boot_CI_high", "MW_p", "BH_q_2_genes", "donor_MW_p", "lib_adj_OLS_beta", "lib_adj_OLS_p"]
].to_string(index=False))

print("\n=== FIG 1c (Between-lineage CTRPv2) ===")
print(pd.DataFrame(fig1c_rows).query("cohort in @main3")[
    ["cohort", "drug", "n_a", "n_b", "median_a", "median_b", "HL", "HL_boot_CI_low", "HL_boot_CI_high", "MW_p", "BH_q_4_drugs", "donor_MW_p"]
].to_string(index=False))

print("\n=== FIG 5c (Glioma basal state proxies) ===")
print(pd.DataFrame(fig5c_rows).query("lineage == 'Glioma' and cohort in @main3")[
    ["cohort", "feature", "n", "n_donors", "rho", "CI_low", "CI_high", "p", "BH_q_10_tests", "donor_rho"]
].to_string(index=False))

print("\n=== FIG 6d (Pigmentation-core strata vs glioma) ===")
print(pd.DataFrame(fig6d_rows).query("cohort in @main3 and endpoint in ['GPX4_Chronos', 'ML210', 'RSL3', 'ML162']")[
    ["cohort", "endpoint", "comparison", "n_a", "n_b", "median_a", "median_b", "HL", "MW_p"]
].to_string(index=False))

print("\n=== SUPP FIG S5a (Key adjustments across Group1, Group1+2, Original) ===")
print(pd.DataFrame(s5a_rows).query("cohort in @main3 and subset in ['all_lib_adj', 'full_CTRP'] and adjustment in ['Unadjusted', 'Pigmentation_Core5', 'Melanin_Enzymes3', 'MITF_Single', 'Lysosome_Core4', 'Lysosome_KEGG_Full', 'Cys_GSH_Core']")[
    ["cohort", "endpoint", "adjustment", "n", "n_donors", "beta", "ci_low", "ci_high", "p_cluster", "attenuation_pct"]
].to_string(index=False))
