"""
Step 1 (Complement 2026-12-03):
1. DepMap 24Q4 CRISPR (n = 1,177 excl. LN-464) & CTRPv2 pan-cancer BRAF V600E vs Lineage variance decomposition.
2. Within-BRAF-V600E (n = 74 in CRISPR across 11 lineages) & within-lineage V600E vs non-V600E contrasts.
3. Complete DepMap 24Q4 CNS/Brain BRAF V600E portal census (all 5 non-contaminants) + treatment HGAG baseline table.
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
import statsmodels.formula.api as smf

COMP = ROOT / "manuscript_update_20261203_complement"
AN_OUT = COMP / "analysis"
AN_OUT.mkdir(parents=True, exist_ok=True)

DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD = ROOT / "reanalysis_20261110/tables"
MECH = ROOT / "mechanistic_dissection_20261120"
V8 = ROOT / "manuscript_update_20261130"
LN464_ID = "ACH-000676"


def hodges_lehmann(a, b):
    diffs = a[:, None] - b[None, :]
    return float(np.median(diffs))


# ------------------------------------------------------------------------------
# 1. DepMap 24Q4 Pan-cancer GPX4 CRISPR (n = 1,177 excl. LN-464)
# ------------------------------------------------------------------------------
mmeta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
la = pd.read_csv(OLD / "DepMap_screen_library_audit.csv", index_col=0)
mmeta["library"] = mmeta.index.map(la["passing_library_membership"]).fillna("Unknown")

maf = pd.read_csv(
    DEP24 / "OmicsSomaticMutationsMAFProfile.maf",
    sep="\t",
    usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Protein_Change"],
    low_memory=False,
)
prof = pd.read_csv(DEP24 / "OmicsDefaultModelProfiles.csv")
p2m = dict(zip(prof["ProfileID"], prof["ModelID"]))
maf["ModelID"] = maf["Tumor_Sample_Barcode"].map(p2m)
v600e_ids = set(maf[(maf.Hugo_Symbol == "BRAF") & (maf.Protein_Change == "p.V600E")]["ModelID"].dropna())

cr = pd.read_csv(
    DEP24 / "CRISPRGeneEffect.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in ["GPX4", "AIFM2", "SLC7A11"],
    index_col=0,
)
cr.columns = [c.split(" (")[0] for c in cr.columns]

df_cr = mmeta.join(cr, how="inner")
df_cr = df_cr[df_cr["GPX4"].notna() & (df_cr.index != LN464_ID)].copy()
df_cr["is_V600E"] = df_cr.index.isin(v600e_ids)
df_cr["PatientID_clean"] = df_cr["PatientID"].fillna(df_cr.index.to_series())
assert len(df_cr) == 1177, f"Expected 1177, got {len(df_cr)}"

m_v600 = smf.ols("GPX4 ~ C(is_V600E)", data=df_cr).fit()
m_lin = smf.ols("GPX4 ~ C(OncotreeLineage)", data=df_cr).fit()
m_both = smf.ols("GPX4 ~ C(OncotreeLineage) + C(is_V600E)", data=df_cr).fit()
m_lin_lib = smf.ols("GPX4 ~ C(OncotreeLineage) + C(library)", data=df_cr).fit()
m_both_lib = smf.ols("GPX4 ~ C(OncotreeLineage) + C(library) + C(is_V600E)", data=df_cr).fit()
m_both_cl = smf.ols("GPX4 ~ C(OncotreeLineage) + C(library) + C(is_V600E)", data=df_cr).fit(
    cov_type="cluster", cov_kwds={"groups": df_cr["PatientID_clean"]}
)

v_sub = df_cr[df_cr["is_V600E"]].copy()
m_v_lin = smf.ols("GPX4 ~ C(OncotreeLineage)", data=v_sub).fit()
kw_groups = [g["GPX4"].to_numpy() for _, g in v_sub.groupby("OncotreeLineage") if len(g) >= 2]
kw_stat, kw_p = stats.kruskal(*kw_groups)

# Combine CNS/Brain + Thyroid vs Skin + Bowel among V600E models (explanatory check)
depmap_r2_rows = [
    {"dataset": "DepMap_24Q4_GPX4_CRISPR", "n": len(df_cr), "n_V600E": int(df_cr["is_V600E"].sum()),
     "model": "BRAF_V600E_only", "R2": m_v600.rsquared, "adj_R2": m_v600.rsquared_adj,
     "delta_R2_vs_Lineage": np.nan, "p_BRAF_V600E": float(m_v600.pvalues["C(is_V600E)[T.True]"]),
     "f_pvalue": float(m_v600.f_pvalue)},
    {"dataset": "DepMap_24Q4_GPX4_CRISPR", "n": len(df_cr), "n_V600E": int(df_cr["is_V600E"].sum()),
     "model": "Lineage_only", "R2": m_lin.rsquared, "adj_R2": m_lin.rsquared_adj,
     "delta_R2_vs_Lineage": 0.0, "p_BRAF_V600E": np.nan, "f_pvalue": float(m_lin.f_pvalue)},
    {"dataset": "DepMap_24Q4_GPX4_CRISPR", "n": len(df_cr), "n_V600E": int(df_cr["is_V600E"].sum()),
     "model": "Lineage_plus_BRAF_V600E", "R2": m_both.rsquared, "adj_R2": m_both.rsquared_adj,
     "delta_R2_vs_Lineage": m_both.rsquared - m_lin.rsquared,
     "p_BRAF_V600E": float(m_both.pvalues["C(is_V600E)[T.True]"]), "f_pvalue": float(m_both.f_pvalue)},
    {"dataset": "DepMap_24Q4_GPX4_CRISPR", "n": len(df_cr), "n_V600E": int(df_cr["is_V600E"].sum()),
     "model": "Lineage_plus_library", "R2": m_lin_lib.rsquared, "adj_R2": m_lin_lib.rsquared_adj,
     "delta_R2_vs_Lineage": 0.0, "p_BRAF_V600E": np.nan, "f_pvalue": float(m_lin_lib.f_pvalue)},
    {"dataset": "DepMap_24Q4_GPX4_CRISPR", "n": len(df_cr), "n_V600E": int(df_cr["is_V600E"].sum()),
     "model": "Lineage_plus_library_plus_BRAF_V600E_donorClustered", "R2": m_both_lib.rsquared,
     "adj_R2": m_both_lib.rsquared_adj, "delta_R2_vs_Lineage": m_both_lib.rsquared - m_lin_lib.rsquared,
     "p_BRAF_V600E": float(m_both_cl.pvalues["C(is_V600E)[T.True]"]), "f_pvalue": float(m_both_lib.f_pvalue)},
    {"dataset": "DepMap_24Q4_GPX4_CRISPR_V600E_only", "n": len(v_sub), "n_V600E": len(v_sub),
     "model": "Lineage_among_V600E_only", "R2": m_v_lin.rsquared, "adj_R2": m_v_lin.rsquared_adj,
     "delta_R2_vs_Lineage": np.nan, "p_BRAF_V600E": float(kw_p), "f_pvalue": float(m_v_lin.f_pvalue)},
]

# Within-V600E per-lineage summary + Within-lineage V600E vs non-V600E tests
within_lin_rows = []
for lin, grp in df_cr.groupby("OncotreeLineage"):
    va = grp[grp["is_V600E"]]["GPX4"].to_numpy()
    vb = grp[~grp["is_V600E"]]["GPX4"].to_numpy()
    if len(va) == 0:
        continue
    mw_p = float(stats.mannwhitneyu(va, vb).pvalue) if (len(va) >= 3 and len(vb) >= 3) else np.nan
    hl = hodges_lehmann(va, vb) if len(vb) > 0 else np.nan
    within_lin_rows.append({
        "dataset": "DepMap_24Q4_GPX4_CRISPR",
        "OncotreeLineage": lin,
        "n_V600E": len(va),
        "V600E_median": float(np.median(va)),
        "V600E_q25": float(np.quantile(va, 0.25)),
        "V600E_q75": float(np.quantile(va, 0.75)),
        "n_nonV600E": len(vb),
        "nonV600E_median": float(np.median(vb)) if len(vb) > 0 else np.nan,
        "HL_V600E_minus_nonV600E": hl,
        "MW_p_V600E_vs_nonV600E": mw_p,
        "note": "n<3 not tested" if len(va) < 3 else "tested",
    })

# Key cross-lineage V600E pairwise contrasts (all with n>=3):
# Thyroid (n=5) vs Skin (n=45) and Bowel (n=11); CNS/Brain (n=3) vs Skin (45) and Bowel (11)
v600e_pairwise = []
for lin_a, lin_b in [("CNS/Brain", "Skin"), ("CNS/Brain", "Bowel"), ("Thyroid", "Skin"), ("Thyroid", "Bowel"), ("Skin", "Bowel")]:
    a = v_sub[v_sub["OncotreeLineage"] == lin_a]["GPX4"].to_numpy()
    b = v_sub[v_sub["OncotreeLineage"] == lin_b]["GPX4"].to_numpy()
    v600e_pairwise.append({
        "dataset": "DepMap_24Q4_GPX4_CRISPR_V600E_only",
        "lineage_A": lin_a, "n_A": len(a), "med_A": float(np.median(a)),
        "lineage_B": lin_b, "n_B": len(b), "med_B": float(np.median(b)),
        "HL_A_minus_B": hodges_lehmann(a, b),
        "MW_p": float(stats.mannwhitneyu(a, b).pvalue),
    })

# ------------------------------------------------------------------------------
# 2. CTRPv2 Pan-cancer (ML210, RSL3, ML162, erastin; excl. LN-464)
# ------------------------------------------------------------------------------
ctrp = pd.read_csv(OLD / "CTRP_corrected_model_join.csv")
ctrp["OncotreeLineage"] = ctrp["ModelID"].map(mmeta["OncotreeLineage"])
ctrp = ctrp[(ctrp["ModelID"] != LN464_ID) & ctrp["OncotreeLineage"].notna()].copy()
ctrp["is_V600E"] = ctrp["ModelID"].isin(v600e_ids)
ctrp["PatientID_clean"] = ctrp["PatientID"].fillna(ctrp["ModelID"])

# Parity check against v10 Cohort counts (Melanoma ML210=43, RSL3=45, ML162=44; G1=35/36/36)
who = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
g1_ids = set(who[who["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
assert int(ctrp.loc[ctrp["lineage_group"] == "Melanoma", "ML210"].notna().sum()) == 43
assert int(ctrp.loc[ctrp["ModelID"].isin(g1_ids), "ML210"].notna().sum()) == 35

ctrp_r2_rows, ctrp_lin_rows = [], []
for drug in ["ML210", "RSL3", "ML162", "erastin"]:
    sub = ctrp[ctrp[drug].notna()].copy()
    mv = smf.ols(f"{drug} ~ C(is_V600E)", data=sub).fit()
    ml = smf.ols(f"{drug} ~ C(OncotreeLineage)", data=sub).fit()
    mb = smf.ols(f"{drug} ~ C(OncotreeLineage) + C(is_V600E)", data=sub).fit()
    mb_cl = smf.ols(f"{drug} ~ C(OncotreeLineage) + C(is_V600E)", data=sub).fit(
        cov_type="cluster", cov_kwds={"groups": sub["PatientID_clean"]}
    )
    vs = sub[sub["is_V600E"]].copy()
    mvl = smf.ols(f"{drug} ~ C(OncotreeLineage)", data=vs).fit()
    ctrp_r2_rows.extend([
        {"drug": drug, "n": len(sub), "n_V600E": len(vs), "model": "BRAF_V600E_only",
         "R2": mv.rsquared, "adj_R2": mv.rsquared_adj, "delta_R2": np.nan, "p_V600E": float(mv.pvalues["C(is_V600E)[T.True]"])},
        {"drug": drug, "n": len(sub), "n_V600E": len(vs), "model": "Lineage_only",
         "R2": ml.rsquared, "adj_R2": ml.rsquared_adj, "delta_R2": 0.0, "p_V600E": np.nan},
        {"drug": drug, "n": len(sub), "n_V600E": len(vs), "model": "Lineage_plus_BRAF_V600E_donorClustered",
         "R2": mb.rsquared, "adj_R2": mb.rsquared_adj, "delta_R2": mb.rsquared - ml.rsquared,
         "p_V600E": float(mb_cl.pvalues["C(is_V600E)[T.True]"])},
        {"drug": drug, "n": len(vs), "n_V600E": len(vs), "model": "Lineage_among_V600E_only",
         "R2": mvl.rsquared, "adj_R2": mvl.rsquared_adj, "delta_R2": np.nan, "p_V600E": float(mvl.f_pvalue)},
    ])
    for lin, grp in sub.groupby("OncotreeLineage"):
        va = grp[grp["is_V600E"]][drug].to_numpy()
        vb = grp[~grp["is_V600E"]][drug].to_numpy()
        if len(va) == 0:
            continue
        ctrp_lin_rows.append({
            "drug": drug, "OncotreeLineage": lin,
            "n_V600E": len(va), "V600E_median_AUC": float(np.median(va)),
            "n_nonV600E": len(vb), "nonV600E_median_AUC": float(np.median(vb)) if len(vb) > 0 else np.nan,
            "MW_p_V600E_vs_nonV600E": float(stats.mannwhitneyu(va, vb).pvalue) if (len(va) >= 3 and len(vb) >= 3) else np.nan,
            "note": "n<3 not tested" if len(va) < 3 else "tested",
        })

# ------------------------------------------------------------------------------
# 3. Complete Human BRAF V600E Glioma Baseline Census (DepMap + Treatment)
# ------------------------------------------------------------------------------
genes_ex = ["TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "AXL", "LAMP1", "LAMP2", "CTSB", "CTNS",
            "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR", "AIFM2", "GPX4"]
expr = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in genes_ex,
    index_col=0,
)
expr.columns = [c.split(" (")[0] for c in expr.columns]
expr = expr.loc[:, ~expr.columns.duplicated()]

cns_v600e_ids = ["ACH-000863", "ACH-000269", "ACH-000200", "ACH-000126", "ACH-000283"]
census_rows = []
for mid in cns_v600e_ids:
    who_grp = who.loc[mid, "WHO2021_Group"] if mid in who.index else "Not_in_DiffuseGlioma78 (Other CNS/Brain)"
    row = {
        "ModelID": mid,
        "CellLineName": mmeta.loc[mid, "CellLineName"],
        "OncotreeSubtype": mmeta.loc[mid, "OncotreeSubtype"],
        "Age": mmeta.loc[mid, "Age"],
        "WHO2021_Group": who_grp,
        "GPX4_Chronos": float(cr.loc[mid, "GPX4"]) if mid in cr.index else np.nan,
        "AIFM2_Chronos": float(cr.loc[mid, "AIFM2"]) if mid in cr.index else np.nan,
        "RSL3_AUC": float(ctrp.set_index("ModelID").loc[mid, "RSL3"]) if mid in ctrp["ModelID"].values else np.nan,
        "ML210_AUC": float(ctrp.set_index("ModelID").loc[mid, "ML210"]) if mid in ctrp["ModelID"].values else np.nan,
    }
    if mid in expr.index:
        er = expr.loc[mid]
        row.update({
            "Pigmentation_Core5_log2": float(er[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean()),
            "Melanin_Enzymes3_log2": float(er[["TYR", "TYRP1", "DCT"]].mean()),
            "TYR_log2": float(er["TYR"]),
            "Lysosome_Core4_log2": float(er[["LAMP1", "LAMP2", "CTSB", "CTNS"]].mean()),
            "CTNS_log2": float(er["CTNS"]),
            "Cys_GSH_Core6_log2": float(er[["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"]].mean()),
            "AIFM2_log2": float(er["AIFM2"]),
            "GPX4_log2": float(er["GPX4"]),
            "MITF_log2": float(er["MITF"]),
            "AXL_log2": float(er["AXL"]),
        })
    census_rows.append(row)

# Add comparator cohort medians (Mol GBM non-V600E n=48 RNA / 53 KO, Melanoma n=65 RNA / 66 KO, Melanoma V600E n=44 RNA / 45 KO)
mz_raw = pd.read_csv(MECH / "master_depmap_scores_rawLog2TPM.csv", index_col=0)
models_all = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
for label, m_cr, m_ex in [
    ("Comparator: Mol. GBM non-V600E", models_all.index.isin(g1_ids - {"ACH-000269", "ACH-000863"}),
     expr.index.isin(g1_ids - {"ACH-000269", "ACH-000863"})),
    ("Comparator: Melanoma BRAF V600E", (models_all["lineage_group"] == "Melanoma") & (models_all["BRAF_status"] == "V600E"),
     expr.index.isin(models_all[(models_all["lineage_group"] == "Melanoma") & (models_all["BRAF_status"] == "V600E")].index)),
    ("Comparator: Melanoma Low-Pigment (<5)", (models_all.index.isin(mz_raw[(mz_raw.lineage_group == "Melanoma") & (mz_raw.Melanin_Core5 < 5)].index)),
     expr.index.isin(mz_raw[(mz_raw.lineage_group == "Melanoma") & (mz_raw.Melanin_Core5 < 5)].index)),
]:
    cr_s = df_cr[df_cr.index.isin(models_all[m_cr].index)]
    ex_s = expr[m_ex]
    ct_s = ctrp[ctrp["ModelID"].isin(models_all[m_cr].index)]
    census_rows.append({
        "ModelID": f"COHORT (n={len(ex_s)} RNA / {len(cr_s)} KO)",
        "CellLineName": label,
        "OncotreeSubtype": "Comparator median",
        "Age": np.nan,
        "WHO2021_Group": label,
        "GPX4_Chronos": float(cr_s["GPX4"].median()),
        "AIFM2_Chronos": float(cr_s["AIFM2"].median()),
        "RSL3_AUC": float(ct_s["RSL3"].median()),
        "ML210_AUC": float(ct_s["ML210"].median()),
        "Pigmentation_Core5_log2": float(ex_s[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean(axis=1).median()),
        "Melanin_Enzymes3_log2": float(ex_s[["TYR", "TYRP1", "DCT"]].mean(axis=1).median()),
        "TYR_log2": float(ex_s["TYR"].median()),
        "Lysosome_Core4_log2": float(ex_s[["LAMP1", "LAMP2", "CTSB", "CTNS"]].mean(axis=1).median()),
        "CTNS_log2": float(ex_s["CTNS"].median()),
        "Cys_GSH_Core6_log2": float(ex_s[["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"]].mean(axis=1).median()),
        "AIFM2_log2": float(ex_s["AIFM2"].median()),
        "GPX4_log2": float(ex_s["GPX4"].median()),
        "MITF_log2": float(ex_s["MITF"].median()),
        "AXL_log2": float(ex_s["AXL"].median()),
    })

# Treatment cohorts baseline (BT-40, STN-49, SU-aGBM5 & 6 melanoma V600E lines, study-native pre_log2p1)
t13 = pd.read_csv(MECH / "13_persister_and_glioma_panel_trajectories.csv")
t13_prim = t13[
    ((t13["lineage"] == "Melanoma") & (t13["condition"] == "DTP"))
    | ((t13["lineage"] == "Glioma") & (t13["condition"].isin(["on_drug_5d", "BRAFi_MEKi_48h"])))
].copy()
tx_base = t13_prim[t13_prim["panel"].isin([
    "Melanin_Core5", "Melanin_Enzymes3", "Lysosome_Core4", "CTNS_Single", "Cys_GSH_Core", "AIFM2_Single", "GPX4_Single", "MITF_Single"
])].pivot_table(index=["lineage", "model", "source_unit"], columns="panel", values="pre_log2p1").reset_index()

pd.DataFrame(depmap_r2_rows).to_csv(AN_OUT / "01a_DepMap_pancancer_BRAF_vs_Lineage_R2.csv", index=False)
pd.DataFrame(within_lin_rows).to_csv(AN_OUT / "01b_DepMap_within_lineage_BRAF_V600E.csv", index=False)
pd.DataFrame(v600e_pairwise).to_csv(AN_OUT / "01c_DepMap_within_V600E_lineage_pairwise.csv", index=False)
pd.DataFrame(ctrp_r2_rows).to_csv(AN_OUT / "01d_CTRPv2_pancancer_BRAF_vs_Lineage_R2.csv", index=False)
pd.DataFrame(ctrp_lin_rows).to_csv(AN_OUT / "01e_CTRPv2_within_lineage_BRAF_V600E.csv", index=False)
pd.DataFrame(census_rows).to_csv(AN_OUT / "01f_Human_BRAF_V600E_Glioma_DepMap_Census.csv", index=False)
tx_base.to_csv(AN_OUT / "01g_Treatment_BRAF_V600E_Native_Baseline.csv", index=False)

print("=== 01a DepMap Pan-cancer GPX4 R^2 ===")
print(pd.DataFrame(depmap_r2_rows)[["model", "n", "R2", "adj_R2", "delta_R2_vs_Lineage", "p_BRAF_V600E", "f_pvalue"]].to_string(index=False))
print("\n=== 01b DepMap Within-Lineage V600E vs Non-V600E ===")
print(pd.DataFrame(within_lin_rows).sort_values("n_V600E", ascending=False).to_string(index=False))
print("\n=== 01c DepMap Within-V600E Pairwise Lineages ===")
print(pd.DataFrame(v600e_pairwise).to_string(index=False))
print("\n=== 01d CTRPv2 Pan-cancer R^2 (key rows) ===")
print(pd.DataFrame(ctrp_r2_rows).to_string(index=False))
print("\n=== 01f ALL 5 DepMap CNS/Brain BRAF V600E vs Comparators ===")
print(pd.DataFrame(census_rows)[["ModelID", "CellLineName", "GPX4_Chronos", "RSL3_AUC", "Pigmentation_Core5_log2", "TYR_log2", "Lysosome_Core4_log2", "AIFM2_log2"]].to_string(index=False))
