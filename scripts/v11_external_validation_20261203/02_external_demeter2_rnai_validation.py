"""
Step 2 (Complement 2026-12-03):
External orthogonal perturbation validation on DepMap DEMETER2 Combined RNAi
(Figshare 9170975; Achilles + Project DRIVE + Marcotte), applying 100% identical
WHO 2021 CNS5 3-group classification, permanent LN-464 exclusion, donor-median
deduplication, fixed gene panels, and n<3 non-testing rules.
"""
from pathlib import Path
import sys
import urllib.request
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

DATA_EXT = ROOT / "reanalysis_20261110/data/external_validation_20261203/demeter2_rnai"
DATA_EXT.mkdir(parents=True, exist_ok=True)

DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD = ROOT / "reanalysis_20261110/tables"
MECH = ROOT / "mechanistic_dissection_20261120"
V8 = ROOT / "manuscript_update_20261130"
LN464_ID = "ACH-000676"
SEED = 20261203

# 1. Download DEMETER2 files if absent
HDRS = {"User-Agent": "python-requests/2.31.0"}
URLS = {
    "sample_info.csv": "https://ndownloader.figshare.com/files/16718897",
    "gene_effect.csv": "https://ndownloader.figshare.com/files/16718888",
}
for fn, url in URLS.items():
    dest = DATA_EXT / fn
    if not dest.exists() or dest.stat().st_size < 1000:
        print(f"Downloading {fn} from {url} ...")
        req = urllib.request.Request(url, headers=HDRS)
        with urllib.request.urlopen(req, timeout=180) as r, open(dest, "wb") as out:
            while True:
                blk = r.read(1024 * 1024)
                if not blk:
                    break
                out.write(blk)
        print(f"  [OK] Downloaded {fn} ({dest.stat().st_size / 1e6:.1f} MB)")

si = pd.read_csv(DATA_EXT / "sample_info.csv", index_col=0)
ccle_to_ach = dict(zip(si["CCLE_ID"].astype(str), si.index.astype(str)))

genes_need = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH", "EEFSEC", "PSTK", "SEPSECS", "SEPHS2", "SECISBP2"]
rnai = pd.read_csv(
    DATA_EXT / "gene_effect.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in genes_need,
    index_col=0,
)
rnai.columns = [c.split(" (")[0] for c in rnai.columns]
rnai = rnai.loc[:, ~rnai.columns.duplicated()]

# Normalize index to DepMap ModelID (ACH-XXXXXX)
new_idx = []
for idx in rnai.index.astype(str):
    if idx.startswith("ACH-"):
        new_idx.append(idx)
    elif idx in ccle_to_ach:
        new_idx.append(ccle_to_ach[idx])
    else:
        new_idx.append(idx)
rnai.index = new_idx
rnai.index.name = "ModelID"
rnai = rnai[rnai.index.str.startswith("ACH-")]
rnai = rnai.groupby(level=0).mean()  # safe no-op if unique
rnai = rnai[rnai.index != LN464_ID].copy()  # global LN-464 exclusion
print(f"Loaded DEMETER2 RNAi matrix: {rnai.shape[0]} mapped DepMap models (excl. LN-464), cols={list(rnai.columns)}")

# Metadata & WHO 2021 cohorts (exact v10 parity)
mmeta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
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

who = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
prob8_names = {"U-87 MG", "SF268", "SF-172", "U-118 MG", "SK-MG-1", "LN-319", "LN-443", "GOS-3"}
prob8_ids = set(who[who["CellLineName"].isin(prob8_names)].index)
am_db_ids = {"ACH-000269", "ACH-000863"}

# Official Melanoma comparator (all Melanoma models in Model.csv + CRISPR cohort matching manuscript)
models_off = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
mel_off_ids = set(models_off[models_off["lineage_group"] == "Melanoma"].index)
# Also include all Skin Melanoma models in Model.csv for completeness check
mel_skin_ids = set(mmeta[mmeta["OncotreePrimaryDisease"] == "Melanoma"].index)
mel_ids = mel_off_ids | (mel_skin_ids & set(rnai.index))

g1_ids = set(who[who["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
g12_ids = set(who[who["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])].index)
broad_ids = set(who.index) - {LN464_ID}

cohorts = {
    "Group1_MolecularGBM": g1_ids,
    "Group12_IDHwt_H3wt": g12_ids,
    "Sens_BroadGlioma_Excl_LN464": broad_ids,
    "Sens_Group1_CleanNoProblematic": g1_ids - prob8_ids,
    "Sens_Group12_CleanNoProblematic": g12_ids - prob8_ids,
    "Sens_Group1_Excl_AM38_DBTRG": g1_ids - am_db_ids,
    "Sens_Group12_Excl_AM38_DBTRG": g12_ids - am_db_ids,
}


def hl_and_boot_ci(a, b, n_boot=10000, seed=SEED):
    rng = np.random.default_rng(seed)
    hl = float(np.median(a[:, None] - b[None, :]))
    boots = np.empty(n_boot, dtype=float)
    na, nb = len(a), len(b)
    for k in range(n_boot):
        ba = a[rng.integers(0, na, na)]
        bb = b[rng.integers(0, nb, nb)]
        boots[k] = np.median(ba) - np.median(bb)
    # Note: bootstrap CI for HL/median shift
    hl_boots = np.empty(n_boot, dtype=float)
    for k in range(n_boot):
        ba = a[rng.integers(0, na, na)]
        bb = b[rng.integers(0, nb, nb)]
        hl_boots[k] = np.median(ba[:, None] - bb[None, :])
    return hl, float(np.quantile(hl_boots, 0.025)), float(np.quantile(hl_boots, 0.975))


# ------------------------------------------------------------------------------
# A. Between-lineage GPX4 & defense genes (Molecular GBM vs Melanoma)
# ------------------------------------------------------------------------------
lineage_rows = []
for cname, g_ids in cohorts.items():
    for g in ["GPX4", "SLC7A11", "AIFM2", "GCH1", "DHODH"]:
        if g not in rnai.columns:
            continue
        sub_g = rnai.loc[rnai.index.isin(g_ids), [g]].dropna()
        sub_m = rnai.loc[rnai.index.isin(mel_ids), [g]].dropna()
        va = sub_g[g].to_numpy()
        vb = sub_m[g].to_numpy()
        if len(va) < 3 or len(vb) < 3:
            continue
        hl, lo, hi = hl_and_boot_ci(va, vb, n_boot=3000)
        p_mw = float(stats.mannwhitneyu(va, vb).pvalue)

        # Donor-median aggregation
        dg = sub_g.assign(PatientID=sub_g.index.to_series().map(mmeta["PatientID"]).fillna(sub_g.index.to_series())).groupby("PatientID")[g].median().to_numpy()
        dm = sub_m.assign(PatientID=sub_m.index.to_series().map(mmeta["PatientID"]).fillna(sub_m.index.to_series())).groupby("PatientID")[g].median().to_numpy()
        p_don = float(stats.mannwhitneyu(dg, dm).pvalue)
        lineage_rows.append({
            "cohort": cname, "gene": g,
            "n_gli": len(va), "n_donors_gli": len(dg), "med_gli": float(np.median(va)),
            "q25_gli": float(np.quantile(va, 0.25)), "q75_gli": float(np.quantile(va, 0.75)),
            "n_mel": len(vb), "n_donors_mel": len(dm), "med_mel": float(np.median(vb)),
            "q25_mel": float(np.quantile(vb, 0.25)), "q75_mel": float(np.quantile(vb, 0.75)),
            "HL_gli_minus_mel": hl, "HL_boot_CI_low": lo, "HL_boot_CI_high": hi,
            "MW_p": p_mw, "donor_MW_p": p_don,
        })

# ------------------------------------------------------------------------------
# B. Within-Melanoma GPX4 RNAi vs Pigmentation Core, AXL-MITF, Lysosome & Strata
# ------------------------------------------------------------------------------
mz_raw = pd.read_csv(MECH / "master_depmap_scores_rawLog2TPM.csv", index_col=0)
mz_pan = pd.read_csv(MECH / "master_depmap_scores_panZ.csv", index_col=0)
mel_rnai = rnai.loc[rnai.index.isin(mel_ids), ["GPX4"]].dropna().join(mz_raw, how="inner")
state_rows = []
for feat, lbl in [
    ("Melanin_Core5", "Pigmentation core (5)"),
    ("Melanin_Enzymes3", "Melanin enzymes (3)"),
    ("AXL_minus_MITF_Orig", "AXL - MITF (19)"),
    ("MITF_Single", "MITF (1)"),
    ("AXL_Single", "AXL (1)"),
    ("Lysosome_Core4", "Lysosome core (4)"),
    ("CTNS_Single", "CTNS (1)"),
    ("Cys_GSH_Core", "Cys/GSH core (6)"),
    ("FSP1_AIFM2_Single", "AIFM2 (1)"),
]:
    sub = mel_rnai[[feat, "GPX4"]].dropna()
    rho, pv = stats.spearmanr(sub[feat], sub["GPX4"])
    rng = np.random.default_rng(SEED)
    arr_x, arr_y = sub[feat].to_numpy(), sub["GPX4"].to_numpy()
    b_rhos = [stats.spearmanr(arr_x[idx := rng.integers(0, len(arr_x), len(arr_x))], arr_y[idx])[0] for _ in range(5000)]
    state_rows.append({
        "dataset": "DEMETER2_RNAi_Melanoma",
        "feature": lbl, "n": len(sub), "rho": float(rho), "p": float(pv),
        "CI_low": float(np.nanquantile(b_rhos, 0.025)), "CI_high": float(np.nanquantile(b_rhos, 0.975)),
    })

# Partial Spearman rank in Melanoma RNAi: Pigmentation_Core5 adj for Lysosome_Core4 + Cys_GSH_Core + MITF + AXL
def partial_spearman(df, xcol, ycol, covs):
    cols = [xcol, ycol] + covs
    sub = df[cols].dropna().rank(method="average")
    X = np.column_stack([np.ones(len(sub)), sub[covs].to_numpy()])
    rx = sub[xcol].to_numpy() - X @ np.linalg.lstsq(X, sub[xcol].to_numpy(), rcond=None)[0]
    ry = sub[ycol].to_numpy() - X @ np.linalg.lstsq(X, sub[ycol].to_numpy(), rcond=None)[0]
    r, p = stats.pearsonr(rx, ry)
    return float(r), float(p), len(sub)

for pred, covs, lbl in [
    ("Melanin_Core5", ["Lysosome_Core4", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"], "Pigmentation core (5) | 4-covar"),
    ("Lysosome_Core4", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"], "Lysosome core (4) | 4-covar"),
    ("Cys_GSH_Core", ["Melanin_Core5", "Lysosome_Core4", "MITF_Single", "AXL_Program_Orig10"], "Cys/GSH core (6) | 4-covar"),
]:
    pr, pp, pn = partial_spearman(mel_rnai, pred, "GPX4", covs)
    state_rows.append({"dataset": "DEMETER2_RNAi_Melanoma_PartialRank", "feature": lbl, "n": pn, "rho": pr, "p": pp, "CI_low": np.nan, "CI_high": np.nan})

# Pigmentation-core strata (<5 vs >=5) vs Group 1 Molecular GBM in DEMETER2 RNAi
g1_rnai_gpx = rnai.loc[rnai.index.isin(g1_ids), "GPX4"].dropna().to_numpy()
mel_lo_rnai = mel_rnai[mel_rnai["Melanin_Core5"] < 5.0]["GPX4"].to_numpy()
mel_hi_rnai = mel_rnai[mel_rnai["Melanin_Core5"] >= 5.0]["GPX4"].to_numpy()
strata_rows = [
    {"comparison": "LowPigmentMel(<5) vs MolGBM_Group1", "n_mel": len(mel_lo_rnai), "med_mel": float(np.median(mel_lo_rnai)),
     "n_gbm": len(g1_rnai_gpx), "med_gbm": float(np.median(g1_rnai_gpx)),
     "MW_p": float(stats.mannwhitneyu(mel_lo_rnai, g1_rnai_gpx).pvalue)},
    {"comparison": "HighPigmentMel(>=5) vs MolGBM_Group1", "n_mel": len(mel_hi_rnai), "med_mel": float(np.median(mel_hi_rnai)),
     "n_gbm": len(g1_rnai_gpx), "med_gbm": float(np.median(g1_rnai_gpx)),
     "MW_p": float(stats.mannwhitneyu(mel_hi_rnai, g1_rnai_gpx).pvalue)},
    {"comparison": "LowPigmentMel(<5) vs HighPigmentMel(>=5)", "n_mel": len(mel_lo_rnai), "med_mel": float(np.median(mel_lo_rnai)),
     "n_gbm": len(mel_hi_rnai), "med_gbm": float(np.median(mel_hi_rnai)),
     "MW_p": float(stats.mannwhitneyu(mel_lo_rnai, mel_hi_rnai).pvalue)},
]

# ------------------------------------------------------------------------------
# C. Pan-cancer DEMETER2 RNAi: Oncotree ranks, Co-essentiality, BRAF V600E R^2
# ------------------------------------------------------------------------------
df_pan = mmeta.join(rnai, how="inner")
df_pan = df_pan[df_pan["GPX4"].notna() & df_pan["OncotreeLineage"].notna() & (df_pan.index != LN464_ID)].copy()
df_pan["is_V600E"] = df_pan.index.isin(v600e_ids)
df_pan["PatientID_clean"] = df_pan["PatientID"].fillna(df_pan.index.to_series())

lin_rank = (
    df_pan.groupby("OncotreeLineage")["GPX4"]
    .agg(count="count", median="median", q25=lambda s: np.quantile(s, 0.25), q75=lambda s: np.quantile(s, 0.75))
    .query("count >= 10")
    .sort_values("median")
    .reset_index()
)
lin_rank["rank"] = np.arange(1, len(lin_rank) + 1)

# Selenoprotein co-essentiality (Oncotree-centered Pearson r)
co_rows = []
for g in ["EEFSEC", "PSTK", "SEPSECS", "SEPHS2", "SECISBP2"]:
    if g not in df_pan.columns:
        continue
    sub = df_pan[["OncotreeLineage", "GPX4", g]].dropna()
    sub_c = sub.copy()
    sub_c["GPX4_c"] = sub["GPX4"] - sub.groupby("OncotreeLineage")["GPX4"].transform("mean")
    sub_c["g_c"] = sub[g] - sub.groupby("OncotreeLineage")[g].transform("mean")
    r, p = stats.pearsonr(sub_c["GPX4_c"], sub_c["g_c"])
    co_rows.append({"gene": g, "n": len(sub_c), "lineage_centered_r": float(r), "p": float(p)})

# Pan-cancer BRAF V600E vs Lineage R^2
mv = smf.ols("GPX4 ~ C(is_V600E)", data=df_pan).fit()
ml = smf.ols("GPX4 ~ C(OncotreeLineage)", data=df_pan).fit()
mb = smf.ols("GPX4 ~ C(OncotreeLineage) + C(is_V600E)", data=df_pan).fit()
mb_cl = smf.ols("GPX4 ~ C(OncotreeLineage) + C(is_V600E)", data=df_pan).fit(
    cov_type="cluster", cov_kwds={"groups": df_pan["PatientID_clean"]}
)
v_pan = df_pan[df_pan["is_V600E"]].copy()
mvl = smf.ols("GPX4 ~ C(OncotreeLineage)", data=v_pan).fit()

r2_rows = [
    {"dataset": "DEMETER2_RNAi_PanCancer", "n": len(df_pan), "n_V600E": len(v_pan), "model": "BRAF_V600E_only",
     "R2": mv.rsquared, "adj_R2": mv.rsquared_adj, "delta_R2": np.nan, "p_V600E": float(mv.pvalues["C(is_V600E)[T.True]"]), "f_pvalue": float(mv.f_pvalue)},
    {"dataset": "DEMETER2_RNAi_PanCancer", "n": len(df_pan), "n_V600E": len(v_pan), "model": "Lineage_only",
     "R2": ml.rsquared, "adj_R2": ml.rsquared_adj, "delta_R2": 0.0, "p_V600E": np.nan, "f_pvalue": float(ml.f_pvalue)},
    {"dataset": "DEMETER2_RNAi_PanCancer", "n": len(df_pan), "n_V600E": len(v_pan), "model": "Lineage_plus_BRAF_V600E_donorClustered",
     "R2": mb.rsquared, "adj_R2": mb.rsquared_adj, "delta_R2": mb.rsquared - ml.rsquared,
     "p_V600E": float(mb_cl.pvalues["C(is_V600E)[T.True]"]), "f_pvalue": float(mb.f_pvalue)},
    {"dataset": "DEMETER2_RNAi_V600E_only", "n": len(v_pan), "n_V600E": len(v_pan), "model": "Lineage_among_V600E_only",
     "R2": mvl.rsquared, "adj_R2": mvl.rsquared_adj, "delta_R2": np.nan, "p_V600E": float(mvl.f_pvalue), "f_pvalue": float(mvl.f_pvalue)},
]

within_rnai = []
for lin, grp in df_pan.groupby("OncotreeLineage"):
    va = grp[grp["is_V600E"]]["GPX4"].to_numpy()
    vb = grp[~grp["is_V600E"]]["GPX4"].to_numpy()
    if len(va) == 0:
        continue
    within_rnai.append({
        "OncotreeLineage": lin, "n_V600E": len(va), "V600E_median": float(np.median(va)),
        "n_nonV600E": len(vb), "nonV600E_median": float(np.median(vb)) if len(vb) > 0 else np.nan,
        "MW_p": float(stats.mannwhitneyu(va, vb).pvalue) if (len(va) >= 3 and len(vb) >= 3) else np.nan,
        "note": "n<3 not tested" if len(va) < 3 else "tested",
    })

pd.DataFrame(lineage_rows).to_csv(AN_OUT / "02a_DEMETER2_between_lineage_tests.csv", index=False)
pd.DataFrame(state_rows).to_csv(AN_OUT / "02b_DEMETER2_melanoma_state_and_partial.csv", index=False)
pd.DataFrame(strata_rows).to_csv(AN_OUT / "02c_DEMETER2_pigment_strata_vs_GBM.csv", index=False)
lin_rank.to_csv(AN_OUT / "02d_DEMETER2_pancancer_ranks.csv", index=False)
pd.DataFrame(co_rows).to_csv(AN_OUT / "02e_DEMETER2_selenoprotein_coessentiality.csv", index=False)
pd.DataFrame(r2_rows).to_csv(AN_OUT / "02f_DEMETER2_pancancer_BRAF_vs_Lineage_R2.csv", index=False)
pd.DataFrame(within_rnai).to_csv(AN_OUT / "02g_DEMETER2_within_lineage_BRAF_V600E.csv", index=False)

print("\n=== 02a DEMETER2 GPX4 & SLC7A11 Across Cohorts ===")
print(pd.DataFrame(lineage_rows).query("gene in ['GPX4', 'SLC7A11', 'AIFM2']")[["cohort", "gene", "n_gli", "n_mel", "med_gli", "med_mel", "HL_gli_minus_mel", "MW_p", "donor_MW_p"]].to_string(index=False))
print("\n=== 02b DEMETER2 Melanoma State & Partial Rank ===")
print(pd.DataFrame(state_rows).to_string(index=False))
print("\n=== 02c DEMETER2 Pigmentation Strata vs Group1 GBM ===")
print(pd.DataFrame(strata_rows).to_string(index=False))
print("\n=== 02d DEMETER2 Pan-cancer CNS/Brain vs Skin ===")
print(lin_rank[lin_rank["OncotreeLineage"].isin(["CNS/Brain", "Skin"])].to_string(index=False))
print("\n=== 02e DEMETER2 Selenoprotein Co-essentiality ===")
print(pd.DataFrame(co_rows).to_string(index=False))
print("\n=== 02f DEMETER2 Pan-cancer BRAF V600E vs Lineage R^2 ===")
print(pd.DataFrame(r2_rows).to_string(index=False))
print("\n=== 02g DEMETER2 Within-Lineage V600E ===")
print(pd.DataFrame(within_rnai).sort_values("n_V600E", ascending=False).to_string(index=False))
