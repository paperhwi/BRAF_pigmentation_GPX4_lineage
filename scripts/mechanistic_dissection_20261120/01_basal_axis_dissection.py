"""
Comprehensive, unbiased mechanistic dissection of GPX4 dependency & ferroptosis drug sensitivity:
Melanin biosynthesis vs General Lysosome (Yu et al. 2024) vs Cysteine/GSH vs MITF vs AXL dedifferentiation.
Uses verified DepMap 24Q4 and CTRPv2 inputs without modifying any existing manuscript or audit files.
"""
from pathlib import Path
import sys, os, json, warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor
from sklearn.model_selection import LeaveOneGroupOut, GroupKFold
from sklearn.metrics import r2_score, mean_squared_error

OUT = Path(__file__).resolve().parent
OUT.mkdir(parents=True, exist_ok=True)
T = ROOT / "reanalysis_20261110/tables"
D = ROOT / "reanalysis_20261110/data/depmap24Q4"

SEED = 20261120
rng = np.random.default_rng(SEED)

# ---------------------------------------------------------------------------
# 1. Pre-specified gene panels (transparent, clean, and disjoint sensitivity sets)
# ---------------------------------------------------------------------------
PANELS = {
    # --- Melanin / Pigmentation axis ---
    "Melanin_Core5": ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"],
    "Melanin_Enzymes3": ["TYR", "TYRP1", "DCT"],
    "Melanin_StructTransp": ["PMEL", "MLANA", "OCA2", "SLC45A2", "SLC24A5", "GPR143", "TRPM1", "RAB27A", "MLPH"],
    "Melanin_Extended": [
        "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "OCA2", "SLC45A2",
        "SLC24A5", "GPR143", "TRPM1", "MLPH", "RAB27A", "RAB38", "MC1R"
    ],

    # --- General Lysosome / CLEAR / Cysteine-recycling axis (Yu et al. 2024) ---
    "Lysosome_Core4": ["LAMP1", "LAMP2", "CTSB", "CTNS"],
    "Lysosome_CLEAR_Broad": [
        "LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "CTSA", "CTNS",
        "GLA", "GBA", "HEXA", "HEXB", "GUSB", "PSAP", "SCARB2",
        "ATP6V1A", "ATP6V1B2", "ATP6V1D", "ATP6V1H", "ATP6V0D1",
        "MCOLN1", "TPP1", "NPC1", "NPC2", "LGMN", "CD63", "ACP2", "MAN2B1", "ASAH1"
    ],
    "Lysosome_vATPase": [
        "ATP6V1A", "ATP6V1B2", "ATP6V1C1", "ATP6V1D", "ATP6V1E1",
        "ATP6V1G1", "ATP6V1H", "ATP6V0B", "ATP6V0C", "ATP6V0D1", "ATP6V0E1"
    ],
    "Lysosome_Hydrolase_CTNS": ["CTSB", "CTSD", "CTSL", "CTSA", "CTSS", "CTNS", "LGMN", "TPP1", "PSAP"],
    "Lysosome_TFEB_TFE3": ["TFEB", "TFE3"],

    # --- Cysteine & Glutathione axis ---
    "Cys_GSH_Core": ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"],
    "Cys_GSH_Plus_GPX4": ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR", "GPX4"],
    "GSH_Synth_Only": ["GCLC", "GCLM", "GSS", "GSR"],
    "xCT_Only": ["SLC7A11", "SLC3A2"],
    "Transsulfuration": ["CBS", "CTH", "AHCY", "MAT2A"],
    "NRF2_Disjoint": ["NQO1", "TXN", "TXNRD1", "SRXN1", "HMOX1", "G6PD", "ME1", "ABCC1", "FTL", "FTH1", "AKR1C1"],

    # --- MITF / Non-pigment melanocyte identity vs AXL dedifferentiation ---
    "MITF_Single": ["MITF"],
    "Melanocyte_NonPigment_NoMITF": ["SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT", "BCL2", "CDH1", "CDK2", "MET"],
    "Melanocyte_TF_NoPigment": ["MITF", "SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT"],
    "MITF_Program_Orig9": ["MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10", "GPR143", "TRPM1"],
    "AXL_Program_Orig10": ["AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"],
    "AXL_Single": ["AXL"],

    # --- Alternative ferroptosis defense / lipid peroxidation benchmarks ---
    "PUFA_Sensitizer": ["ACSL4", "LPCAT3", "FADS1", "FADS2", "ELOVL5", "POR"],
    "FSP1_AIFM2_Single": ["AIFM2"],
    "GPX4_Expr_Single": ["GPX4"],
    "CTNS_Single": ["CTNS"],
    "MFSD12_Single": ["MFSD12"],
}

SINGLE_GENES = [
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "OCA2", "SLC45A2", "GPR143", "TRPM1", "MFSD12",
    "MITF", "SOX10", "PAX3", "EDNRB", "KIT", "AXL", "ZEB1", "NGFR",
    "LAMP1", "LAMP2", "CTSB", "CTSD", "CTNS", "TFEB", "TFE3", "MCOLN1",
    "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR", "CBS", "CTH",
    "GPX4", "AIFM2", "GCH1", "DHODH", "ACSL4", "LPCAT3", "FADS1", "FADS2", "SCD", "TFRC", "NCOA4"
]

ALL_TARGET_GENES = sorted(set(sum(PANELS.values(), []) + SINGLE_GENES))

def bh(pvals):
    pvals = np.asarray(pvals, dtype=float)
    mask = np.isfinite(pvals)
    out = np.full_like(pvals, np.nan)
    if mask.sum() > 0:
        out[mask] = multipletests(pvals[mask], method="fdr_bh")[1]
    return out

def boot_rho_ci(x, y, n_boot=5000):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ix = rng.integers(0, len(x), size=(n_boot, len(x)))
    xr = stats.rankdata(x[ix], axis=1)
    yr = stats.rankdata(y[ix], axis=1)
    xr -= xr.mean(axis=1, keepdims=True)
    yr -= yr.mean(axis=1, keepdims=True)
    denom = np.sqrt((xr * xr).sum(axis=1) * (yr * yr).sum(axis=1))
    rhos = np.where(denom > 0, (xr * yr).sum(axis=1) / denom, np.nan)
    return tuple(np.nanpercentile(rhos, [2.5, 97.5]))

def partial_spearman(df, xcol, ycol, covs):
    cols = [xcol, ycol] + list(covs)
    sub = df[cols].dropna()
    n = len(sub)
    k = len(covs)
    if n <= k + 3:
        return np.nan, np.nan, n
    r = sub.rank()
    X = np.column_stack([np.ones(n), r[list(covs)].to_numpy()])
    rx = r[xcol].to_numpy() - X @ np.linalg.lstsq(X, r[xcol].to_numpy(), rcond=None)[0]
    ry = r[ycol].to_numpy() - X @ np.linalg.lstsq(X, r[ycol].to_numpy(), rcond=None)[0]
    if np.std(rx) == 0 or np.std(ry) == 0:
        return np.nan, np.nan, n
    pr = float(np.corrcoef(rx, ry)[0, 1])
    pr_clip = np.clip(pr, -0.9999999, 0.9999999)
    dof = n - 2 - k
    tval = pr_clip * np.sqrt(dof / (1.0 - pr_clip ** 2))
    pval = float(2.0 * stats.t.sf(abs(tval), dof))
    return pr, pval, n

def fit_ols_summary(df, ycol, xcols, cluster_col="PatientID"):
    sub = df[[ycol, cluster_col] + list(xcols)].dropna().copy()
    y = sub[ycol].to_numpy(dtype=float)
    X_raw = sub[list(xcols)].to_numpy(dtype=float)
    # Standardize predictors to z-scores within sample so betas are directly comparable
    X_z = (X_raw - X_raw.mean(axis=0)) / X_raw.std(axis=0, ddof=0)
    X_mat = sm.add_constant(X_z)
    mod = sm.OLS(y, X_mat).fit()
    mod_hc3 = mod.get_robustcov_results(cov_type="HC3")
    mod_cl = mod.get_robustcov_results(cov_type="cluster", groups=sub[cluster_col].astype(str).to_numpy())
    # VIF
    vifs = []
    for i in range(1, X_mat.shape[1]):
        vifs.append(float(variance_inflation_factor(X_mat, i)))
    # Unique R2 (drop-one delta R2)
    full_r2 = float(mod.rsquared)
    rows = []
    for i, col in enumerate(xcols):
        idx_keep = [j for j in range(len(xcols)) if j != i]
        if idx_keep:
            red = sm.OLS(y, sm.add_constant(X_z[:, idx_keep])).fit()
            delta_r2 = full_r2 - float(red.rsquared)
            f_stat, f_p, _ = mod.compare_f_test(red)
        else:
            delta_r2 = full_r2
            f_stat, f_p = float(mod.fvalue), float(mod.f_pvalue)
        rows.append({
            "predictor": col,
            "beta_std": float(mod.params[i + 1]),
            "SE_ols": float(mod.bse[i + 1]),
            "p_ols": float(mod.pvalues[i + 1]),
            "p_HC3": float(mod_hc3.pvalues[i + 1]),
            "p_cluster": float(mod_cl.pvalues[i + 1]),
            "VIF": vifs[i],
            "unique_delta_R2": float(delta_r2),
            "drop1_F_p": float(f_p),
            "model_R2": full_r2,
            "model_adj_R2": float(mod.rsquared_adj),
            "n": len(sub),
            "n_donors": int(sub[cluster_col].nunique()),
        })
    return pd.DataFrame(rows)

def shapley_lmg(df, ycol, xcols):
    """Exact LMG / Shapley R2 decomposition across all permutations of xcols (<= 6 predictors)."""
    import itertools
    sub = df[[ycol] + list(xcols)].dropna()
    y = sub[ycol].to_numpy(dtype=float)
    X_all = {c: sub[c].to_numpy(dtype=float) for c in xcols}
    r2_cache = {(): 0.0}
    def get_r2(subset):
        key = tuple(sorted(subset))
        if key not in r2_cache:
            Xm = sm.add_constant(np.column_stack([X_all[c] for c in key]))
            r2_cache[key] = float(sm.OLS(y, Xm).fit().rsquared)
        return r2_cache[key]
    p = len(xcols)
    contrib = {c: 0.0 for c in xcols}
    perms = list(itertools.permutations(xcols))
    for perm in perms:
        prev = 0.0
        cur = []
        for c in perm:
            cur.append(c)
            r2_now = get_r2(cur)
            contrib[c] += (r2_now - prev)
            prev = r2_now
    for c in xcols:
        contrib[c] /= len(perms)
    total = get_r2(xcols)
    return contrib, total

def predict_ridge(x, y, xt, alpha):
    xm = x.mean(axis=0)
    ym = y.mean()
    xx = x - xm
    beta = np.linalg.solve(xx.T @ xx + alpha * np.eye(x.shape[1]), xx.T @ (y - ym))
    return ym + (xt - xm) @ beta

def run_strict_nested_cv(expr_df, meta_df, target_col, model_specs, alphas=np.logspace(-3, 3, 13)):
    """
    Fully nested leave-one-donor-out CV with training-only gene z-scoring,
    training-only module scoring, and inner 5-fold donor-grouped alpha tuning.
    Exact same methodology as verification_20261118/dependency/full_gene_nested_cv.py.
    """
    sub = meta_df.dropna(subset=[target_col, "PatientID"]).copy()
    sub = sub[sub.index.isin(expr_df.index)]
    y = sub[target_col].to_numpy(dtype=float)
    groups = sub["PatientID"].astype(str).to_numpy()

    # Collect all genes needed across specs
    needed_genes = sorted(set(
        g for spec in model_specs.values()
        for item in spec
        for g in (item[1] if isinstance(item, tuple) else PANELS[item])
    ))
    X_raw = expr_df.loc[sub.index, needed_genes].to_numpy(dtype=float)
    g2i = {g: i for i, g in enumerate(needed_genes)}

    def build_weights(spec):
        W_list = []
        for item in spec:
            if isinstance(item, tuple) and item[0] == "DIFF":
                # ("DIFF", pos_genes, neg_genes)
                pos_g, neg_g = item[1], item[2]
                w = np.zeros(len(needed_genes))
                for g in pos_g: w[g2i[g]] += 1.0 / len(pos_g)
                for g in neg_g: w[g2i[g]] -= 1.0 / len(neg_g)
                W_list.append(w)
            else:
                gs = PANELS[item]
                w = np.zeros(len(needed_genes))
                for g in gs: w[g2i[g]] += 1.0 / len(gs)
                W_list.append(w)
        return np.column_stack(W_list)  # shape (n_genes, n_features)

    W_dict = {name: build_weights(spec) for name, spec in model_specs.items()}

    def make_feats(tr_raw, te_raw, W):
        mu = tr_raw.mean(axis=0)
        sd = tr_raw.std(axis=0)
        sd[sd == 0] = 1.0
        tr_z = (tr_raw - mu) / sd
        te_z = (te_raw - mu) / sd
        a = tr_z @ W
        b = te_z @ W
        amu = a.mean(axis=0)
        asd = a.std(axis=0)
        asd[asd == 0] = 1.0
        return (a - amu) / asd, (b - amu) / asd

    logo = LeaveOneGroupOut()
    splits = list(logo.split(X_raw, y, groups))
    base = np.empty(len(y))
    preds = {name: np.empty(len(y)) for name in model_specs}

    for tr, te in splits:
        base[te] = y[tr].mean()
        inner = list(GroupKFold(n_splits=5).split(X_raw[tr], y[tr], groups[tr]))
        for name, W in W_dict.items():
            scores = np.zeros((len(alphas), len(inner)))
            for fi, (it, iv) in enumerate(inner):
                ii, jj = tr[it], tr[iv]
                xx, xt = make_feats(X_raw[ii], X_raw[jj], W)
                for ai, alpha in enumerate(alphas):
                    scores[ai, fi] = np.mean((y[jj] - predict_ridge(xx, y[ii], xt, alpha)) ** 2)
            best_alpha = alphas[int(np.argmin(scores.mean(axis=1)))]
            xx, xt = make_feats(X_raw[tr], X_raw[te], W)
            preds[name][te] = predict_ridge(xx, y[tr], xt, best_alpha)

    rows = []
    for name in model_specs:
        pr = preds[name]
        r_pear, p_pear = stats.pearsonr(y, pr)
        r_spear, p_spear = stats.spearmanr(y, pr)
        rows.append({
            "endpoint": target_col,
            "model": name,
            "n_models": len(y),
            "n_donors": int(len(np.unique(groups))),
            "RMSE": float(np.sqrt(mean_squared_error(y, pr))),
            "R2_global": float(r2_score(y, pr)),
            "Q2_oof_train_mean": float(1.0 - np.sum((y - pr) ** 2) / np.sum((y - base) ** 2)),
            "oof_pearson_r": float(r_pear),
            "oof_spearman_rho": float(r_spear),
            "oof_spearman_p": float(p_spear),
        })
    return pd.DataFrame(rows)

def main():
    print("=== Loading DepMap 24Q4 & CTRPv2 verified inputs ===")
    models = pd.read_csv(T / "official_DepMap_measured_models.csv", index_col=0)
    # Also load AIFM2, GCH1, DHODH, TYR, CTNS, MITF CRISPR effects alongside GPX4 & SLC7A11
    crispr_targets = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH", "MITF", "SOX10", "TYR", "TYRP1", "DCT", "CTNS", "LAMP1", "LAMP2", "TFEB", "ACSL4", "GCLC", "GSS", "MFSD12"]
    crispr_raw = pd.read_csv(
        D / "CRISPRGeneEffect.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in crispr_targets,
        index_col=0,
    )
    crispr_raw.columns = [c.split(" (")[0] for c in crispr_raw.columns]

    # Load ALL protein-coding genes for both targeted panel scoring AND genome-wide screen
    expr_full = pd.read_csv(D / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", index_col=0)
    expr_full.columns = [c.split(" (")[0] for c in expr_full.columns]
    # Deduplicate any rare duplicate symbols by keeping first (check if any)
    expr_full = expr_full.loc[:, ~expr_full.columns.duplicated()]

    # Verify all target genes present
    missing = [g for g in ALL_TARGET_GENES if g not in expr_full.columns]
    assert not missing, f"Missing genes in DepMap expr: {missing}"
    print(f"Loaded DepMap expr: {expr_full.shape}, measured models: {models.shape}")

    # Load CTRP joined table
    ctrp = pd.read_csv(T / "CTRP_corrected_model_join.csv").set_index("ModelID")

    # Compute pan-cancer gene z-scores (exact manuscript reference: all 1,673 official RNA models)
    expr_sub = expr_full[ALL_TARGET_GENES]
    z_pan = (expr_sub - expr_sub.mean(axis=0)) / expr_sub.std(axis=0)

    # Build panel score matrices on BOTH scales: pan-cancer z-mean and raw log2(TPM+1) mean
    scores_z = pd.DataFrame(index=expr_sub.index)
    scores_raw = pd.DataFrame(index=expr_sub.index)
    for pname, gs in PANELS.items():
        scores_z[pname] = z_pan[gs].mean(axis=1)
        scores_raw[pname] = expr_sub[gs].mean(axis=1)

    # Derived dedifferentiation composites
    scores_z["AXL_minus_MITF_Orig"] = scores_z["AXL_Program_Orig10"] - scores_z["MITF_Program_Orig9"]
    scores_raw["AXL_minus_MITF_Orig"] = scores_raw["AXL_Program_Orig10"] - scores_raw["MITF_Program_Orig9"]
    scores_z["AXL_minus_MITF_Single"] = scores_z["AXL_Program_Orig10"] - scores_z["MITF_Single"]
    scores_raw["AXL_minus_MITF_Single"] = scores_raw["AXL_Program_Orig10"] - scores_raw["MITF_Single"]
    scores_z["AXL_minus_Melanin5"] = scores_z["AXL_Program_Orig10"] - scores_z["Melanin_Core5"]
    scores_raw["AXL_minus_Melanin5"] = scores_raw["AXL_Program_Orig10"] - scores_raw["Melanin_Core5"]
    scores_z["AXL_minus_NonPigment"] = scores_z["AXL_Program_Orig10"] - scores_z["Melanocyte_NonPigment_NoMITF"]
    scores_raw["AXL_minus_NonPigment"] = scores_raw["AXL_Program_Orig10"] - scores_raw["Melanocyte_NonPigment_NoMITF"]

    # Join metadata + CRISPR + CTRP
    meta_cols = ["PatientID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "BRAF_status", "lineage_group"]
    if "ScreenLibrary" in models.columns:
        meta_cols.append("ScreenLibrary")
    base_meta = models[meta_cols].join(crispr_raw.add_suffix("_Chronos"), how="left")
    # Sanity check GPX4 matches official_DepMap_measured_models
    assert np.allclose(models["GPX4"], base_meta["GPX4_Chronos"], equal_nan=True)

    # Merge CTRP drugs
    drug_cols = ["ML210", "RSL3", "ML162", "erastin"]
    ctrp_drugs = ctrp[drug_cols].groupby(level=0).mean()
    base_meta = base_meta.join(ctrp_drugs, how="left")

    # Save master model-level table (z-scores + raw scores + single genes + CRISPR + CTRP)
    master_z = base_meta.join(scores_z, how="inner")
    master_raw = base_meta.join(scores_raw, how="inner")
    master_genes = base_meta.join(expr_sub[SINGLE_GENES], how="inner")

    # Verify sample counts match verified manuscript: 65 Melanoma, 64 Glioma
    n_mel = int((master_z["lineage_group"] == "Melanoma").sum())
    n_gli = int((master_z["lineage_group"] == "Glioma").sum())
    print(f"Verified expression+CRISPR matched models: Melanoma={n_mel}, Glioma={n_gli}, Total={len(master_z)}")

    # Save master tables
    master_z.to_csv(OUT / "master_depmap_scores_panZ.csv")
    master_raw.to_csv(OUT / "master_depmap_scores_rawLog2TPM.csv")

    # -----------------------------------------------------------------------
    # PART A: Univariate associations across Melanoma, Glioma, Non-melanoma pan-cancer
    #         (GPX4 Chronos + ML210 + RSL3 + ML162 + erastin)
    # -----------------------------------------------------------------------
    feature_list = list(scores_z.columns)
    uni_rows = []
    for scale_name, df_sc in [("pan_z", master_z), ("raw_log2TPM", master_raw)]:
        # Subsets for GPX4_Chronos
        mel_all = df_sc[df_sc["lineage_group"] == "Melanoma"]
        mitf_med = mel_all["MITF_Single"].median()
        subsets = [
            ("Melanoma_all", mel_all, "GPX4_Chronos", "model"),
            ("Melanoma_donor_median", mel_all, "GPX4_Chronos", "donor"),
            ("Melanoma_V600E", mel_all[mel_all["BRAF_status"] == "V600E"], "GPX4_Chronos", "model"),
            ("Melanoma_MITF_high", mel_all[mel_all["MITF_Single"] >= mitf_med], "GPX4_Chronos", "model"),
            ("Melanoma_MITF_low", mel_all[mel_all["MITF_Single"] < mitf_med], "GPX4_Chronos", "model"),
            ("Glioma_all", df_sc[df_sc["lineage_group"] == "Glioma"], "GPX4_Chronos", "model"),
            ("Glioma_donor_median", df_sc[df_sc["lineage_group"] == "Glioma"], "GPX4_Chronos", "donor"),
            ("PanCancer_NonMelanoma_pooled", df_sc[df_sc["OncotreeLineage"] != "Skin"], "GPX4_Chronos", "model"),
            ("PanCancer_All_pooled", df_sc, "GPX4_Chronos", "model"),
        ]
        # Add CTRP drugs for Melanoma and Glioma
        for drug in drug_cols:
            subsets.append((f"Melanoma_{drug}", mel_all, drug, "model"))
            subsets.append((f"Melanoma_{drug}_donor", mel_all, drug, "donor"))
            subsets.append((f"Melanoma_MITFhigh_{drug}", mel_all[mel_all["MITF_Single"] >= mitf_med], drug, "model"))
            subsets.append((f"Glioma_{drug}", df_sc[df_sc["lineage_group"] == "Glioma"], drug, "model"))

        for sub_name, sub_df, endpoint, unit in subsets:
            for feat in feature_list:
                tmp = sub_df[[feat, endpoint, "PatientID"]].dropna()
                if unit == "donor":
                    tmp = tmp.groupby("PatientID")[[feat, endpoint]].median()
                if len(tmp) < 8 or tmp[feat].std() == 0 or tmp[endpoint].std() == 0:
                    continue
                rho, p = stats.spearmanr(tmp[feat], tmp[endpoint])
                lo, hi = boot_rho_ci(tmp[feat], tmp[endpoint], n_boot=3000)
                uni_rows.append({
                    "scale": scale_name, "cohort": sub_name, "endpoint": endpoint, "unit": unit,
                    "feature": feat, "n": len(tmp), "rho": float(rho), "p": float(p),
                    "CI_low": float(lo), "CI_high": float(hi)
                })

        # Also lineage-centered Pan-Cancer Non-Melanoma (controls for lineage mean differences!)
        nonmel = df_sc[df_sc["OncotreeLineage"] != "Skin"].copy()
        lin_counts = nonmel["OncotreeLineage"].value_counts()
        keep_lin = lin_counts[lin_counts >= 10].index
        nonmel = nonmel[nonmel["OncotreeLineage"].isin(keep_lin)].copy()
        y_cent = nonmel["GPX4_Chronos"] - nonmel.groupby("OncotreeLineage")["GPX4_Chronos"].transform("mean")
        for feat in feature_list:
            x_cent = nonmel[feat] - nonmel.groupby("OncotreeLineage")[feat].transform("mean")
            valid = x_cent.notna() & y_cent.notna()
            if valid.sum() >= 20 and x_cent[valid].std() > 0:
                rho, p = stats.spearmanr(x_cent[valid], y_cent[valid])
                lo, hi = boot_rho_ci(x_cent[valid], y_cent[valid], n_boot=3000)
                uni_rows.append({
                    "scale": scale_name, "cohort": "PanCancer_NonMelanoma_LineageCentered",
                    "endpoint": "GPX4_Chronos_centered", "unit": "model",
                    "feature": feat, "n": int(valid.sum()), "rho": float(rho), "p": float(p),
                    "CI_low": float(lo), "CI_high": float(hi)
                })

    uni_df = pd.DataFrame(uni_rows)
    uni_df["BH_q_within_cohort"] = uni_df.groupby(["scale", "cohort", "endpoint"])["p"].transform(bh)
    uni_df.to_csv(OUT / "01_univariate_axis_associations.csv", index=False)

    # Single-gene univariate table (Melanoma & Glioma & PanCancer Non-Melanoma)
    sg_rows = []
    for sub_name, sub_df, ep in [
        ("Melanoma", master_genes[master_genes["lineage_group"] == "Melanoma"], "GPX4_Chronos"),
        ("Melanoma_ML210", master_genes[master_genes["lineage_group"] == "Melanoma"], "ML210"),
        ("Melanoma_RSL3", master_genes[master_genes["lineage_group"] == "Melanoma"], "RSL3"),
        ("Melanoma_ML162", master_genes[master_genes["lineage_group"] == "Melanoma"], "ML162"),
        ("Melanoma_erastin", master_genes[master_genes["lineage_group"] == "Melanoma"], "erastin"),
        ("Glioma", master_genes[master_genes["lineage_group"] == "Glioma"], "GPX4_Chronos"),
        ("Glioma_ML210", master_genes[master_genes["lineage_group"] == "Glioma"], "ML210"),
        ("Glioma_RSL3", master_genes[master_genes["lineage_group"] == "Glioma"], "RSL3"),
        ("PanCancer_NonMelanoma", master_genes[master_genes["OncotreeLineage"] != "Skin"], "GPX4_Chronos"),
    ]:
        for g in SINGLE_GENES:
            tmp = sub_df[[g, ep]].dropna()
            if len(tmp) < 8 or tmp[g].std() == 0:
                continue
            rho, p = stats.spearmanr(tmp[g], tmp[ep])
            sg_rows.append({
                "cohort": sub_name, "endpoint": ep, "gene": g, "n": len(tmp),
                "mean_log2TPM": float(tmp[g].mean()), "median_log2TPM": float(tmp[g].median()),
                "pct_expressed_gt1": float((tmp[g] > 1.0).mean() * 100),
                "rho": float(rho), "p": float(p)
            })
    sg_df = pd.DataFrame(sg_rows)
    sg_df["BH_q"] = sg_df.groupby(["cohort", "endpoint"])["p"].transform(bh)
    sg_df.to_csv(OUT / "02_single_gene_associations.csv", index=False)

    # -----------------------------------------------------------------------
    # PART B: Inter-axis correlation structure (Melanoma vs Glioma!)
    # -----------------------------------------------------------------------
    corr_axes = [
        "Melanin_Core5", "Melanin_Enzymes3", "Melanin_Extended",
        "Lysosome_Core4", "Lysosome_CLEAR_Broad", "CTNS_Single",
        "Cys_GSH_Core", "MITF_Single", "Melanocyte_NonPigment_NoMITF",
        "AXL_Program_Orig10", "AXL_minus_MITF_Orig", "FSP1_AIFM2_Single", "GPX4_Expr_Single", "PUFA_Sensitizer"
    ]
    for lin in ["Melanoma", "Glioma"]:
        sub = master_z[master_z["lineage_group"] == lin][corr_axes]
        sub.corr(method="spearman").to_csv(OUT / f"03_interaxis_spearman_{lin}.csv")

    # -----------------------------------------------------------------------
    # PART C: Mutual adjustment (Partial Spearman + Multivariable OLS + VIF + Shapley LMG)
    # -----------------------------------------------------------------------
    mel_z = master_z[master_z["lineage_group"] == "Melanoma"].copy()
    mel_raw = master_raw[master_raw["lineage_group"] == "Melanoma"].copy()

    # C1: Comprehensive Partial Spearman matrix in Melanoma across GPX4_Chronos, ML210, RSL3, ML162
    partial_specs = [
        # Pairwise mutual adjustments among the 3 axes + MITF + AXL
        ("Melanin_Core5", ["Lysosome_Core4"]),
        ("Melanin_Core5", ["Lysosome_CLEAR_Broad"]),
        ("Melanin_Core5", ["Cys_GSH_Core"]),
        ("Melanin_Core5", ["MITF_Single"]),
        ("Melanin_Core5", ["Melanocyte_NonPigment_NoMITF"]),
        ("Melanin_Core5", ["AXL_Program_Orig10"]),
        ("Melanin_Core5", ["AXL_minus_MITF_Orig"]),
        ("Melanin_Core5", ["Lysosome_Core4", "Cys_GSH_Core"]),
        ("Melanin_Core5", ["Lysosome_CLEAR_Broad", "Cys_GSH_Core", "MITF_Single"]),
        ("Melanin_Core5", ["Lysosome_Core4", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
        ("Melanin_Core5", ["FSP1_AIFM2_Single"]),
        ("Melanin_Enzymes3", ["Lysosome_Core4", "Cys_GSH_Core", "MITF_Single"]),
        ("Melanin_Enzymes3", ["Lysosome_Core4", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
        ("Melanin_Enzymes3", ["MITF_Single"]),
        ("Melanin_Enzymes3", ["AXL_minus_MITF_Orig"]),
        ("Melanin_Extended", ["Lysosome_CLEAR_Broad", "Cys_GSH_Core", "MITF_Single"]),
        ("Melanin_Extended", ["Lysosome_CLEAR_Broad", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),

        ("Lysosome_Core4", ["Melanin_Core5"]),
        ("Lysosome_Core4", ["Cys_GSH_Core"]),
        ("Lysosome_Core4", ["MITF_Single"]),
        ("Lysosome_Core4", ["AXL_Program_Orig10"]),
        ("Lysosome_Core4", ["AXL_minus_MITF_Orig"]),
        ("Lysosome_Core4", ["Melanin_Core5", "Cys_GSH_Core"]),
        ("Lysosome_Core4", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single"]),
        ("Lysosome_Core4", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),

        ("Lysosome_CLEAR_Broad", ["Melanin_Core5"]),
        ("Lysosome_CLEAR_Broad", ["MITF_Single"]),
        ("Lysosome_CLEAR_Broad", ["AXL_minus_MITF_Orig"]),
        ("Lysosome_CLEAR_Broad", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single"]),
        ("Lysosome_CLEAR_Broad", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),

        ("CTNS_Single", ["Melanin_Core5"]),
        ("CTNS_Single", ["MITF_Single"]),
        ("CTNS_Single", ["Melanin_Core5", "MITF_Single", "AXL_Program_Orig10"]),

        ("Cys_GSH_Core", ["Melanin_Core5", "Lysosome_Core4"]),
        ("Cys_GSH_Core", ["Melanin_Core5", "Lysosome_Core4", "MITF_Single", "AXL_Program_Orig10"]),
        ("Cys_GSH_Core", ["AXL_minus_MITF_Orig"]),

        ("MITF_Single", ["Melanin_Core5"]),
        ("MITF_Single", ["Melanin_Enzymes3"]),
        ("MITF_Single", ["Melanin_Extended"]),
        ("MITF_Single", ["Lysosome_Core4"]),
        ("MITF_Single", ["AXL_Program_Orig10"]),
        ("MITF_Single", ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core", "AXL_Program_Orig10"]),

        ("Melanocyte_NonPigment_NoMITF", ["Melanin_Core5"]),
        ("Melanocyte_NonPigment_NoMITF", ["MITF_Single"]),
        ("Melanocyte_NonPigment_NoMITF", ["AXL_Program_Orig10"]),

        ("AXL_Program_Orig10", ["Melanin_Core5"]),
        ("AXL_Program_Orig10", ["Melanin_Extended"]),
        ("AXL_Program_Orig10", ["MITF_Single"]),
        ("AXL_Program_Orig10", ["Lysosome_Core4"]),
        ("AXL_Program_Orig10", ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core", "MITF_Single"]),

        ("FSP1_AIFM2_Single", ["AXL_minus_MITF_Orig"]),
        ("FSP1_AIFM2_Single", ["Melanin_Core5"]),
        ("PUFA_Sensitizer", ["AXL_minus_MITF_Orig"]),
    ]

    part_rows = []
    for scale_name, mdf in [("pan_z", mel_z), ("raw_log2TPM", mel_raw)]:
        for ep in ["GPX4_Chronos", "ML210", "RSL3", "ML162"]:
            for unit in ["model", "donor"]:
                udf = mdf.copy()
                if unit == "donor":
                    num_cols = [c for c in udf.columns if pd.api.types.is_numeric_dtype(udf[c])]
                    udf = udf.groupby("PatientID")[num_cols].median()
                for xcol, covs in partial_specs:
                    pr, pp, n = partial_spearman(udf, xcol, ep, covs)
                    # Also get raw univariate rho on exact same non-missing sample
                    sub_same = udf[[xcol, ep] + covs].dropna()
                    ur, up = stats.spearmanr(sub_same[xcol], sub_same[ep]) if len(sub_same) >= 6 else (np.nan, np.nan)
                    part_rows.append({
                        "scale": scale_name, "endpoint": ep, "unit": unit,
                        "predictor": xcol, "adjusted_for": "+".join(covs),
                        "n": n, "unadjusted_rho": float(ur), "unadjusted_p": float(up),
                        "partial_rho": float(pr), "partial_p": float(pp)
                    })
    part_df = pd.DataFrame(part_rows)
    part_df.to_csv(OUT / "04_melanoma_partial_spearman.csv", index=False)

    # C2: Multivariable OLS + VIF + Drop-one F-test + Shapley LMG in Melanoma
    ols_models = {
        "M1_3axes_Core": ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core"],
        "M2_3axes_BroadLyso": ["Melanin_Core5", "Lysosome_CLEAR_Broad", "Cys_GSH_Core"],
        "M3_3axes_plus_MITF": ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core", "MITF_Single"],
        "M4_3axes_plus_MITF_AXL": ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"],
        "M5_Broad_plus_MITF_AXL": ["Melanin_Extended", "Lysosome_CLEAR_Broad", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"],
        "M6_Enzymes3_plus_Lyso_MITF_AXL": ["Melanin_Enzymes3", "Lysosome_Core4", "MITF_Single", "AXL_Program_Orig10"],
        "M7_AXL_vs_Melanin_vs_MITF_vs_NonPig": ["AXL_Program_Orig10", "Melanin_Core5", "MITF_Single", "Melanocyte_NonPigment_NoMITF"],
        "M8_Dediff_plus_3axes": ["AXL_minus_MITF_Orig", "Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core"],
        "M9_Dediff_plus_Lyso_Cys_AIFM2": ["AXL_minus_MITF_Orig", "Lysosome_CLEAR_Broad", "Cys_GSH_Core", "FSP1_AIFM2_Single"],
    }
    ols_all = []
    lmg_all = []
    for ep in ["GPX4_Chronos", "ML210", "RSL3", "ML162"]:
        for mname, xcols in ols_models.items():
            res = fit_ols_summary(mel_z, ep, xcols)
            res.insert(0, "model_name", mname)
            res.insert(0, "endpoint", ep)
            ols_all.append(res)
            # Shapley LMG
            contrib, tot = shapley_lmg(mel_z, ep, xcols)
            for c, val in contrib.items():
                lmg_all.append({
                    "endpoint": ep, "model_name": mname, "predictor": c,
                    "shapley_R2": float(val), "share_of_total_R2_pct": float(100.0 * val / tot) if tot > 0 else np.nan,
                    "total_R2": float(tot)
                })
    ols_df = pd.concat(ols_all, ignore_index=True)
    ols_df.to_csv(OUT / "05_melanoma_multivariable_OLS_VIF.csv", index=False)
    lmg_df = pd.DataFrame(lmg_all)
    lmg_df.to_csv(OUT / "06_melanoma_shapley_LMG_R2.csv", index=False)

    # -----------------------------------------------------------------------
    # PART D: Strict Fully Nested Leave-One-Donor-Out CV (GPX4 Chronos & CTRP)
    # -----------------------------------------------------------------------
    print("=== Running strict fully nested leave-one-donor-out CV ===")
    cv_specs = {
        "Benchmark_AXL_minus_MITF_Orig": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"])],
        "Melanin_Core5_only": ["Melanin_Core5"],
        "Melanin_Enzymes3_only": ["Melanin_Enzymes3"],
        "Melanin_Extended_only": ["Melanin_Extended"],
        "Lysosome_Core4_only": ["Lysosome_Core4"],
        "Lysosome_CLEAR_Broad_only": ["Lysosome_CLEAR_Broad"],
        "CTNS_only": ["CTNS_Single"],
        "Cys_GSH_Core_only": ["Cys_GSH_Core"],
        "MITF_Single_only": ["MITF_Single"],
        "Melanocyte_NonPigment_only": ["Melanocyte_NonPigment_NoMITF"],
        "AXL_Program_only": ["AXL_Program_Orig10"],
        "AXL_minus_MITF_Single": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Single"])],
        "AXL_minus_Melanin5": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["Melanin_Core5"])],
        "AXL_minus_NonPigment": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["Melanocyte_NonPigment_NoMITF"])],
        "Joint_3axes_Core": ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core"],
        "Joint_AXL_plus_Melanin5": ["AXL_Program_Orig10", "Melanin_Core5"],
        "Joint_AXL_plus_MelaninEnz3": ["AXL_Program_Orig10", "Melanin_Enzymes3"],
        "Joint_AXL_plus_Lysosome4": ["AXL_Program_Orig10", "Lysosome_Core4"],
        "Joint_AXL_plus_MITF": ["AXL_Program_Orig10", "MITF_Single"],
        "Joint_AXL_plus_NonPigment": ["AXL_Program_Orig10", "Melanocyte_NonPigment_NoMITF"],
        "Joint_AXL_Melanin5_Lyso4_CysGSH": ["AXL_Program_Orig10", "Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core"],
        "Joint_Benchmark_plus_Melanin5": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"]), "Melanin_Core5"],
        "Joint_Benchmark_plus_Lysosome4": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"]), "Lysosome_Core4"],
        "Joint_Benchmark_plus_LysosomeCLEAR": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"]), "Lysosome_CLEAR_Broad"],
        "Joint_Benchmark_plus_CysGSH": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"]), "Cys_GSH_Core"],
        "Joint_Benchmark_plus_AIFM2": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"]), "FSP1_AIFM2_Single"],
    }
    cv_dfs = []
    # GPX4 Chronos on all 65 Melanoma models
    cv_dfs.append(run_strict_nested_cv(expr_sub, mel_z, "GPX4_Chronos", cv_specs))
    # CTRP drugs on Melanoma (use exact manuscript CTRP subset where ML210 is present; note Unknown BRAF check too)
    mel_ctrp = ctrp[ctrp["lineage_group"] == "Melanoma"].copy()
    for drug in ["ML210", "RSL3", "ML162"]:
        sub_c = mel_ctrp.dropna(subset=[drug, "PatientID"])
        if drug == "ML210":
            # Also match exact manuscript n=42 (excluding Unknown BRAF) AND all 43
            sub_42 = sub_c[~sub_c["BRAF_status"].eq("Unknown")]
            res42 = run_strict_nested_cv(expr_sub, sub_42, drug, cv_specs)
            res42["endpoint"] = "ML210_manuscript_n42"
            cv_dfs.append(res42)
        cv_dfs.append(run_strict_nested_cv(expr_sub, sub_c, drug, cv_specs))
    cv_all = pd.concat(cv_dfs, ignore_index=True)
    cv_all.to_csv(OUT / "07_melanoma_strict_nested_CV.csv", index=False)

    # -----------------------------------------------------------------------
    # PART E: Cross-Lineage Killer Control (Baseline expression + Mediation + Stratified Melanoma vs Glioma)
    # -----------------------------------------------------------------------
    mg_raw = master_raw[master_raw["lineage_group"].isin(["Melanoma", "Glioma"])].copy()
    mg_z = master_z[master_z["lineage_group"].isin(["Melanoma", "Glioma"])].copy()

    # E1: Baseline absolute expression (log2 TPM+1) comparison Melanoma vs Glioma
    base_rows = []
    for feat in list(PANELS.keys()):
        a = mg_raw[mg_raw["lineage_group"] == "Melanoma"][feat].dropna()
        b = mg_raw[mg_raw["lineage_group"] == "Glioma"][feat].dropna()
        u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
        base_rows.append({
            "panel": feat, "n_mel": len(a), "n_gli": len(b),
            "mel_median_log2TPM": float(a.median()), "mel_mean_log2TPM": float(a.mean()), "mel_IQR": f"{a.quantile(0.25):.2f}-{a.quantile(0.75):.2f}",
            "gli_median_log2TPM": float(b.median()), "gli_mean_log2TPM": float(b.mean()), "gli_IQR": f"{b.quantile(0.25):.2f}-{b.quantile(0.75):.2f}",
            "diff_median_mel_minus_gli": float(a.median() - b.median()),
            "MW_p": float(p)
        })
    base_df = pd.DataFrame(base_rows)
    base_df["BH_q"] = bh(base_df["MW_p"])
    base_df.to_csv(OUT / "08_between_lineage_baseline_expression_rawLog2TPM.csv", index=False)

    # E2: Stratified Melanoma (by Melanin_Core5 tertiles/cutoffs & by MITF) vs Glioma
    mel_sub = mg_raw[mg_raw["lineage_group"] == "Melanoma"].copy()
    gli_sub = mg_raw[mg_raw["lineage_group"] == "Glioma"].copy()
    # Natural biological cutoff for Melanin_Core5 on log2(TPM+1): Amelanotic (<1.0), Intermediate (1-5), Pigmented (>=5) + tertiles
    mel_sub["melanin_tertile"] = pd.qcut(mel_sub["Melanin_Core5"], 3, labels=["Mel_Low_T1", "Mel_Mid_T2", "Mel_High_T3"])
    mel_sub["melanin_bio"] = pd.cut(mel_sub["Melanin_Core5"], [-1, 1.0, 5.0, 20.0], labels=["Mel_Amelanotic_<1", "Mel_Interm_1to5", "Mel_Pigmented_>=5"])
    mel_sub["lyso_tertile"] = pd.qcut(mel_sub["Lysosome_Core4"], 3, labels=["Lyso_Low_T1", "Lyso_Mid_T2", "Lyso_High_T3"])

    strat_rows = []
    for ep in ["GPX4_Chronos", "ML210", "RSL3", "ML162"]:
        g_vals = gli_sub[ep].dropna()
        strat_rows.append({
            "stratification": "Reference_Glioma", "group": "Diffuse_Glioma", "endpoint": ep,
            "n": len(g_vals), "median": float(g_vals.median()), "mean": float(g_vals.mean()),
            "IQR": f"{g_vals.quantile(0.25):.3f} to {g_vals.quantile(0.75):.3f}",
            "MW_p_vs_Glioma": 1.0
        })
        for strat_col in ["melanin_tertile", "melanin_bio", "lyso_tertile"]:
            for grp, gdf in mel_sub.groupby(strat_col, observed=False):
                vals = gdf[ep].dropna()
                if len(vals) < 3:
                    continue
                _, p = stats.mannwhitneyu(vals, g_vals, alternative="two-sided")
                strat_rows.append({
                    "stratification": strat_col, "group": str(grp), "endpoint": ep,
                    "n": len(vals), "median": float(vals.median()), "mean": float(vals.mean()),
                    "IQR": f"{vals.quantile(0.25):.3f} to {vals.quantile(0.75):.3f}",
                    "MW_p_vs_Glioma": float(p)
                })
    pd.DataFrame(strat_rows).to_csv(OUT / "09_melanoma_stratified_vs_glioma.csv", index=False)

    # E3: Between-lineage mediation regression (Melanoma + Glioma combined, n=129)
    mg_z["is_glioma"] = (mg_z["lineage_group"] == "Glioma").astype(float)
    mg_raw["is_glioma"] = (mg_raw["lineage_group"] == "Glioma").astype(float)
    # Attach ScreenLibrary if available from raw DepMap audit
    lib_audit_path = T / "DepMap_screen_library_audit.csv"
    if lib_audit_path.exists():
        la = pd.read_csv(lib_audit_path)
        id_col = la.columns[0]
        if "ModelID" in la.columns: id_col = "ModelID"
        lib_col = [c for c in la.columns if "lib" in c.lower() or "screen" in c.lower()]
        if lib_col:
            la_map = la.set_index(id_col)[lib_col[0]]
            mg_z["library"] = mg_z.index.map(la_map)
            mg_raw["library"] = mg_raw.index.map(la_map)

    med_rows = []
    base_mod = sm.OLS(mg_raw["GPX4_Chronos"], sm.add_constant(mg_raw["is_glioma"])).fit()
    base_beta = float(base_mod.params["is_glioma"])
    med_specs = [
        ("Unadjusted_Lineage_Only", []),
        ("Adj_Melanin_Core5", ["Melanin_Core5"]),
        ("Adj_Melanin_Enzymes3", ["Melanin_Enzymes3"]),
        ("Adj_Melanin_Extended", ["Melanin_Extended"]),
        ("Adj_Lysosome_Core4", ["Lysosome_Core4"]),
        ("Adj_Lysosome_CLEAR_Broad", ["Lysosome_CLEAR_Broad"]),
        ("Adj_CTNS", ["CTNS_Single"]),
        ("Adj_Cys_GSH_Core", ["Cys_GSH_Core"]),
        ("Adj_MITF_Single", ["MITF_Single"]),
        ("Adj_NonPigment_Identity", ["Melanocyte_NonPigment_NoMITF"]),
        ("Adj_AXL_Program", ["AXL_Program_Orig10"]),
        ("Adj_AXL_minus_MITF", ["AXL_minus_MITF_Orig"]),
        ("Adj_FSP1_AIFM2", ["FSP1_AIFM2_Single"]),
        ("Adj_PUFA_Sensitizer", ["PUFA_Sensitizer"]),
        ("Adj_Melanin5_plus_Lyso4_plus_CysGSH", ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core"]),
    ]
    for sname, covs in med_specs:
        cols = ["is_glioma"] + covs
        sub = mg_raw[["GPX4_Chronos", "PatientID"] + cols].dropna()
        X = sm.add_constant(sub[cols])
        m = sm.OLS(sub["GPX4_Chronos"], X).fit()
        m_cl = m.get_robustcov_results(cov_type="cluster", groups=sub["PatientID"].astype(str).to_numpy())
        b_gli = float(m.params["is_glioma"])
        p_gli = float(m_cl.pvalues[1])
        pct_explained = 100.0 * (1.0 - b_gli / base_beta)
        cov_p = float(m_cl.pvalues[2]) if len(covs) == 1 else np.nan
        cov_b = float(m.params[covs[0]]) if len(covs) == 1 else np.nan
        med_rows.append({
            "model": sname, "n": len(sub), "glioma_beta": b_gli, "glioma_p_cluster": p_gli,
            "pct_lineage_gap_explained": float(pct_explained),
            "mediator_beta_per_log2TPM": cov_b, "mediator_p_cluster": cov_p,
            "model_R2": float(m.rsquared), "model_adj_R2": float(m.rsquared_adj)
        })
    pd.DataFrame(med_rows).to_csv(OUT / "10_between_lineage_GPX4_mediation.csv", index=False)

    # -----------------------------------------------------------------------
    # PART F: Unbiased Genome-Wide Screen in Melanoma (n=65) for GPX4 Chronos & ML210
    # -----------------------------------------------------------------------
    print("=== Running genome-wide unbiased correlation screen in Melanoma (19,193 genes) ===")
    mel_ids = mel_z.index
    X_gw = expr_full.loc[mel_ids]
    y_gpx4 = mel_z.loc[mel_ids, "GPX4_Chronos"].to_numpy()
    mitf_v = expr_full.loc[mel_ids, "MITF"].to_numpy()
    axl_v = mel_z.loc[mel_ids, "AXL_Program_Orig10"].to_numpy()

    # Fast vectorized Spearman for all 19,193 genes
    rx_mat = np.apply_along_axis(stats.rankdata, 0, X_gw.to_numpy())
    ry = stats.rankdata(y_gpx4)
    rmitf = stats.rankdata(mitf_v)
    raxl = stats.rankdata(axl_v)

    def vec_corr(mat, vec):
        m0 = mat - mat.mean(axis=0, keepdims=True)
        v0 = vec - vec.mean()
        denom = np.sqrt((m0 * m0).sum(axis=0) * (v0 * v0).sum())
        return np.where(denom > 0, (m0 * v0[:, None]).sum(axis=0) / denom, np.nan)

    rho_gw = vec_corr(rx_mat, ry)
    # Partial Spearman controlling for MITF
    X_m = np.column_stack([np.ones(len(ry)), rmitf])
    ry_res_m = ry - X_m @ np.linalg.lstsq(X_m, ry, rcond=None)[0]
    rx_res_m = rx_mat - X_m @ np.linalg.lstsq(X_m, rx_mat, rcond=None)[0]
    prho_mitf = vec_corr(rx_res_m, ry_res_m)

    # Partial Spearman controlling for AXL_Program
    X_a = np.column_stack([np.ones(len(ry)), raxl])
    ry_res_a = ry - X_a @ np.linalg.lstsq(X_a, ry, rcond=None)[0]
    rx_res_a = rx_mat - X_a @ np.linalg.lstsq(X_a, rx_mat, rcond=None)[0]
    prho_axl = vec_corr(rx_res_a, ry_res_a)

    # Partial Spearman controlling for BOTH MITF and AXL_Program
    X_ma = np.column_stack([np.ones(len(ry)), rmitf, raxl])
    ry_res_ma = ry - X_ma @ np.linalg.lstsq(X_ma, ry, rcond=None)[0]
    rx_res_ma = rx_mat - X_ma @ np.linalg.lstsq(X_ma, rx_mat, rcond=None)[0]
    prho_both = vec_corr(rx_res_ma, ry_res_ma)

    gw_df = pd.DataFrame({
        "gene": X_gw.columns,
        "mean_log2TPM_mel": X_gw.mean(axis=0).to_numpy(),
        "sd_log2TPM_mel": X_gw.std(axis=0).to_numpy(),
        "rho_GPX4": rho_gw,
        "prho_GPX4_adj_MITF": prho_mitf,
        "prho_GPX4_adj_AXL": prho_axl,
        "prho_GPX4_adj_MITF_AXL": prho_both,
    }).dropna(subset=["rho_GPX4"])
    gw_df["rank_pos_resistance"] = gw_df["rho_GPX4"].rank(ascending=False).astype(int)
    gw_df["rank_neg_sensitivity"] = gw_df["rho_GPX4"].rank(ascending=True).astype(int)
    gw_df["rank_pos_adj_MITF"] = gw_df["prho_GPX4_adj_MITF"].rank(ascending=False).astype(int)
    gw_df["rank_pos_adj_MITF_AXL"] = gw_df["prho_GPX4_adj_MITF_AXL"].rank(ascending=False).astype(int)
    gw_df.sort_values("rho_GPX4", ascending=False).to_csv(OUT / "11_melanoma_genomewide_GPX4_correlations.csv.gz", index=False, compression="gzip")

    # Also save compact top-30 positive, top-30 negative, and candidate gene ranks
    cand_ranks = gw_df[gw_df["gene"].isin(SINGLE_GENES)].sort_values("rho_GPX4", ascending=False)
    cand_ranks.to_csv(OUT / "12_melanoma_candidate_gene_genomewide_ranks.csv", index=False)

    # -----------------------------------------------------------------------
    # CONCISE CONSOLE SUMMARY OF KEY FINDINGS
    # -----------------------------------------------------------------------
    print("\n================ KEY RESULTS SUMMARY ================")
    print("\n--- 1. Univariate Spearman (pan_z, model-level) vs GPX4_Chronos ---")
    key_feats = [
        "AXL_minus_MITF_Orig", "Melanin_Core5", "Melanin_Enzymes3", "Melanin_Extended",
        "Lysosome_Core4", "Lysosome_CLEAR_Broad", "CTNS_Single", "Lysosome_vATPase", "Lysosome_TFEB_TFE3",
        "Cys_GSH_Core", "GSH_Synth_Only", "xCT_Only", "Transsulfuration",
        "MITF_Single", "Melanocyte_NonPigment_NoMITF", "AXL_Program_Orig10",
        "FSP1_AIFM2_Single", "GPX4_Expr_Single", "PUFA_Sensitizer", "MFSD12_Single"
    ]
    piv = uni_df[(uni_df["scale"] == "pan_z") & (uni_df["feature"].isin(key_feats)) &
                 (uni_df["cohort"].isin(["Melanoma_all", "Melanoma_MITF_high", "Melanoma_ML210", "Melanoma_RSL3", "Melanoma_ML162", "Glioma_all", "Glioma_ML210", "PanCancer_NonMelanoma_LineageCentered"]))]
    print(piv.pivot(index="feature", columns="cohort", values="rho").loc[key_feats].round(3).to_string())

    print("\n--- 2. Melanoma Partial Spearman (pan_z, model-level) vs GPX4_Chronos & ML210 & RSL3 ---")
    p_piv = part_df[(part_df["scale"] == "pan_z") & (part_df["unit"] == "model") & (part_df["endpoint"].isin(["GPX4_Chronos", "ML210", "RSL3"]))]
    p_piv["val"] = p_piv.apply(lambda r: f"{r.partial_rho:+.3f} (p={r.partial_p:.2g})", axis=1)
    print(p_piv.pivot(index=["predictor", "adjusted_for"], columns="endpoint", values="val").to_string())

    print("\n--- 3. Melanoma Strict Nested Leave-One-Donor-Out CV (R2_global & Q2) ---")
    cv_piv = cv_all[cv_all["endpoint"].isin(["GPX4_Chronos", "ML210_manuscript_n42", "RSL3", "ML162"])].pivot(index="model", columns="endpoint", values="R2_global")
    print(cv_piv.sort_values("GPX4_Chronos", ascending=False).round(3).to_string())

    print("\n--- 4. Between-Lineage Baseline Expression (log2 TPM+1): Melanoma vs Glioma ---")
    print(base_df[base_df["panel"].isin(["Melanin_Core5","Melanin_Enzymes3","Lysosome_Core4","Lysosome_CLEAR_Broad","CTNS_Single","Cys_GSH_Core","MITF_Single","AXL_Program_Orig10","FSP1_AIFM2_Single","GPX4_Expr_Single"])][["panel","mel_median_log2TPM","gli_median_log2TPM","diff_median_mel_minus_gli","MW_p"]].to_string(index=False))

    print("\n--- 5. Between-Lineage GPX4 Gap Mediation (Glioma vs Melanoma, n=129) ---")
    print(pd.read_csv(OUT / "10_between_lineage_GPX4_mediation.csv")[["model","glioma_beta","glioma_p_cluster","pct_lineage_gap_explained","model_R2"]].to_string(index=False))

    print("\n--- 6. Melanoma Stratified by Melanin vs Diffuse Glioma (GPX4_Chronos & ML210) ---")
    st = pd.read_csv(OUT / "09_melanoma_stratified_vs_glioma.csv")
    print(st[st["endpoint"].isin(["GPX4_Chronos","ML210"])].to_string(index=False))

    print("\n--- 7. Top 20 Positive (Resistance) & Top 15 Negative (Sensitivity) Genes Genome-Wide in Melanoma vs GPX4 ---")
    print("TOP POSITIVE (higher expr -> MORE GPX4-resistant / less negative Chronos):")
    print(gw_df.sort_values("rho_GPX4", ascending=False).head(20)[["gene","mean_log2TPM_mel","rho_GPX4","prho_GPX4_adj_MITF","prho_GPX4_adj_MITF_AXL"]].to_string(index=False))
    print("\nTOP NEGATIVE (higher expr -> MORE GPX4-dependent / more negative Chronos):")
    print(gw_df.sort_values("rho_GPX4", ascending=True).head(15)[["gene","mean_log2TPM_mel","rho_GPX4","prho_GPX4_adj_MITF","prho_GPX4_adj_MITF_AXL"]].to_string(index=False))
    print("\nCANDIDATE GENES GENOME-WIDE RANKS (out of", len(gw_df), "genes):")
    print(cand_ranks[["gene","mean_log2TPM_mel","rho_GPX4","rank_pos_resistance","prho_GPX4_adj_MITF","rank_pos_adj_MITF","prho_GPX4_adj_MITF_AXL"]].to_string(index=False))

if __name__ == "__main__":
    main()
