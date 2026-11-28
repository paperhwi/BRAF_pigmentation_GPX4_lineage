"""
FSP1 (AIFM2) vs GPX4 specificity analysis (plus GCH1, DHODH, SLC7A11 comparators).
Addresses Palma et al. (Nature 2025) & Wu et al. (Nature 2025):
Is the cross-lineage / dedifferentiation vulnerability GPX4-specific or shared across ferroptosis defenses?
Checks CRISPR dependency, RNA expression, pan-cancer ranks, CTRP drug sensitivity, and treatment dynamics.
"""
from pathlib import Path
import sys, os, warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
import statsmodels.api as sm

OUT = Path(__file__).resolve().parent
T = ROOT / "reanalysis_20261110/tables"
D = ROOT / "reanalysis_20261110/data/depmap24Q4"

SEED = 20261120
rng = np.random.default_rng(SEED)

def hl(a, b):
    return float(np.median(np.asarray(a)[:, None] - np.asarray(b)[None, :]))

def diffstats(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
    ab = rng.choice(a, (5000, len(a)))
    bb = rng.choice(b, (5000, len(b)))
    hls = np.array([np.median(x[:, None] - y[None, :]) for x, y in zip(ab, bb)])
    return {
        "n_glioma": len(a), "n_melanoma": len(b),
        "glioma_median": float(np.median(a)), "melanoma_median": float(np.median(b)),
        "HL_glioma_minus_melanoma": hl(a, b),
        "HL_CI_low": float(np.percentile(hls, 2.5)), "HL_CI_high": float(np.percentile(hls, 97.5)),
        "MW_p": float(p),
    }

def main():
    models = pd.read_csv(T / "official_DepMap_measured_models.csv", index_col=0)
    genes = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH", "TXNRD1", "GSR", "GCLC"]
    crispr = pd.read_csv(
        D / "CRISPRGeneEffect.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in genes,
        index_col=0,
    )
    crispr.columns = [c.split(" (")[0] for c in crispr.columns]
    expr = pd.read_csv(
        D / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in genes,
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]

    # Load master_z from script 01 if already generated; otherwise join basic state
    master_z_path = OUT / "master_depmap_scores_panZ.csv"
    df = models[["PatientID", "CellLineName", "OncotreeLineage", "OncotreePrimaryDisease", "BRAF_status", "lineage_group"]].join(
        crispr.add_suffix("_Chronos"), how="left"
    ).join(expr.add_suffix("_Expr"), how="left")

    # 1. Between-lineage comparison (Glioma vs Melanoma) for BOTH CRISPR dependency and RNA expression
    bt_rows = []
    for g in ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH"]:
        for kind, suf in [("CRISPR_Chronos", "_Chronos"), ("RNA_log2TPMp1", "_Expr")]:
            col = g + suf
            for unit in ["model", "donor_median"]:
                sub = df[df["lineage_group"].isin(["Glioma", "Melanoma"])][["lineage_group", "PatientID", col]].dropna()
                if unit == "donor_median":
                    sub = sub.groupby(["PatientID", "lineage_group"], as_index=False)[col].median()
                a = sub[sub["lineage_group"] == "Glioma"][col]
                b = sub[sub["lineage_group"] == "Melanoma"][col]
                bt_rows.append({"gene": g, "modality": kind, "unit": unit, **diffstats(a, b)})
    bt_df = pd.DataFrame(bt_rows)
    bt_df.to_csv(OUT / "21_ferroptosis_defense_lineage_comparison_GPX4_vs_AIFM2.csv", index=False)

    # 2. Pan-cancer Oncotree ranking for AIFM2_Chronos and AIFM2_Expr alongside GPX4_Chronos
    pc = df.groupby("OncotreeLineage").agg(
        n=("GPX4_Chronos", "count"),
        GPX4_Chronos_med=("GPX4_Chronos", "median"),
        AIFM2_Chronos_med=("AIFM2_Chronos", "median"),
        AIFM2_Chronos_min=("AIFM2_Chronos", "min"),
        AIFM2_Expr_med=("AIFM2_Expr", "median"),
        GPX4_Expr_med=("GPX4_Expr", "median"),
    ).reset_index()
    pc = pc[pc["n"] >= 10].copy()
    pc["GPX4_dep_rank"] = pc["GPX4_Chronos_med"].rank(ascending=True).astype(int)
    pc["AIFM2_dep_rank"] = pc["AIFM2_Chronos_med"].rank(ascending=True).astype(int)
    pc["AIFM2_expr_rank_high"] = pc["AIFM2_Expr_med"].rank(ascending=False).astype(int)
    pc.sort_values("GPX4_dep_rank").to_csv(OUT / "22_pancancer_GPX4_vs_AIFM2_ranks.csv", index=False)

    # 3. Within-Melanoma, Within-Glioma, and Pan-Cancer correlations of AIFM2 (Chronos & Expr)
    #    with GPX4_Chronos, CTRP drugs, and mechanistic axes
    if master_z_path.exists():
        mz = pd.read_csv(master_z_path, index_col=0)
        # Ensure AIFM2_Expr and AIFM2_Chronos are present
        if "AIFM2_Expr" not in mz.columns:
            mz = mz.join(expr[["AIFM2", "GCH1", "DHODH"]].add_suffix("_Expr"))
        corr_rows = []
        axes = [
            "AXL_minus_MITF_Orig", "Melanin_Core5", "Melanin_Enzymes3",
            "Lysosome_Core4", "Lysosome_CLEAR_Broad", "CTNS_Single",
            "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10",
            "GPX4_Chronos", "ML210", "RSL3", "ML162", "erastin",
            "AIFM2_Chronos", "AIFM2_Expr", "GCH1_Expr", "DHODH_Expr"
        ]
        for coh_name, sub in [
            ("Melanoma", mz[mz["lineage_group"] == "Melanoma"]),
            ("Glioma", mz[mz["lineage_group"] == "Glioma"]),
            ("PanCancer_All", mz),
            ("PanCancer_NonMelanoma", mz[mz["OncotreeLineage"] != "Skin"]),
        ]:
            for target in ["AIFM2_Chronos", "AIFM2_Expr", "GCH1_Chronos", "DHODH_Chronos"]:
                if target not in sub.columns:
                    continue
                for feat in axes:
                    if feat not in sub.columns or feat == target:
                        continue
                    tmp = sub[[target, feat]].dropna()
                    if len(tmp) < 10 or tmp[target].std() == 0 or tmp[feat].std() == 0:
                        continue
                    r, p = stats.spearmanr(tmp[target], tmp[feat])
                    corr_rows.append({
                        "cohort": coh_name, "target": target, "feature": feat,
                        "n": len(tmp), "rho": float(r), "p": float(p)
                    })
        corr_df = pd.DataFrame(corr_rows)
        corr_df.to_csv(OUT / "23_AIFM2_correlations_within_and_pancancer.csv", index=False)

        # 4. Critical check: Does AIFM2_Expr buffer GPX4 dependency across melanoma/glioma/pancancer,
        #    and does Melanin / AXL-MITF survive adjusting for AIFM2_Expr?
        #    Also check GPX4 vs AIFM2 synthetic-buffer / joint vulnerability!
        mel = mz[mz["lineage_group"] == "Melanoma"].dropna(subset=["GPX4_Chronos", "AIFM2_Expr", "Melanin_Core5", "AXL_minus_MITF_Orig", "Lysosome_Core4"]).copy()
        gli = mz[mz["lineage_group"] == "Glioma"].dropna(subset=["GPX4_Chronos", "AIFM2_Expr", "Lysosome_Core4"]).copy()
        print("\n================ FSP1 (AIFM2) vs GPX4 SPECIFICITY ================")
        print("\n--- 1. Glioma vs Melanoma: CRISPR Dependency & RNA Expression ---")
        print(bt_df[bt_df["unit"] == "model"][["gene","modality","n_glioma","glioma_median","n_melanoma","melanoma_median","HL_glioma_minus_melanoma","MW_p"]].to_string(index=False))

        print("\n--- 2. Pan-Cancer Ranks (CNS/Brain, Skin, Lung, Top 5 GPX4-dep, Top 5 AIFM2-dep) ---")
        sel_pc = pc[pc["OncotreeLineage"].isin(["CNS/Brain", "Skin", "Lung", "Peripheral Nervous System", "Lymphoid", "Myeloid", "Kidney", "Bowel"])].sort_values("GPX4_dep_rank")
        print(sel_pc[["OncotreeLineage","n","GPX4_Chronos_med","GPX4_dep_rank","AIFM2_Chronos_med","AIFM2_dep_rank","AIFM2_Expr_med","AIFM2_expr_rank_high"]].round(3).to_string(index=False))

        print("\n--- 3. AIFM2_Chronos & AIFM2_Expr Correlations in Melanoma, Glioma, Pan-Cancer ---")
        cshow = corr_df[(corr_df["target"].isin(["AIFM2_Chronos", "AIFM2_Expr"])) & (corr_df["feature"].isin(["GPX4_Chronos","ML210","RSL3","ML162","AXL_minus_MITF_Orig","Melanin_Core5","Lysosome_Core4","Cys_GSH_Core","MITF_Single","AIFM2_Expr","AIFM2_Chronos"]))]
        cshow["val"] = cshow.apply(lambda r: f"{r.rho:+.3f} (p={r.p:.2g})", axis=1)
        print(cshow.pivot(index="feature", columns=["cohort", "target"], values="val").to_string())

        # Check joint OLS in Melanoma: GPX4_Chronos ~ Melanin_Core5 + AIFM2_Expr + Lysosome_Core4 + AXL_Program
        for ep in ["GPX4_Chronos", "ML210", "RSL3"]:
            sub_e = mz[mz["lineage_group"] == "Melanoma"].dropna(subset=[ep, "AXL_minus_MITF_Orig", "Melanin_Core5", "AIFM2_Expr", "Lysosome_Core4"])
            X = sub_e[["AXL_minus_MITF_Orig", "AIFM2_Expr"]].copy()
            X = (X - X.mean()) / X.std()
            mod = sm.OLS(sub_e[ep], sm.add_constant(X)).fit()
            print(f"\nMelanoma OLS {ep} ~ AXL_minus_MITF + AIFM2_Expr (n={len(sub_e)}, R2={mod.rsquared:.3f}):")
            for k in ["AXL_minus_MITF_Orig", "AIFM2_Expr"]:
                print(f"  {k}: beta_std={mod.params[k]:+.3f}, p={mod.pvalues[k]:.3g}")
        # Check Glioma: GPX4_Chronos ~ AIFM2_Expr
        for ep in ["GPX4_Chronos", "ML210", "RSL3"]:
            sub_g = mz[mz["lineage_group"] == "Glioma"].dropna(subset=[ep, "AIFM2_Expr"])
            r, p = stats.spearmanr(sub_g["AIFM2_Expr"], sub_g[ep])
            print(f"Glioma Spearman {ep} vs AIFM2_Expr (n={len(sub_g)}): rho={r:+.3f}, p={p:.3g}")

        # Check fraction of models strongly dependent on AIFM2 (Chronos < -0.5) vs GPX4 (Chronos < -0.5)
        for lin in ["Glioma", "Melanoma"]:
            sl = df[df["lineage_group"] == lin]
            print(f"{lin}: GPX4 Chronos < -0.5: {(sl['GPX4_Chronos'] < -0.5).sum()}/{sl['GPX4_Chronos'].notna().sum()} "
                  f"({100*(sl['GPX4_Chronos'] < -0.5).mean():.1f}%); "
                  f"AIFM2 Chronos < -0.5: {(sl['AIFM2_Chronos'] < -0.5).sum()}/{sl['AIFM2_Chronos'].notna().sum()} "
                  f"({100*(sl['AIFM2_Chronos'] < -0.5).mean():.1f}%); "
                  f"AIFM2 Chronos < -0.25: {(sl['AIFM2_Chronos'] < -0.25).sum()}/{sl['AIFM2_Chronos'].notna().sum()}")

if __name__ == "__main__":
    main()
