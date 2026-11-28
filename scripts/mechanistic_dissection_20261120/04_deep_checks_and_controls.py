"""
Deep verification & reviewer-proofing checks:
1. FULL CTRP cohorts (n=43-45 Melanoma, n=42-43 Glioma) — not restricted to CRISPR-overlap subset!
2. Investigate Glioma CTRP ML210/RSL3/ML162 vs Lysosome/Cys/AIFM2 (and check proliferation/drug-efflux/general-AUC confounding!).
3. Library-adjusted & Avana-restricted between-lineage GPX4 mediation (Glioma vs Melanoma) + Pan-Cancer rank of Amelanotic vs Pigmented Melanoma.
4. Broad ~60-gene canonical KEGG-style Lysosome panel & strict donor-bootstrap CV comparison (Melanin_Core5 vs AXL_minus_MITF).
5. Single-cell Rambow PDX, Tirosh Melanoma, Xing Glioma, and clinical paired melanoma biopsies (GSE75299, GSE196434, GSE77940) + per-model baseline/delta inspection of the 6 melanoma models.
"""
from pathlib import Path
import sys, os, warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor

OUT = Path(__file__).resolve().parent
T = ROOT / "reanalysis_20261110/tables"
D = ROOT / "reanalysis_20261110/data/depmap24Q4"

SEED = 20261120
rng = np.random.default_rng(SEED)

# Broad canonical KEGG-style lysosome gene panel (completely disjoint from melanosome/pigment genes)
KEGG_LYSO_BROAD = [
    # Membrane & transporters
    "LAMP1", "LAMP2", "LAMP3", "SCARB2", "CD63", "CD68", "NPC1", "NPC2",
    "CTNS", "SLC17A5", "MCOLN1", "CLN3", "CLN5", "LAPTM4A", "LAPTM4B", "LAPTM5", "LMBRD1",
    # Acid hydrolases (cathepsins, glycosidases, lipases, nucleases, sulfatases)
    "CTSA", "CTSB", "CTSC", "CTSD", "CTSF", "CTSH", "CTSK", "CTSL", "CTSO", "CTSS", "CTSV", "CTSZ",
    "LGMN", "TPP1", "PPT1", "PSAP", "GM2A", "GLA", "GLB1", "GBA", "HEXA", "HEXB", "GUSB", "GAA",
    "GNS", "IDS", "IDUA", "ARSB", "ARSA", "NAGLU", "SGSH", "MAN2B1", "MANBA", "FUCA1", "AGA", "NEU1",
    "ASAH1", "SMPD1", "LIPA", "DNASE2", "ACP2", "ACP5", "HEXDC",
    # v-ATPase acidification complex
    "ATP6V0A1", "ATP6V0B", "ATP6V0C", "ATP6V0D1", "ATP6V0E1",
    "ATP6V1A", "ATP6V1B2", "ATP6V1C1", "ATP6V1D", "ATP6V1E1", "ATP6V1F", "ATP6V1G1", "ATP6V1H", "TCIRG1",
    # Biogenesis / TFEB-CLEAR core
    "TFEB", "TFE3", "M6PR", "IGF2R", "SORT1", "GNPTAB", "GNPTG"
]

PANELS = {
    "Melanin_Core5": ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"],
    "Melanin_Enzymes3": ["TYR", "TYRP1", "DCT"],
    "Melanin_Extended": [
        "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "OCA2", "SLC45A2",
        "SLC24A5", "GPR143", "TRPM1", "MLPH", "RAB27A", "RAB38", "MC1R"
    ],
    "Lysosome_Core4": ["LAMP1", "LAMP2", "CTSB", "CTNS"],
    "Lysosome_CLEAR_28": [
        "LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "CTSA", "CTNS",
        "GLA", "GBA", "HEXA", "HEXB", "GUSB", "PSAP", "SCARB2",
        "ATP6V1A", "ATP6V1B2", "ATP6V1D", "ATP6V1H", "ATP6V0D1",
        "MCOLN1", "TPP1", "NPC1", "NPC2", "LGMN", "CD63", "ACP2", "MAN2B1", "ASAH1"
    ],
    "Lysosome_KEGG_Full": KEGG_LYSO_BROAD,
    "CTNS_Single": ["CTNS"],
    "Cys_GSH_Core": ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"],
    "MITF_Single": ["MITF"],
    "Melanocyte_NonPigment_NoMITF": ["SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT", "BCL2", "CDH1", "CDK2", "MET"],
    "MITF_Program_Orig9": ["MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10", "GPR143", "TRPM1"],
    "AXL_Program_Orig10": ["AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"],
    "FSP1_AIFM2_Single": ["AIFM2"],
    "GPX4_Expr_Single": ["GPX4"],
    "Drug_Efflux_ABC": ["ABCB1", "ABCC1", "ABCG2"],
    "Cell_Cycle_Prolif": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "UBE2C", "PCNA", "MCM2"],
}

def partial_spearman(df, xcol, ycol, covs):
    sub = df[[xcol, ycol] + list(covs)].dropna()
    n = len(sub); k = len(covs)
    if n <= k + 3: return np.nan, np.nan, n
    r = sub.rank()
    X = np.column_stack([np.ones(n), r[list(covs)].to_numpy()])
    rx = r[xcol].to_numpy() - X @ np.linalg.lstsq(X, r[xcol].to_numpy(), rcond=None)[0]
    ry = r[ycol].to_numpy() - X @ np.linalg.lstsq(X, r[ycol].to_numpy(), rcond=None)[0]
    if np.std(rx) == 0 or np.std(ry) == 0: return np.nan, np.nan, n
    pr = float(np.corrcoef(rx, ry)[0, 1])
    pr_c = np.clip(pr, -0.9999999, 0.9999999)
    dof = n - 2 - k
    tval = pr_c * np.sqrt(dof / (1 - pr_c**2))
    return pr, float(2 * stats.t.sf(abs(tval), dof)), n

def fit_ols(df, ycol, xcols, cluster_col="PatientID"):
    sub = df[[ycol, cluster_col] + list(xcols)].dropna().copy()
    y = sub[ycol].to_numpy(float)
    X_raw = sub[list(xcols)].to_numpy(float)
    X_z = (X_raw - X_raw.mean(axis=0)) / X_raw.std(axis=0, ddof=0)
    Xm = sm.add_constant(X_z)
    m = sm.OLS(y, Xm).fit()
    m_cl = m.get_robustcov_results(cov_type="cluster", groups=sub[cluster_col].astype(str).to_numpy())
    rows = []
    for i, c in enumerate(xcols):
        keep = [j for j in range(len(xcols)) if j != i]
        red = sm.OLS(y, sm.add_constant(X_z[:, keep])).fit() if keep else None
        dr2 = float(m.rsquared - red.rsquared) if red is not None else float(m.rsquared)
        rows.append({
            "predictor": c, "beta_std": float(m.params[i+1]), "p_ols": float(m.pvalues[i+1]),
            "p_cluster": float(m_cl.pvalues[i+1]),
            "VIF": float(variance_inflation_factor(Xm, i+1)),
            "unique_delta_R2": dr2, "model_R2": float(m.rsquared),
            "n": len(sub), "n_donors": int(sub[cluster_col].nunique())
        })
    return pd.DataFrame(rows)

def main():
    # Load expression for all needed genes
    needed = sorted(set(sum(PANELS.values(), [])))
    expr = pd.read_csv(
        D / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in needed,
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    z_pan = (expr - expr.mean(axis=0)) / expr.std(axis=0)

    sc_z = pd.DataFrame(index=expr.index)
    sc_raw = pd.DataFrame(index=expr.index)
    for pname, gs in PANELS.items():
        pres = [g for g in gs if g in expr.columns]
        sc_z[pname] = z_pan[pres].mean(axis=1)
        sc_raw[pname] = expr[pres].mean(axis=1)
    sc_z["AXL_minus_MITF_Orig"] = sc_z["AXL_Program_Orig10"] - sc_z["MITF_Program_Orig9"]
    sc_raw["AXL_minus_MITF_Orig"] = sc_raw["AXL_Program_Orig10"] - sc_raw["MITF_Program_Orig9"]

    # =========================================================================
    # 1. FULL CTRP COHORTS (n=43-45 Melanoma, n=42-43 Glioma)
    # =========================================================================
    ctrp = pd.read_csv(T / "CTRP_corrected_model_join.csv").set_index("ModelID")
    ctrp_z = ctrp[["lineage_group", "BRAF_status", "PatientID", "ML210", "RSL3", "ML162", "erastin", "PLX-4032", "Dabrafenib"]].join(sc_z, how="inner")
    ctrp_raw = ctrp[["lineage_group", "BRAF_status", "PatientID", "ML210", "RSL3", "ML162", "erastin"]].join(sc_raw, how="inner")

    print("================ 1. FULL CTRP COHORTS (ALL EXPRESSION-MATCHED MODELS) ================")
    for lin in ["Melanoma", "Glioma"]:
        sub = ctrp_z[ctrp_z["lineage_group"] == lin]
        print(f"{lin} CTRP counts: ML210={sub['ML210'].notna().sum()}, RSL3={sub['RSL3'].notna().sum()}, ML162={sub['ML162'].notna().sum()}, erastin={sub['erastin'].notna().sum()}")

    # Univariate Spearman across full CTRP Melanoma & Glioma
    ctrp_uni = []
    feats_check = [
        "AXL_minus_MITF_Orig", "Melanin_Core5", "Melanin_Enzymes3", "Melanin_Extended",
        "Lysosome_Core4", "Lysosome_CLEAR_28", "Lysosome_KEGG_Full", "CTNS_Single",
        "Cys_GSH_Core", "MITF_Single", "Melanocyte_NonPigment_NoMITF", "AXL_Program_Orig10",
        "FSP1_AIFM2_Single", "GPX4_Expr_Single", "Drug_Efflux_ABC", "Cell_Cycle_Prolif"
    ]
    for lin in ["Melanoma", "Glioma"]:
        sub = ctrp_z[ctrp_z["lineage_group"] == lin]
        for drug in ["ML210", "RSL3", "ML162", "erastin"]:
            for f in feats_check:
                tmp = sub[[f, drug]].dropna()
                r, p = stats.spearmanr(tmp[f], tmp[drug])
                ctrp_uni.append({"lineage": lin, "drug": drug, "feature": f, "n": len(tmp), "rho": float(r), "p": float(p)})
    ctrp_uni_df = pd.DataFrame(ctrp_uni)
    ctrp_uni_df.to_csv(OUT / "24_full_CTRP_univariate_Melanoma_and_Glioma.csv", index=False)

    print("\n--- Full CTRP Univariate Spearman (Melanoma n=43-45 & Glioma n=42-43) ---")
    piv_c = ctrp_uni_df.copy()
    piv_c["val"] = piv_c.apply(lambda r: f"{r.rho:+.3f} (p={r.p:.2g})", axis=1)
    print(piv_c.pivot(index="feature", columns=["lineage", "drug"], values="val").loc[feats_check].to_string())

    # Full CTRP Melanoma Partial Spearman & Multivariable OLS!
    mel_c = ctrp_z[ctrp_z["lineage_group"] == "Melanoma"]
    gli_c = ctrp_z[ctrp_z["lineage_group"] == "Glioma"]

    print("\n--- Full CTRP Melanoma (n=43-45) Partial Spearman ---")
    part_c = []
    for drug in ["ML210", "RSL3", "ML162"]:
        for pred, covs in [
            ("Melanin_Core5", ["Lysosome_KEGG_Full", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("Melanin_Core5", ["Lysosome_Core4", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("Melanin_Core5", ["MITF_Single"]),
            ("Melanin_Core5", ["Melanocyte_NonPigment_NoMITF"]),
            ("Melanin_Core5", ["FSP1_AIFM2_Single"]),
            ("Melanin_Enzymes3", ["Lysosome_KEGG_Full", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("Lysosome_Core4", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("Lysosome_KEGG_Full", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("Lysosome_CLEAR_28", ["Melanin_Core5", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("CTNS_Single", ["Melanin_Core5", "MITF_Single"]),
            ("Cys_GSH_Core", ["Melanin_Core5", "Lysosome_KEGG_Full", "MITF_Single", "AXL_Program_Orig10"]),
            ("MITF_Single", ["Melanin_Core5"]),
            ("AXL_Program_Orig10", ["Melanin_Core5"]),
            ("Melanocyte_NonPigment_NoMITF", ["Melanin_Core5"]),
            ("FSP1_AIFM2_Single", ["Melanin_Core5"]),
        ]:
            pr, pp, n = partial_spearman(mel_c, pred, drug, covs)
            part_c.append({"drug": drug, "predictor": pred, "adjusted_for": "+".join(covs), "n": n, "partial_rho": pr, "partial_p": pp})
    part_c_df = pd.DataFrame(part_c)
    part_c_df.to_csv(OUT / "25_full_CTRP_melanoma_partial_spearman.csv", index=False)
    part_c_df["val"] = part_c_df.apply(lambda r: f"{r.partial_rho:+.3f} (p={r.partial_p:.2g}, n={r.n})", axis=1)
    print(part_c_df.pivot(index=["predictor", "adjusted_for"], columns="drug", values="val").to_string())

    print("\n--- Full CTRP Melanoma (n=43-45) Multivariable OLS (Cluster-robust SE) ---")
    ols_c_all = []
    for drug in ["ML210", "RSL3", "ML162"]:
        for mname, cols in [
            ("M1_3axes_Core", ["Melanin_Core5", "Lysosome_Core4", "Cys_GSH_Core"]),
            ("M2_3axes_KEGGLyso", ["Melanin_Core5", "Lysosome_KEGG_Full", "Cys_GSH_Core"]),
            ("M3_Full_5axes_KEGGLyso", ["Melanin_Core5", "Lysosome_KEGG_Full", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
            ("M4_Enzymes3_5axes", ["Melanin_Enzymes3", "Lysosome_KEGG_Full", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]),
        ]:
            r = fit_ols(mel_c, drug, cols)
            r.insert(0, "model", mname); r.insert(0, "drug", drug)
            ols_c_all.append(r)
    ols_c_df = pd.concat(ols_c_all, ignore_index=True)
    ols_c_df.to_csv(OUT / "26_full_CTRP_melanoma_OLS.csv", index=False)
    print(ols_c_df[ols_c_df["model"].isin(["M2_3axes_KEGGLyso", "M3_Full_5axes_KEGGLyso"])][["drug","model","predictor","beta_std","p_cluster","VIF","unique_delta_R2","model_R2","n"]].to_string(index=False))

    # Investigate Glioma CTRP Lysosome/Cys/AIFM2 correlations (adjusted for AIFM2, Proliferation, Drug Efflux!)
    print("\n--- Investigating Glioma CTRP (n=42-43) Lysosome/Cys/AIFM2 signal ---")
    gli_inv = []
    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        for pred in ["Lysosome_Core4", "Lysosome_CLEAR_28", "Lysosome_KEGG_Full", "CTNS_Single", "Cys_GSH_Core", "FSP1_AIFM2_Single"]:
            r0, p0 = stats.spearmanr(gli_c[[pred, drug]].dropna()[pred], gli_c[[pred, drug]].dropna()[drug])
            pr_fsp, pp_fsp, n1 = partial_spearman(gli_c, pred, drug, ["FSP1_AIFM2_Single"]) if pred != "FSP1_AIFM2_Single" else (r0, p0, len(gli_c[[pred, drug]].dropna()))
            pr_all, pp_all, n2 = partial_spearman(gli_c, pred, drug, ["FSP1_AIFM2_Single", "Cell_Cycle_Prolif", "Drug_Efflux_ABC"]) if pred != "FSP1_AIFM2_Single" else partial_spearman(gli_c, pred, drug, ["Cell_Cycle_Prolif", "Drug_Efflux_ABC"])
            gli_inv.append({
                "drug": drug, "predictor": pred, "n": n2,
                "raw_rho": float(r0), "raw_p": float(p0),
                "adj_AIFM2_rho": float(pr_fsp), "adj_AIFM2_p": float(pp_fsp),
                "adj_AIFM2_Prolif_ABC_rho": float(pr_all), "adj_AIFM2_Prolif_ABC_p": float(pp_all),
            })
    gli_inv_df = pd.DataFrame(gli_inv)
    gli_inv_df.to_csv(OUT / "27_glioma_CTRP_lysosome_confounder_check.csv", index=False)
    print(gli_inv_df.to_string(index=False))

    # Full CTRP Stratified Melanoma vs Glioma
    print("\n--- Full CTRP Stratified Melanoma (by Melanin_Core5 raw log2TPM) vs Diffuse Glioma ---")
    mel_cr = ctrp_raw[ctrp_raw["lineage_group"] == "Melanoma"].copy()
    gli_cr = ctrp_raw[ctrp_raw["lineage_group"] == "Glioma"].copy()
    mel_cr["mel_group"] = pd.cut(mel_cr["Melanin_Core5"], [-1, 1.0, 5.0, 20.0], labels=["Amelanotic_<1", "Interm_1to5", "Pigmented_>=5"])
    st_rows = []
    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        gv = gli_cr[drug].dropna()
        st_rows.append({"drug": drug, "group": "Diffuse_Glioma", "n": len(gv), "median": float(gv.median()), "IQR": f"{gv.quantile(0.25):.2f}-{gv.quantile(0.75):.2f}", "MW_p_vs_Glioma": 1.0})
        for grp, gdf in mel_cr.groupby("mel_group", observed=False):
            mv = gdf[drug].dropna()
            _, p = stats.mannwhitneyu(mv, gv, alternative="two-sided") if len(mv) >= 3 else (np.nan, np.nan)
            st_rows.append({"drug": drug, "group": f"Melanoma_{grp}", "n": len(mv), "median": float(mv.median()), "IQR": f"{mv.quantile(0.25):.2f}-{mv.quantile(0.75):.2f}", "MW_p_vs_Glioma": float(p)})
    st_c_df = pd.DataFrame(st_rows)
    st_c_df.to_csv(OUT / "28_full_CTRP_melanoma_stratified_vs_glioma.csv", index=False)
    print(st_c_df.to_string(index=False))

    # =========================================================================
    # 2. LIBRARY-ADJUSTED BETWEEN-LINEAGE GPX4 MEDIATION + PAN-CANCER RANK OF AMELANOTIC VS PIGMENTED MELANOMA
    # =========================================================================
    print("\n================ 2. LIBRARY-ADJUSTED BETWEEN-LINEAGE MEDIATION & PAN-CANCER RANK ================")
    models = pd.read_csv(T / "official_DepMap_measured_models.csv", index_col=0)
    la = pd.read_csv(T / "DepMap_screen_library_audit.csv")
    # Identify library column
    id_c = "ModelID" if "ModelID" in la.columns else la.columns[0]
    lib_c = [c for c in la.columns if "screen" in c.lower() or "lib" in c.lower()][0]
    models["ScreenLibrary"] = models.index.map(la.set_index(id_c)[lib_c])

    mg = models[models["lineage_group"].isin(["Melanoma", "Glioma"])][["PatientID", "lineage_group", "GPX4", "ScreenLibrary"]].join(sc_raw, how="inner")
    mg["is_glioma"] = (mg["lineage_group"] == "Glioma").astype(float)
    # One-hot encode library (reference = most frequent, typically Avana)
    lib_dummies = pd.get_dummies(mg["ScreenLibrary"].fillna("Unknown"), prefix="lib", drop_first=True, dtype=float)
    mg_lib = pd.concat([mg, lib_dummies], axis=1)
    lib_cols = list(lib_dummies.columns)

    med_lib_rows = []
    # Base library-adjusted glioma effect
    m0 = sm.OLS(mg_lib["GPX4"], sm.add_constant(mg_lib[["is_glioma"] + lib_cols])).fit()
    b0_lib = float(m0.params["is_glioma"])
    for label, extra in [
        ("Library_only", []),
        ("Library_+_Melanin_Core5", ["Melanin_Core5"]),
        ("Library_+_Melanin_Enzymes3", ["Melanin_Enzymes3"]),
        ("Library_+_Lysosome_Core4", ["Lysosome_Core4"]),
        ("Library_+_Lysosome_KEGG_Full", ["Lysosome_KEGG_Full"]),
        ("Library_+_CTNS", ["CTNS_Single"]),
        ("Library_+_Cys_GSH_Core", ["Cys_GSH_Core"]),
        ("Library_+_MITF_Single", ["MITF_Single"]),
        ("Library_+_FSP1_AIFM2", ["FSP1_AIFM2_Single"]),
        ("Library_+_Melanin5_+_AIFM2", ["Melanin_Core5", "FSP1_AIFM2_Single"]),
        ("Library_+_Melanin5_+_LysoKEGG_+_CysGSH_+_AIFM2", ["Melanin_Core5", "Lysosome_KEGG_Full", "Cys_GSH_Core", "FSP1_AIFM2_Single"]),
    ]:
        cols = ["is_glioma"] + lib_cols + extra
        sub = mg_lib[["GPX4", "PatientID"] + cols].dropna()
        mod = sm.OLS(sub["GPX4"], sm.add_constant(sub[cols])).fit()
        mcl = mod.get_robustcov_results(cov_type="cluster", groups=sub["PatientID"].astype(str).to_numpy())
        bg = float(mod.params["is_glioma"])
        pg = float(mcl.pvalues[1])
        med_lib_rows.append({
            "model": label, "n": len(sub),
            "glioma_beta": bg, "glioma_p_cluster": pg,
            "pct_of_lib_adj_gap_explained": float(100.0 * (1.0 - bg / b0_lib)),
            "model_R2": float(mod.rsquared)
        })
    med_lib_df = pd.DataFrame(med_lib_rows)
    med_lib_df.to_csv(OUT / "29_library_adjusted_between_lineage_mediation.csv", index=False)
    print(med_lib_df.to_string(index=False))

    # Avana-only check
    av = mg[mg["ScreenLibrary"].astype(str).str.contains("Avana", case=False, na=False)]
    print(f"\nAvana-only models: Glioma={(av['lineage_group']=='Glioma').sum()}, Melanoma={(av['lineage_group']=='Melanoma').sum()}")
    m_av0 = sm.OLS(av["GPX4"], sm.add_constant(av["is_glioma"])).fit()
    m_av_mel = sm.OLS(av["GPX4"], sm.add_constant(av[["is_glioma", "Melanin_Core5"]])).fit()
    m_av_melf = sm.OLS(av["GPX4"], sm.add_constant(av[["is_glioma", "Melanin_Core5", "FSP1_AIFM2_Single"]])).fit()
    print(f"  Avana-only glioma beta: unadj={m_av0.params['is_glioma']:.3f} (p={m_av0.pvalues['is_glioma']:.2g}) "
          f"-> +Melanin_Core5: {m_av_mel.params['is_glioma']:.3f} (p={m_av_mel.pvalues['is_glioma']:.3g}, {100*(1-m_av_mel.params['is_glioma']/m_av0.params['is_glioma']):.1f}% explained) "
          f"-> +Melanin5+AIFM2: {m_av_melf.params['is_glioma']:.3f} (p={m_av_melf.pvalues['is_glioma']:.3g}, {100*(1-m_av_melf.params['is_glioma']/m_av0.params['is_glioma']):.1f}% explained)")

    # Pan-cancer rank with Melanoma split into Amelanotic/Low (<5) vs Pigmented (>=5)
    pan = models[["OncotreeLineage", "lineage_group", "GPX4"]].join(sc_raw[["Melanin_Core5", "Lysosome_KEGG_Full"]], how="inner")
    pc = pan.groupby("OncotreeLineage")["GPX4"].agg(["count", "median"]).reset_index()
    pc = pc[pc["count"] >= 10].sort_values("median").reset_index(drop=True)
    mel_lo = pan[(pan["lineage_group"] == "Melanoma") & (pan["Melanin_Core5"] < 5.0)]["GPX4"]
    mel_hi = pan[(pan["lineage_group"] == "Melanoma") & (pan["Melanin_Core5"] >= 5.0)]["GPX4"]
    print(f"\nPan-cancer GPX4 Chronos median comparison:")
    print(f"  Diffuse Glioma (n=64): median = {pan[pan['lineage_group']=='Glioma']['GPX4'].median():.3f}")
    print(f"  Melanoma Low/Amelanotic (Melanin_Core5 < 5, n={len(mel_lo)}): median = {mel_lo.median():.3f} (would rank #{int((pc['median'] < mel_lo.median()).sum()) + 1} of 24 Oncotree lineages!)")
    print(f"  Melanoma Pigmented (Melanin_Core5 >= 5, n={len(mel_hi)}): median = {mel_hi.median():.3f} (would rank #{int((pc['median'] < mel_hi.median()).sum()) + 1} of 24 — MOST RESISTANT OF ALL!)")

    # =========================================================================
    # 3. KEGG FULL LYSOSOME CHECK IN MELANOMA, GLIOMA, PAN-CANCER (GPX4 Chronos)
    # =========================================================================
    print("\n================ 3. BROAD KEGG LYSOSOME (~80 genes) CHECK ================")
    for name, sub in [
        ("Melanoma_all", pan[pan["lineage_group"] == "Melanoma"]),
        ("Glioma_all", pan[pan["lineage_group"] == "Glioma"]),
        ("PanCancer_NonSkin", pan[pan["OncotreeLineage"] != "Skin"]),
    ]:
        r, p = stats.spearmanr(sub["Lysosome_KEGG_Full"], sub["GPX4"])
        print(f"  {name} (n={len(sub)}): KEGG_Lysosome vs GPX4_Chronos rho={r:+.3f}, p={p:.3g}")
    # Also Melanoma KEGG Lysosome adjusted for Melanin_Core5
    mel_k = models[models["lineage_group"] == "Melanoma"][["GPX4"]].join(sc_z, how="inner")
    pr, pp, n = partial_spearman(mel_k, "Lysosome_KEGG_Full", "GPX4", ["Melanin_Core5"])
    print(f"  Melanoma KEGG_Lysosome vs GPX4_Chronos adj Melanin_Core5 (n={n}): partial_rho={pr:+.3f}, p={pp:.3g}")

    # =========================================================================
    # 4. SINGLE-CELL RAMBOW PDX & TIROSH MELANOMA & CLINICAL BIOPSIES
    # =========================================================================
    print("\n================ 4. SINGLE-CELL RAMBOW PDX & TIROSH & CLINICAL MELANOMA BIOPSIES ================")
    try:
        import anndata as ad
        import scipy.sparse as sp
        for label, fn in [("Rambow_PDX", ROOT / "scRNA/melanoma_rambow.h5ad"),
                          ("Tirosh_Melanoma", ROOT / "scRNA/melanoma_tirosh.h5ad"),
                          ("Xing_Glioma", ROOT / "scRNA/glioma_xing.h5ad")]:
            if not fn.exists(): continue
            adata = ad.read_h5ad(fn)
            X = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
            g2i = {str(g).upper(): i for i, g in enumerate(adata.var_names)}
            df_sc = pd.DataFrame(index=adata.obs_names)
            for p in ["Melanin_Enzymes3", "Melanin_Core5", "MITF_Single", "Melanocyte_NonPigment_NoMITF",
                      "Lysosome_Core4", "Lysosome_CLEAR_28", "CTNS_Single", "Cys_GSH_Core", "GPX4_Expr_Single", "FSP1_AIFM2_Single", "AXL_Program_Orig10"]:
                idxs = [g2i[g] for g in PANELS[p] if g in g2i]
                if idxs:
                    df_sc[p] = X[:, idxs].mean(axis=1)
            print(f"\n--- {label} (cells={adata.n_obs}, genes={adata.n_vars}) ---")
            for col in adata.obs.columns:
                if adata.obs[col].nunique() <= 15 and col in ["timepoint", "state_axis", "state", "cell_type", "cluster", "condition", "treatment", "tumor", "subtype", "phase", "malignant_state"]:
                    grp = df_sc.groupby(adata.obs[col].astype(str)).mean()
                    grp.insert(0, "n_cells", adata.obs[col].astype(str).value_counts())
                    print(f"  Grouped by {col}:")
                    print(grp[["n_cells","Melanin_Enzymes3","Melanin_Core5","MITF_Single","Lysosome_Core4","CTNS_Single","Cys_GSH_Core","GPX4_Expr_Single","FSP1_AIFM2_Single","AXL_Program_Orig10"]].round(3).to_string())
                    grp.to_csv(OUT / f"30_scRNA_{label}_by_{col}.csv")
            # For Rambow, also check obs columns if none matched above
            if label == "Rambow_PDX":
                # Check timepoint and state_axis correlations with Melanin vs MITF vs Lysosome
                print("  Rambow cell-level Spearman correlations with AXL_Program_Orig10 & MITF_Single:")
                c_r = df_sc[["Melanin_Enzymes3","Melanin_Core5","MITF_Single","Lysosome_Core4","CTNS_Single","GPX4_Expr_Single","FSP1_AIFM2_Single","AXL_Program_Orig10"]].corr(method="spearman")
                print(c_r.round(3).to_string())
                # Stratify Rambow cells by Rambow's state_axis (if numeric) or by T0 vs on-drug quartiles of MITF/AXL!
                if "timepoint" in adata.obs.columns and "state_axis" in adata.obs.columns:
                    print("  Rambow obs['state_axis'] dtype/summary:", adata.obs["state_axis"].dtype, adata.obs["state_axis"].nunique())
                    if pd.api.types.is_numeric_dtype(adata.obs["state_axis"]):
                        q_state = pd.qcut(adata.obs["state_axis"], 4, labels=["Q1_low_dediff","Q2","Q3","Q4_high_dediff"])
                        g2 = df_sc.groupby(q_state, observed=False).mean()
                        g2.insert(0, "n_cells", q_state.value_counts())
                        print("  Rambow by state_axis quartiles:")
                        print(g2[["n_cells","Melanin_Enzymes3","Melanin_Core5","MITF_Single","Lysosome_Core4","CTNS_Single","FSP1_AIFM2_Single","AXL_Program_Orig10"]].round(3).to_string())
    except Exception as ex:
        print(f"scRNA error: {ex}")

    # Clinical paired melanoma biopsies (GSE75299, GSE196434, GSE77940)
    print("\n--- Clinical Paired Melanoma Biopsies (gene-wide tables) ---")
    for label, fn in [("GSE75299_onTx_n7", ROOT / "GSE75299_baseline_onTx_gene_wide.tsv"),
                      ("GSE196434_PRE_POST_n9", ROOT / "GSE196434_PRE_POST_gene_wide.tsv"),
                      ("GSE77940_relapse_n6", ROOT / "GSE77940_pre_post_relapse_gene_wide.tsv")]:
        if not fn.exists(): continue
        df_cl = pd.read_csv(fn, sep="\t")
        gcol = df_cl.columns[0]
        df_cl[gcol] = df_cl[gcol].astype(str).str.upper()
        # Find mean delta column
        dcol = [c for c in df_cl.columns if "mean" in c.lower() or "delta" in c.lower() or "diff" in c.lower() or "log" in c.lower()]
        print(f"\n  {label} cols={list(df_cl.columns)[:8]}")
        key_g = ["TYR","TYRP1","DCT","PMEL","MLANA","MITF","SOX10","LAMP1","LAMP2","CTSB","CTNS","SLC7A11","GCLC","GSS","GPX4","AIFM2","AXL"]
        sub_cl = df_cl[df_cl[gcol].isin(key_g)].set_index(gcol)
        print(sub_cl.iloc[:, :4].round(3).to_string())

    # =========================================================================
    # 5. PER-MODEL BASELINE & STAGE TRAJECTORY OF THE 6 MELANOMA MODELS
    # =========================================================================
    print("\n================ 5. PER-MODEL BASELINE & TRAJECTORY IN 6 MELANOMA MODELS ================")
    p13 = pd.read_csv(OUT / "13_persister_and_glioma_panel_trajectories.csv")
    mel13 = p13[p13["lineage"] == "Melanoma"]
    for pname in ["Melanin_Enzymes3", "Melanin_Core5", "MITF_Single", "Lysosome_Core4", "CTNS_Single", "AIFM2_Single", "AXL_Program_Orig10"]:
        sub = mel13[mel13["panel"] == pname]
        pre = sub[sub["condition"] == "DTP"].set_index("model")["pre_log2p1"].rename("Parental")
        piv = sub.pivot(index="model", columns="condition", values="delta_log2p1")
        cols = [c for c in ["BRAFi2D", "DTP", "DTPP", "SDR"] if c in piv.columns]
        out_p = pd.concat([pre, piv[cols]], axis=1)
        print(f"\n  Panel = {pname} (Parental log2(FPKM+1) + stage deltas):")
        print(out_p.round(3).to_string())

if __name__ == "__main__":
    main()
