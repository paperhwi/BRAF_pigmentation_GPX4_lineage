"""
Final surgical checks:
1. Single-cell Rambow PDX (melanoma on BRAFi/MEKi), Tirosh melanoma, Xing glioma — inspecting exact var_names/obs structure!
2. Clinical paired melanoma biopsies (GSE75299, GSE196434, GSE77940) for Melanin vs Lysosome vs MITF vs AIFM2 vs GPX4.
3. Glioma CTRP Lysosome_KEGG_Full signal: is it ferroptosis-specific or general CTRP drug resistance (check non-ferroptosis CTRP drugs & CTRP pan-drug AUC if present)? Also check donor-median & raw log2TPM sensitivities for full CTRP!
4. Paired donor-level bootstrap significance test comparing strict nested CV predictions of Melanin_Core5 vs AXL_minus_MITF_Orig (GPX4 Chronos, ML210, RSL3, ML162).
5. Check Melanoma-specific CRISPR co-essentiality with GPX4 (do TYR/TYRP1/DCT/MITF/CTNS/AIFM2 knockouts co-vary with GPX4 knockout?) and check CTRP between-lineage mediation by Melanin vs Lysosome!
"""
from pathlib import Path
import sys, os, warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from sklearn.model_selection import LeaveOneGroupOut, GroupKFold
from sklearn.metrics import r2_score, mean_squared_error

OUT = Path(__file__).resolve().parent
T = ROOT / "reanalysis_20261110/tables"
D = ROOT / "reanalysis_20261110/data/depmap24Q4"

PANELS = {
    "Melanin_Enzymes3": ["TYR", "TYRP1", "DCT"],
    "Melanin_Core5": ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"],
    "MITF_Single": ["MITF"],
    "Melanocyte_NonPigment_NoMITF": ["SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT", "BCL2", "CDH1", "CDK2", "MET"],
    "Lysosome_Core4": ["LAMP1", "LAMP2", "CTSB", "CTNS"],
    "CTNS_Single": ["CTNS"],
    "Cys_GSH_Core": ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"],
    "GPX4_Single": ["GPX4"],
    "AIFM2_Single": ["AIFM2"],
    "AXL_Program_Orig10": ["AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"],
    "MITF_Program_Orig9": ["MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10", "GPR143", "TRPM1"],
    "NC_TF_Rec": ["FOXD3", "TFAP2A", "TFAP2B", "PAX3", "ETS1", "SOX9", "NGFR", "GFRA1", "GFRA2", "DLX5"],
}

def main():
    # =========================================================================
    # 1. Single-cell Rambow PDX, Tirosh Melanoma, Xing Glioma
    # =========================================================================
    print("================ 1. SINGLE-CELL DATASETS (RAMBOW PDX, TIROSH, XING) ================")
    import anndata as ad
    import scipy.sparse as sp

    for label, fn in [("Rambow_PDX", ROOT / "scRNA/melanoma_rambow.h5ad"),
                      ("Tirosh_Melanoma", ROOT / "scRNA/melanoma_tirosh.h5ad"),
                      ("Xing_Glioma", ROOT / "scRNA/glioma_xing.h5ad")]:
        if not fn.exists(): continue
        adata = ad.read_h5ad(fn)
        print(f"\n--- {label}: shape={adata.shape} ---")
        print("  obs cols:", list(adata.obs.columns))
        print("  var cols:", list(adata.var.columns), "var_names[:5]:", list(adata.var_names[:5]))
        # Determine gene symbol source
        sym_series = pd.Series(adata.var_names.astype(str), index=range(adata.n_vars))
        if sym_series.str.startswith("ENSG").mean() > 0.5:
            for vc in adata.var.columns:
                vals = adata.var[vc].astype(str)
                if vals.str.upper().isin(["MITF", "TYR", "GPX4", "AXL"]).sum() >= 2:
                    sym_series = pd.Series(vals.to_numpy(), index=range(adata.n_vars))
                    print(f"  Using var column '{vc}' for gene symbols.")
                    break
        g2i = {}
        for idx, g in sym_series.items():
            gu = str(g).strip().upper()
            if gu not in g2i:
                g2i[gu] = idx
        X = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
        sc = pd.DataFrame(index=adata.obs_names)
        for p, gs in PANELS.items():
            idxs = [g2i[g] for g in gs if g in g2i]
            if idxs:
                sc[p] = X[:, idxs].mean(axis=1)
        print(f"  Scored panels: {list(sc.columns)}")
        if len(sc.columns) == 0:
            continue
        # Print groupings
        for col in adata.obs.columns:
            nunq = adata.obs[col].nunique()
            if 2 <= nunq <= 12 and not pd.api.types.is_float_dtype(adata.obs[col]):
                grp = sc.groupby(adata.obs[col].astype(str)).mean()
                grp.insert(0, "n_cells", adata.obs[col].astype(str).value_counts())
                show_c = [c for c in ["n_cells","Melanin_Enzymes3","Melanin_Core5","MITF_Single","Melanocyte_NonPigment_NoMITF","Lysosome_Core4","CTNS_Single","GPX4_Single","AIFM2_Single","AXL_Program_Orig10","NC_TF_Rec"] if c in grp.columns]
                print(f"  Grouped by {col}:")
                print(grp[show_c].round(3).to_string())
                grp.to_csv(OUT / f"31_scRNA_{label}_by_{col}.csv")
        # For Rambow, also classify on-drug cells into Pigmented vs NCSC/Dediff (using NGFR/AXL vs TYR/MITF) and show timepoint x state!
        if label == "Rambow_PDX" and "Melanin_Core5" in sc.columns:
            print("  Rambow cell-level Spearman correlations:")
            cols_r = [c for c in ["Melanin_Enzymes3","Melanin_Core5","MITF_Single","Melanocyte_NonPigment_NoMITF","Lysosome_Core4","CTNS_Single","Cys_GSH_Core","GPX4_Single","AIFM2_Single","AXL_Program_Orig10","NC_TF_Rec"] if c in sc.columns]
            print(sc[cols_r].corr(method="spearman").round(3).to_string())
            # Also check timepoint-stratified % of cells with Melanin_Core5 > median vs NGFR/NC_TF_Rec high!
            if "timepoint" in adata.obs.columns:
                tp = adata.obs["timepoint"].astype(str)
                # Define Rambow-like phenotypic states by z-scores within Rambow
                z_r = (sc - sc.mean()) / sc.std()
                # Check distribution of Melanin_Core5 across timepoints (mean, median, Q25, Q75, % low < 1.0)
                print("  Rambow Melanin_Core5 & MITF & Lysosome_Core4 distribution by timepoint:")
                for v in ["Melanin_Enzymes3", "Melanin_Core5", "MITF_Single", "Lysosome_Core4", "CTNS_Single", "AIFM2_Single", "NC_TF_Rec"]:
                    if v in sc.columns:
                        st = sc.groupby(tp)[v].agg(["count", "mean", "median", lambda s: np.percentile(s, 25), lambda s: np.percentile(s, 75), lambda s: (s == 0).mean() * 100])
                        st.columns = ["n", "mean", "median", "q25", "q75", "pct_zero"]
                        print(f"    {v}:")
                        print(st.round(3).to_string())

    # =========================================================================
    # 2. Clinical Paired Melanoma Biopsies (GSE75299, GSE196434, GSE77940)
    # =========================================================================
    print("\n================ 2. CLINICAL PAIRED MELANOMA BIOPSIES ================")
    key_g = ["TYR","TYRP1","DCT","PMEL","MLANA","MITF","SOX10","LAMP1","LAMP2","CTSB","CTNS","SLC7A11","GCLC","GSS","GPX4","AIFM2","AXL","NGFR","FOXD3"]
    for label, fn in [("GSE75299_onTx_n7", ROOT / "GSE75299_baseline_onTx_gene_wide.tsv"),
                      ("GSE196434_PRE_POST_n9", ROOT / "GSE196434_PRE_POST_gene_wide.tsv"),
                      ("GSE77940_relapse_n6", ROOT / "GSE77940_pre_post_relapse_gene_wide.tsv")]:
        if not fn.exists(): continue
        df_cl = pd.read_csv(fn, sep="\t")
        df_cl["gene_u"] = df_cl["gene"].astype(str).str.upper().replace({"FSP1": "AIFM2"})
        sub = df_cl[df_cl["gene_u"].isin(key_g)].set_index("gene_u")
        print(f"\n--- {label} ---")
        show_cols = [c for c in ["mean_log2_change", "median_patient_change", "n_patients", "exact_signflip_p"] if c in sub.columns]
        print(sub.reindex([g for g in key_g if g in sub.index])[show_cols].round(3).to_string())

    # =========================================================================
    # 3. CTRP Between-Lineage Mediation (ML210, RSL3, ML162, erastin) & Glioma Non-Ferroptosis Drug Check
    # =========================================================================
    print("\n================ 3. CTRP BETWEEN-LINEAGE MEDIATION & GLIOMA DRUG SPECIFICITY ================")
    ctrp = pd.read_csv(T / "CTRP_corrected_model_join.csv").set_index("ModelID")
    # Load expression for our panels + KEGG lysosome
    from importlib import import_module
    sys.path.insert(0, str(OUT))
    m04 = import_module("04_deep_checks_and_controls")
    needed = sorted(set(sum(m04.PANELS.values(), [])))
    expr = pd.read_csv(
        D / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in needed,
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    sc_raw = pd.DataFrame(index=expr.index)
    for p, gs in m04.PANELS.items():
        pres = [g for g in gs if g in expr.columns]
        sc_raw[p] = expr[pres].mean(axis=1)

    mg_c = ctrp[ctrp["lineage_group"].isin(["Melanoma", "Glioma"])].join(sc_raw, how="inner")
    mg_c["is_glioma"] = (mg_c["lineage_group"] == "Glioma").astype(float)

    cmed_rows = []
    for drug in ["ML210", "RSL3", "ML162", "erastin"]:
        sub0 = mg_c[[drug, "PatientID", "is_glioma", "Melanin_Core5", "Melanin_Enzymes3", "Lysosome_Core4", "Lysosome_KEGG_Full", "CTNS_Single", "Cys_GSH_Core", "MITF_Single", "FSP1_AIFM2_Single"]].dropna()
        b0 = float(sm.OLS(sub0[drug], sm.add_constant(sub0["is_glioma"])).fit().params["is_glioma"])
        for label, covs in [
            ("Unadj_Lineage", []),
            ("Adj_Melanin_Core5", ["Melanin_Core5"]),
            ("Adj_Melanin_Enzymes3", ["Melanin_Enzymes3"]),
            ("Adj_Lysosome_Core4", ["Lysosome_Core4"]),
            ("Adj_Lysosome_KEGG_Full", ["Lysosome_KEGG_Full"]),
            ("Adj_Cys_GSH_Core", ["Cys_GSH_Core"]),
            ("Adj_MITF_Single", ["MITF_Single"]),
            ("Adj_FSP1_AIFM2", ["FSP1_AIFM2_Single"]),
            ("Adj_Melanin5_+_AIFM2", ["Melanin_Core5", "FSP1_AIFM2_Single"]),
        ]:
            cols = ["is_glioma"] + covs
            mod = sm.OLS(sub0[drug], sm.add_constant(sub0[cols])).fit()
            mcl = mod.get_robustcov_results(cov_type="cluster", groups=sub0["PatientID"].astype(str).to_numpy())
            bg = float(mod.params["is_glioma"])
            pg = float(mcl.pvalues[1])
            cmed_rows.append({
                "drug": drug, "model": label, "n": len(sub0),
                "glioma_beta": bg, "glioma_p_cluster": pg,
                "pct_gap_explained": float(100.0 * (1.0 - bg / b0)), "R2": float(mod.rsquared)
            })
    cmed_df = pd.DataFrame(cmed_rows)
    cmed_df.to_csv(OUT / "32_CTRP_between_lineage_mediation.csv", index=False)
    print(cmed_df[cmed_df["drug"].isin(["ML210", "RSL3", "ML162"])].to_string(index=False))

    # Check non-ferroptosis drugs in CTRP (Dabrafenib, PLX-4032, PLX-4720, ML320) in Glioma vs Lysosome_KEGG_Full
    gli_c = mg_c[mg_c["lineage_group"] == "Glioma"]
    print("\n--- Glioma CTRP non-ferroptosis drugs vs Lysosome_KEGG_Full (specificity check) ---")
    for dcol in ["ML210", "RSL3", "ML162", "erastin", "ML320", "Dabrafenib", "PLX-4032", "PLX-4720"]:
        if dcol in gli_c.columns:
            tmp = gli_c[[dcol, "Lysosome_KEGG_Full", "Lysosome_Core4", "Cys_GSH_Core", "FSP1_AIFM2_Single"]].dropna()
            if len(tmp) >= 10:
                r_k, p_k = stats.spearmanr(tmp["Lysosome_KEGG_Full"], tmp[dcol])
                r_4, p_4 = stats.spearmanr(tmp["Lysosome_Core4"], tmp[dcol])
                r_f, p_f = stats.spearmanr(tmp["FSP1_AIFM2_Single"], tmp[dcol])
                print(f"  {dcol:10s} (n={len(tmp):2d}): KEGG_Lyso rho={r_k:+.3f} (p={p_k:.3g}), Lyso4 rho={r_4:+.3f} (p={p_4:.3g}), AIFM2 rho={r_f:+.3f} (p={p_f:.3g})")

    # Also check pharmacogenomics/ctrp_merged.csv if it has pan-cancer CTRP ML210/RSL3/ML162!
    ctrp_m_path = ROOT / "pharmacogenomics/ctrp_merged.csv"
    if ctrp_m_path.exists():
        cm = pd.read_csv(ctrp_m_path)
        print(f"\npharmacogenomics/ctrp_merged.csv shape={cm.shape}, cols={list(cm.columns)[:15]}")

    # =========================================================================
    # 4. Paired Donor-Bootstrap Comparison of Strict Nested CV (Melanin_Core5 vs AXL_minus_MITF_Orig)
    # =========================================================================
    print("\n================ 4. PAIRED DONOR-BOOTSTRAP CV COMPARISON (Melanin_Core5 vs AXL-MITF) ================")
    def predict_ridge(x, y, xt, alpha):
        xm = x.mean(axis=0); ym = y.mean(); xx = x - xm
        beta = np.linalg.solve(xx.T @ xx + alpha * np.eye(x.shape[1]), xx.T @ (y - ym))
        return ym + (xt - xm) @ beta

    def get_oof_preds(expr_df, meta_df, target_col, spec_dict):
        sub = meta_df.dropna(subset=[target_col, "PatientID"]).copy()
        sub = sub[sub.index.isin(expr_df.index)]
        y = sub[target_col].to_numpy(float)
        groups = sub["PatientID"].astype(str).to_numpy()
        needed_g = sorted(set(g for sp in spec_dict.values() for it in sp for g in (it[1] + it[2] if isinstance(it, tuple) else PANELS[it])))
        X_raw = expr_df.loc[sub.index, needed_g].to_numpy(float)
        g2i = {g: i for i, g in enumerate(needed_g)}
        W_dict = {}
        for name, sp in spec_dict.items():
            Ws = []
            for it in sp:
                w = np.zeros(len(needed_g))
                if isinstance(it, tuple):
                    for g in it[1]: w[g2i[g]] += 1.0 / len(it[1])
                    for g in it[2]: w[g2i[g]] -= 1.0 / len(it[2])
                else:
                    for g in PANELS[it]: w[g2i[g]] += 1.0 / len(PANELS[it])
                Ws.append(w)
            W_dict[name] = np.column_stack(Ws)
        alphas = np.logspace(-3, 3, 13)
        preds = {n: np.empty(len(y)) for n in spec_dict}
        for tr, te in LeaveOneGroupOut().split(X_raw, y, groups):
            inner = list(GroupKFold(5).split(X_raw[tr], y[tr], groups[tr]))
            for name, W in W_dict.items():
                sc_a = np.zeros((len(alphas), len(inner)))
                for fi, (it, iv) in enumerate(inner):
                    ii, jj = tr[it], tr[iv]
                    mu = X_raw[ii].mean(0); sd = X_raw[ii].std(0); sd[sd == 0] = 1
                    a = ((X_raw[ii] - mu) / sd) @ W; b = ((X_raw[jj] - mu) / sd) @ W
                    amu = a.mean(0); asd = a.std(0); asd[asd == 0] = 1
                    xx, xt = (a - amu) / asd, (b - amu) / asd
                    for ai, al in enumerate(alphas):
                        sc_a[ai, fi] = np.mean((y[jj] - predict_ridge(xx, y[ii], xt, al)) ** 2)
                best_al = alphas[int(np.argmin(sc_a.mean(1)))]
                mu = X_raw[tr].mean(0); sd = X_raw[tr].std(0); sd[sd == 0] = 1
                a = ((X_raw[tr] - mu) / sd) @ W; b = ((X_raw[te] - mu) / sd) @ W
                amu = a.mean(0); asd = a.std(0); asd[asd == 0] = 1
                preds[name][te] = predict_ridge((a - amu) / asd, y[tr], (b - amu) / asd, best_al)
        return y, groups, preds

    models_df = pd.read_csv(T / "official_DepMap_measured_models.csv", index_col=0)
    mel_dep = models_df[models_df["lineage_group"] == "Melanoma"]
    mel_ctrp = ctrp[ctrp["lineage_group"] == "Melanoma"]
    specs_cmp = {
        "AXL_minus_MITF_Orig": [("DIFF", PANELS["AXL_Program_Orig10"], PANELS["MITF_Program_Orig9"])],
        "Melanin_Core5": ["Melanin_Core5"],
        "Melanin_Enzymes3": ["Melanin_Enzymes3"],
        "Melanin_Core5_plus_AIFM2": ["Melanin_Core5", "AIFM2_Single"],
        "MITF_Single": ["MITF_Single"],
        "Lysosome_Core4": ["Lysosome_Core4"],
    }
    rng = np.random.default_rng(20261120)
    for ep_label, df_m, tcol in [
        ("GPX4_Chronos_n65", mel_dep, "GPX4"),
        ("ML210_n42", mel_ctrp[~mel_ctrp["BRAF_status"].eq("Unknown")], "ML210"),
        ("RSL3_n45", mel_ctrp, "RSL3"),
        ("ML162_n44", mel_ctrp, "ML162"),
    ]:
        y, grp, pr = get_oof_preds(expr, df_m, tcol, specs_cmp)
        r2_b = r2_score(y, pr["AXL_minus_MITF_Orig"])
        r2_m = r2_score(y, pr["Melanin_Core5"])
        r2_e = r2_score(y, pr["Melanin_Enzymes3"])
        r2_ma = r2_score(y, pr["Melanin_Core5_plus_AIFM2"])
        # Donor-cluster bootstrap of delta R2 = R2(Melanin_Core5) - R2(AXL_minus_MITF_Orig)
        uniq_g = np.unique(grp)
        g_idx = {g: np.where(grp == g)[0] for g in uniq_g}
        diffs = []
        for _ in range(5000):
            drawn = rng.choice(uniq_g, size=len(uniq_g), replace=True)
            ix = np.concatenate([g_idx[g] for g in drawn])
            diffs.append(r2_score(y[ix], pr["Melanin_Core5"][ix]) - r2_score(y[ix], pr["AXL_minus_MITF_Orig"][ix]))
        diffs = np.asarray(diffs)
        lo, hi = np.percentile(diffs, [2.5, 97.5])
        p_boot = 2 * min(np.mean(diffs <= 0), np.mean(diffs >= 0))
        print(f"  {ep_label:18s}: AXL-MITF R2={r2_b:.3f}, Melanin5 R2={r2_m:.3f} (diff={r2_m-r2_b:+.3f}, 95%CI [{lo:+.3f}, {hi:+.3f}], p={p_boot:.3f}), "
              f"Enz3 R2={r2_e:.3f}, Mel5+AIFM2 R2={r2_ma:.3f}")

    # =========================================================================
    # 5. Melanoma-Specific CRISPR Co-Essentiality with GPX4
    # =========================================================================
    print("\n================ 5. MELANOMA-SPECIFIC CRISPR CO-ESSENTIALITY WITH GPX4 ================")
    crispr_check = ["GPX4", "AIFM2", "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "MITF", "SOX10", "CTNS", "LAMP1", "LAMP2", "TFEB", "SLC7A11", "GCLC", "GSS", "EEFSEC", "PSTK", "ACSL4", "LPCAT3", "POR", "MFSD12"]
    cr = pd.read_csv(
        D / "CRISPRGeneEffect.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in crispr_check,
        index_col=0,
    )
    cr.columns = [c.split(" (")[0] for c in cr.columns]
    mel_cr = cr.loc[cr.index.intersection(mel_dep.index)]
    rows_co = []
    for g in crispr_check:
        if g in mel_cr.columns and g != "GPX4":
            tmp = mel_cr[["GPX4", g]].dropna()
            r, p = stats.pearsonr(tmp["GPX4"], tmp[g])
            rho, sp_p = stats.spearmanr(tmp["GPX4"], tmp[g])
            rows_co.append({"gene": g, "n": len(tmp), "median_Chronos_mel": float(tmp[g].median()), "pearson_r": float(r), "p": float(p), "spearman_rho": float(rho)})
    print(pd.DataFrame(rows_co).sort_values("pearson_r", ascending=False).round(3).to_string(index=False))

if __name__ == "__main__":
    main()
