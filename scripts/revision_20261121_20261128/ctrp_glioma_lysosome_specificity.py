"""
CTRPv2 pan-drug specificity audit for the 80-gene KEGG-style lysosome score
in diffuse glioma (and melanoma benchmark), answering:
Does the 80-gene KEGG lysosome score correlate broadly with non-ferroptosis
drug AUCs across CTRPv2 in diffuse glioma, or is the correlation enriched for
or specific to ferroptosis inducers?
"""
from pathlib import Path
import sys
import re
import json
import warnings

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = Path(__file__).resolve().parents[1] / "analysis"
OUT.mkdir(parents=True, exist_ok=True)
D = ROOT / "reanalysis_20261110/data/depmap24Q4"
CTRP_DIR = ROOT / "reanalysis_20261110/data/CTRPv2"

# Exact 81-gene KEGG_LYSO_BROAD list from mechanistic_dissection_20261120/04_deep_checks_and_controls.py
# (80 measured in DepMap 24Q4; HEXDC absent)
KEGG_LYSO_BROAD = [
    "LAMP1", "LAMP2", "LAMP3", "SCARB2", "CD63", "CD68", "NPC1", "NPC2",
    "CTNS", "SLC17A5", "MCOLN1", "CLN3", "CLN5", "LAPTM4A", "LAPTM4B", "LAPTM5", "LMBRD1",
    "CTSA", "CTSB", "CTSC", "CTSD", "CTSF", "CTSH", "CTSK", "CTSL", "CTSO", "CTSS", "CTSV", "CTSZ",
    "LGMN", "TPP1", "PPT1", "PSAP", "GM2A", "GLA", "GLB1", "GBA", "HEXA", "HEXB", "GUSB", "GAA",
    "GNS", "IDS", "IDUA", "ARSB", "ARSA", "NAGLU", "SGSH", "MAN2B1", "MANBA", "FUCA1", "AGA", "NEU1",
    "ASAH1", "SMPD1", "LIPA", "DNASE2", "ACP2", "ACP5", "HEXDC",
    "ATP6V0A1", "ATP6V0B", "ATP6V0C", "ATP6V0D1", "ATP6V0E1",
    "ATP6V1A", "ATP6V1B2", "ATP6V1C1", "ATP6V1D", "ATP6V1E1", "ATP6V1F", "ATP6V1G1", "ATP6V1H", "TCIRG1",
    "TFEB", "TFE3", "M6PR", "IGF2R", "SORT1", "GNPTAB", "GNPTG",
]
MEL_CORE5 = ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]
LYSO_CORE4 = ["LAMP1", "LAMP2", "CTSB", "CTNS"]
CYS_GSH6 = ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"]
PROLIF = ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "UBE2C", "PCNA", "MCM2"]
EFFLUX = ["ABCB1", "ABCC1", "ABCG2"]

FERRO_4 = ["ML162", "(1S,3R)-Rsl3", "ML210", "erastin"]
GPX4_3 = ["ML162", "(1S,3R)-Rsl3", "ML210"]


def norm(s):
    return "".join(c for c in str(s).upper() if c.isalnum())


def partial_spearman(x, y, covs_df):
    df = pd.concat([pd.Series(x, name="_x"), pd.Series(y, name="_y"), covs_df], axis=1).dropna()
    n = len(df)
    k = covs_df.shape[1]
    if n <= k + 3:
        return np.nan, np.nan, n
    r = df.rank()
    X = np.column_stack([np.ones(n), r.iloc[:, 2:].to_numpy()])
    rx = r["_x"].to_numpy() - X @ np.linalg.lstsq(X, r["_x"].to_numpy(), rcond=None)[0]
    ry = r["_y"].to_numpy() - X @ np.linalg.lstsq(X, r["_y"].to_numpy(), rcond=None)[0]
    if np.std(rx) == 0 or np.std(ry) == 0:
        return np.nan, np.nan, n
    pr = float(np.corrcoef(rx, ry)[0, 1])
    pr_c = np.clip(pr, -0.9999999, 0.9999999)
    dof = n - 2 - k
    tval = pr_c * np.sqrt(dof / (1.0 - pr_c**2))
    return pr, float(2.0 * stats.t.sf(abs(tval), dof)), n


def main():
    needed = sorted(set(KEGG_LYSO_BROAD + MEL_CORE5 + LYSO_CORE4 + CYS_GSH6 + PROLIF + EFFLUX + ["AIFM2", "GPX4"]))
    expr = pd.read_csv(
        D / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in needed,
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    z_pan = (expr - expr.mean(axis=0)) / expr.std(axis=0)  # ddof=1 matching v2

    pres_kegg = [g for g in KEGG_LYSO_BROAD if g in expr.columns]
    assert len(pres_kegg) == 80, f"Expected 80 KEGG genes, got {len(pres_kegg)}"

    sc = pd.DataFrame(index=expr.index)
    sc["KEGG80_panZ"] = z_pan[pres_kegg].mean(axis=1)
    sc["KEGG80_raw"] = expr[pres_kegg].mean(axis=1)
    sc["Lyso4_panZ"] = z_pan[LYSO_CORE4].mean(axis=1)
    sc["Mel5_panZ"] = z_pan[MEL_CORE5].mean(axis=1)
    sc["CysGSH_panZ"] = z_pan[CYS_GSH6].mean(axis=1)
    sc["AIFM2_panZ"] = z_pan["AIFM2"]
    sc["Prolif_panZ"] = z_pan[PROLIF].mean(axis=1)
    sc["Efflux_panZ"] = z_pan[EFFLUX].mean(axis=1)

    # Exact CTRPv2 -> DepMap ModelID mapping matching pharmacogenomics_analysis.py
    m = pd.read_csv(D / "Model.csv").set_index("ModelID")
    m["lineage_group"] = "Other"
    m.loc[m.OncotreePrimaryDisease.eq("Diffuse Glioma"), "lineage_group"] = "Glioma"
    m.loc[m.OncotreePrimaryDisease.eq("Melanoma"), "lineage_group"] = "Melanoma"

    maps = {}
    for i, r in m.iterrows():
        for key in ["CellLineName", "StrippedCellLineName", "CCLEName"]:
            if pd.notna(r.get(key)):
                maps.setdefault(norm(r[key]), set()).add(i)
    mp = {k: next(iter(v)) for k, v in maps.items() if len(v) == 1}
    idmap = {}
    for mod, r in m.iterrows():
        cellid = re.search(r"CVCL_\w+", str(r.get("RRID", "")))
        if cellid:
            idmap.setdefault(cellid.group(0), set()).add(mod)
    idmap = {k: next(iter(v)) for k, v in idmap.items() if len(v) == 1}
    cellinfo = pd.read_csv(CTRP_DIR / "cell_line_names.csv")
    cellids = cellinfo.drop_duplicates("cell_line_name").set_index("cell_line_name").cellosaurus_id.to_dict()

    def match_cell(name):
        n = mp.get(norm(name))
        cid = cellids.get(name)
        q = idmap.get(str(cid))
        if n and q and n != q:
            return None
        return q or n

    cl2mod = {cl: match_cell(cl) for cl in cellinfo["cell_line_name"].unique()}
    target_cls = {
        cl for cl, mod in cl2mod.items()
        if mod in m.index and m.loc[mod, "lineage_group"] in ("Glioma", "Melanoma")
    }

    chunks = []
    for blk in pd.read_csv(
        CTRP_DIR / "CTRPv2.csv",
        usecols=["cell_line_name", "drug_name", "area_under_curve", "AUC_curvecurator"],
        chunksize=100000,
    ):
        sub = blk[blk["cell_line_name"].isin(target_cls)]
        if len(sub):
            chunks.append(sub)
    resp = pd.concat(chunks, ignore_index=True)
    resp["ModelID"] = resp["cell_line_name"].map(cl2mod)
    resp["lineage_group"] = resp["ModelID"].map(m["lineage_group"])

    per_cl = resp.groupby(
        ["ModelID", "lineage_group", "cell_line_name", "drug_name"], as_index=False
    )[["area_under_curve", "AUC_curvecurator"]].mean()
    per_mod = per_cl.groupby(
        ["ModelID", "lineage_group", "drug_name"], as_index=False
    )[["area_under_curve", "AUC_curvecurator"]].mean()

    summary_out = {}

    for lin, feat in [
        ("Glioma", "KEGG80_panZ"),
        ("Glioma", "KEGG80_raw"),
        ("Glioma", "Lyso4_panZ"),
        ("Glioma", "AIFM2_panZ"),
        ("Melanoma", "Mel5_panZ"),
        ("Melanoma", "KEGG80_panZ"),
    ]:
        sub_m = per_mod[per_mod["lineage_group"] == lin]
        mat = sub_m.pivot(index="ModelID", columns="drug_name", values="area_under_curve")
        mat = mat.loc[mat.index.intersection(sc.index)]
        mat_cc = sub_m.pivot(index="ModelID", columns="drug_name", values="AUC_curvecurator")
        mat_cc = mat_cc.loc[mat_cc.index.intersection(sc.index)]

        # Compute global non-ferroptosis standardized AUC across well-measured drugs (n >= 35)
        non_f_35 = [c for c in mat.columns if c not in FERRO_4 and mat[c].notna().sum() >= 35]
        z_mat = (mat[non_f_35] - mat[non_f_35].mean(axis=0)) / mat[non_f_35].std(axis=0)
        mean_nonf_z = z_mat.mean(axis=1)
        mean_nonf_raw = mat[non_f_35].mean(axis=1)

        r_gz, p_gz = stats.spearmanr(sc.loc[mat.index, feat], mean_nonf_z, nan_policy="omit")
        r_gr, p_gr = stats.spearmanr(sc.loc[mat.index, feat], mean_nonf_raw, nan_policy="omit")

        # Also check correlation with Proliferation and Efflux
        r_pr, p_pr = stats.spearmanr(sc.loc[mat.index, feat], sc.loc[mat.index, "Prolif_panZ"])
        r_ef, p_ef = stats.spearmanr(sc.loc[mat.index, feat], sc.loc[mat.index, "Efflux_panZ"])

        print(f"\n================ {lin} | {feat} (models={len(mat)}) ================")
        print(f"  Global non-ferro ({len(non_f_35)} drugs, n>=35) mean zAUC corr: rho={r_gz:+.3f} (P={p_gz:.4g}) | raw mean AUC: rho={r_gr:+.3f} (P={p_gr:.4g})")
        print(f"  Feature vs Prolif: rho={r_pr:+.3f} (P={p_pr:.4g}) | vs Efflux: rho={r_ef:+.3f} (P={p_ef:.4g})")

        for min_n in [20, 35]:
            valid_drugs = [c for c in mat.columns if mat[c].notna().sum() >= min_n]
            rows = []
            for d in valid_drugs:
                tmp = pd.DataFrame({"f": sc.loc[mat.index, feat], "y": mat[d]}).dropna()
                r, p = stats.spearmanr(tmp["f"], tmp["y"])
                # Also partial adjusted for mean_nonf_z (excluding d if in non_f_35)
                if d in non_f_35:
                    mz_excl = z_mat.drop(columns=[d]).mean(axis=1)
                else:
                    mz_excl = mean_nonf_z
                pr_g, pp_g, _ = partial_spearman(sc.loc[mat.index, feat], mat[d], pd.DataFrame({"mz": mz_excl}))
                # Also curvecurator
                tmp_cc = pd.DataFrame({"f": sc.loc[mat_cc.index, feat], "y": mat_cc[d]}).dropna()
                r_cc, p_cc = stats.spearmanr(tmp_cc["f"], tmp_cc["y"]) if len(tmp_cc) >= min_n else (np.nan, np.nan)
                rows.append({
                    "drug_name": d,
                    "n": len(tmp),
                    "rho": float(r),
                    "p": float(p),
                    "partial_rho_adj_globalAUC": float(pr_g),
                    "partial_p_adj_globalAUC": float(pp_g),
                    "rho_curvecurator": float(r_cc),
                    "p_curvecurator": float(p_cc),
                    "is_gpx4_3": d in GPX4_3,
                    "is_ferro_4": d in FERRO_4,
                })
            cdf = pd.DataFrame(rows).sort_values("rho", ascending=False).reset_index(drop=True)
            cdf["rank_pos"] = np.arange(1, len(cdf) + 1)
            cdf["pct_rank"] = 100.0 * cdf["rank_pos"] / len(cdf)
            cdf["BH_q"] = multipletests(cdf["p"], method="fdr_bh")[1]
            cdf["partial_BH_q"] = multipletests(cdf["partial_p_adj_globalAUC"], method="fdr_bh")[1]

            if lin == "Glioma" and feat == "KEGG80_panZ" and min_n == 20:
                cdf.to_csv(OUT / "glioma_CTRPv2_KEGG80_panZ_all_drugs_n20.csv", index=False)
            if lin == "Glioma" and feat == "KEGG80_panZ" and min_n == 35:
                cdf.to_csv(OUT / "glioma_CTRPv2_KEGG80_panZ_all_drugs_n35.csv", index=False)
            if lin == "Glioma" and feat == "KEGG80_raw" and min_n == 20:
                cdf.to_csv(OUT / "glioma_CTRPv2_KEGG80_raw_all_drugs_n20.csv", index=False)
            if lin == "Melanoma" and feat == "Mel5_panZ" and min_n == 20:
                cdf.to_csv(OUT / "melanoma_CTRPv2_Mel5_panZ_all_drugs_n20.csv", index=False)

            pos_sig = (cdf["p"] < 0.05) & (cdf["rho"] > 0)
            neg_sig = (cdf["p"] < 0.05) & (cdf["rho"] < 0)
            in_g3 = cdf[cdf["is_gpx4_3"]]
            out_g3 = cdf[~cdf["is_gpx4_3"]]
            in_f4 = cdf[cdf["is_ferro_4"]]
            out_f4 = cdf[~cdf["is_ferro_4"]]
            _, p_mw3 = stats.mannwhitneyu(in_g3["rho"], out_g3["rho"], alternative="two-sided")
            _, p_mw4 = stats.mannwhitneyu(in_f4["rho"], out_f4["rho"], alternative="two-sided")
            g3_s = int(pos_sig[cdf["is_gpx4_3"]].sum())
            f4_s = int(pos_sig[cdf["is_ferro_4"]].sum())
            og3_s = int(pos_sig[~cdf["is_gpx4_3"]].sum())
            of4_s = int(pos_sig[~cdf["is_ferro_4"]].sum())
            _, p_fish3 = stats.fisher_exact([[g3_s, 3 - g3_s], [og3_s, len(out_g3) - og3_s]])
            _, p_fish4 = stats.fisher_exact([[f4_s, 4 - f4_s], [of4_s, len(out_f4) - of4_s]])

            # One-sample Wilcoxon of all non-ferro drug rhos vs 0
            _, p_wilc_bg = stats.wilcoxon(out_f4["rho"])

            print(f"  [min_n={min_n} | N_drugs={len(cdf)}]")
            print(f"    All-drug rho: median={cdf.rho.median():+.3f}, IQR=[{cdf.rho.quantile(0.25):+.3f}, {cdf.rho.quantile(0.75):+.3f}], >0: {(cdf.rho>0).sum()}/{len(cdf)} ({(cdf.rho>0).mean()*100:.1f}%, non-ferro Wilcoxon vs 0 P={p_wilc_bg:.2e})")
            print(f"    Nominal pos P<0.05: {pos_sig.sum()}/{len(cdf)} ({pos_sig.mean()*100:.1f}%) | neg P<0.05: {neg_sig.sum()}/{len(cdf)} ({neg_sig.mean()*100:.1f}%) | BH q<0.05: {(cdf.BH_q<0.05).sum()} | min BH q={cdf.BH_q.min():.3f}")
            print(f"    MW rank-sum GPX4i(3) vs rest: P={p_mw3:.4g}; Ferro(4) vs rest: P={p_mw4:.4g}")
            print(f"    Fisher P<0.05 pos: GPX4i {g3_s}/3 vs {og3_s}/{len(out_g3)} (P={p_fish3:.4g}); Ferro4 {f4_s}/4 vs {of4_s}/{len(out_f4)} (P={p_fish4:.4g})")
            for _, rr in in_f4.iterrows():
                print(
                    f"      #{int(rr.rank_pos):3d}/{len(cdf)} ({rr.pct_rank:4.1f}%): {rr.drug_name:14s} "
                    f"rho={rr.rho:+.3f} (P={rr.p:.4g}, q={rr.BH_q:.3f}) | "
                    f"adj_globalAUC rho={rr.partial_rho_adj_globalAUC:+.3f} (P={rr.partial_p_adj_globalAUC:.4g}) | "
                    f"CC_rho={rr.rho_curvecurator:+.3f}"
                )

            key = f"{lin}_{feat}_minN{min_n}"
            summary_out[key] = {
                "n_drugs": int(len(cdf)),
                "median_rho": float(cdf.rho.median()),
                "iqr_rho": [float(cdf.rho.quantile(0.25)), float(cdf.rho.quantile(0.75))],
                "n_pos": int((cdf.rho > 0).sum()),
                "pct_pos": float((cdf.rho > 0).mean() * 100.0),
                "n_pos_p05": int(pos_sig.sum()),
                "n_neg_p05": int(neg_sig.sum()),
                "n_bh_q05": int((cdf.BH_q < 0.05).sum()),
                "min_bh_q": float(cdf.BH_q.min()),
                "global_nonferro_zAUC_rho": float(r_gz),
                "global_nonferro_zAUC_p": float(p_gz),
                "mw_p_gpx4_3": float(p_mw3),
                "mw_p_ferro_4": float(p_mw4),
                "fisher_p_gpx4_3": float(p_fish3),
                "fisher_p_ferro_4": float(p_fish4),
                "ferro_4_details": in_f4[["rank_pos", "pct_rank", "drug_name", "n", "rho", "p", "BH_q", "partial_rho_adj_globalAUC", "partial_p_adj_globalAUC", "rho_curvecurator"]].to_dict(orient="records"),
            }

    (OUT / "ctrp_glioma_lysosome_specificity_summary.json").write_text(
        json.dumps(summary_out, indent=2), encoding="utf-8"
    )
    print(f"\nSaved results to {OUT}")


if __name__ == "__main__":
    main()
