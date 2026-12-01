"""Recompute every S7 global AUC adjustment directly from DepMap and CTRPv2."""
import argparse
from pathlib import Path
import json
import re

ROOT = Path(__file__).resolve().parents[2]

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

S7 = "S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv"
FERRO = {"ML162", "(1S,3R)-Rsl3", "ML210", "erastin"}
GROUP1 = "WHO2021_Group1_Molecular_GBM"
GROUP12 = "WHO2021_Group12_IDHwt_H3wt_Glioma"
BROAD = "Sensitivity_Broad_Diffuse_Glioma_Excl_LN464_44"
LN464 = "ACH-000676"


def norm(value):
    return "".join(char for char in str(value).upper() if char.isalnum())


def read_auc(ctrp, meta, eligible_ids):
    aliases, rrids = {}, {}
    for mid, row in meta.iterrows():
        for key in ("CellLineName", "StrippedCellLineName", "CCLEName"):
            if pd.notna(row[key]):
                aliases.setdefault(norm(row[key]), set()).add(mid)
        rrid = re.search(r"CVCL_\w+", str(row["RRID"]))
        if rrid:
            rrids.setdefault(rrid.group(), set()).add(mid)
    aliases = {k: next(iter(v)) for k, v in aliases.items() if len(v) == 1}
    rrids = {k: next(iter(v)) for k, v in rrids.items() if len(v) == 1}
    mapping = {}
    names = pd.read_csv(ctrp / "cell_line_names.csv").drop_duplicates("cell_line_name")
    for row in names.itertuples():
        by_name = aliases.get(norm(row.cell_line_name))
        by_id = rrids.get(str(row.cellosaurus_id))
        if by_name and by_id and by_name != by_id:
            continue
        if (mid := by_id or by_name) in eligible_ids:
            mapping[row.cell_line_name] = mid
    rows = pd.concat([
        chunk[chunk["cell_line_name"].isin(mapping)]
        for chunk in pd.read_csv(
            ctrp / "CTRPv2.csv",
            usecols=["cell_line_name", "drug_name", "area_under_curve"],
            chunksize=100_000,
        )
    ])
    rows["ModelID"] = rows["cell_line_name"].map(mapping)
    by_alias = rows.groupby(["ModelID", "cell_line_name", "drug_name"])["area_under_curve"].mean()
    return by_alias.groupby(["ModelID", "drug_name"]).mean().unstack()


def read_scores(depmap):
    panels = {
        "Lysosome_KEGG_80_panZ": None,
        "Pigmentation_Core5_panZ": "TYR TYRP1 DCT PMEL MLANA".split(),
        "Melanocyte_NonPigment_9_panZ": "SOX10 PAX3 TFAP2A EDNRB KIT BCL2 CDH1 CDK2 MET".split(),
        "AXL10": "AXL NGFR WNT5A EGFR NRG1 LOXL2 FN1 TGFBI SERPINE1 FOSL1".split(),
        "MITF9": "MITF MLANA PMEL TYR TYRP1 DCT SOX10 GPR143 TRPM1".split(),
        "MITF_SOX10": ["MITF", "SOX10"],
    }
    s2 = pd.read_csv(ROOT / "supplement/S2_mechanistic_and_basal_gene_sets_complete.csv").set_index("panel_id")
    panels["Lysosome_KEGG_80_panZ"] = [
        "GBA" if gene == "GBA1" else gene
        for gene in s2.loc["Lysosome_KEGG_Broad_Curated", "genes"].split(";") if gene
    ]
    needed = {gene for panel in panels.values() for gene in panel}
    expr = pd.read_csv(
        depmap / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        index_col=0, usecols=lambda col: col in ("", "Unnamed: 0") or col.split(" (")[0] in needed,
    )
    expr.columns = expr.columns.str.split(" (", regex=False).str[0]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    assert len(expr) == 1673 and LN464 in expr.index
    z = (expr - expr.mean()) / expr.std(ddof=1)
    scores = pd.DataFrame({
        name: z[[g for g in genes if g in z]].mean(axis=1)
        for name, genes in panels.items()
    })
    assert sum(g in z for g in panels["Lysosome_KEGG_80_panZ"]) == 80
    scores["AXL_minus_MITF_19_panZ"] = scores["AXL10"] - scores["MITF9"]
    scores["AXL_minus_MITF_SOX10_panZ"] = scores["AXL10"] - scores["MITF_SOX10"]
    return scores


def partial_spearman(x, y, z):
    ranks = pd.concat([x, y, z], axis=1).dropna().rank().to_numpy()
    cov = np.column_stack([np.ones(len(ranks)), ranks[:, 2]])
    primary = ranks[:, :2]
    resid = primary - cov @ np.linalg.lstsq(cov, primary, rcond=None)[0]
    rho = np.corrcoef(resid.T)[0, 1]
    df = len(ranks) - 3
    p = 2 * stats.t.sf(abs(rho) * np.sqrt(df / max(1e-12, 1 - rho**2)), df)
    return rho, p, len(ranks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depmap-dir", type=Path, required=True, help="Extracted DepMap Public 24Q4 input directory")
    parser.add_argument("--ctrp-dir", type=Path, required=True, help="Extracted drevalpy CTRPv2 input directory")
    parser.add_argument("--out", type=Path, required=True, help="Output directory for the reproduced tables")
    args = parser.parse_args()
    depmap, ctrp, out = args.depmap_dir, args.ctrp_dir, args.out
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(depmap / "Model.csv").set_index("ModelID")
    who = pd.read_csv(ROOT / "results/who2021_reanalysis_20261130/WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
    g1 = set(who.index[who["WHO2021_Group"].str.startswith("Group 1:")])
    g12 = set(who.index[who["WHO2021_Group"].str.startswith(("Group 1:", "Group 2:"))])
    ids = {
        GROUP1: g1, GROUP12: g12, BROAD: set(who.index) - {LN464},
        "Melanoma": set(meta.index[meta["OncotreePrimaryDisease"].eq("Melanoma")]) - {LN464},
    }
    mat = read_auc(ctrp, meta, ids[BROAD] | ids["Melanoma"])
    scores = read_scores(depmap)
    reference_path = ROOT / "supplement" / S7
    if (out / S7).resolve() == reference_path:
        parser.error("--out must differ from the published supplement directory")
    prior = pd.read_csv(reference_path)
    results, summary = [], []
    for (cohort, predictor), prev in prior.groupby(["cohort", "predictor"], sort=False):
        auc = mat.loc[sorted(set(mat.index) & ids[cohort] & set(scores.index))]
        x = scores.loc[auc.index, predictor]
        min_models = 30 if cohort == GROUP1 else 35
        n_measured = auc.count()
        background = [drug for drug in auc if drug not in FERRO and n_measured[drug] >= min_models]
        raw = auc[background]
        z = (raw - raw.mean()) / raw.std(ddof=1)
        assert set(prev["drug_name"]) == set(n_measured.index[n_measured >= 20])
        adjusted, n_check, rho_check, p_check = [], [], [], []
        for drug in prev["drug_name"]:
            y = auc[drug].dropna()
            control = z.drop(columns=drug, errors="ignore").mean(axis=1)
            adj_rho, adj_p, adj_n = partial_spearman(x, y, control)
            unadj = stats.spearmanr(x.loc[y.index], y)
            n_check.append(len(y))
            rho_check.append(unadj.statistic)
            p_check.append(unadj.pvalue)
            adjusted.append((adj_rho, adj_p, adj_n, len(background) - int(drug in background), drug in background))
        np.testing.assert_array_equal(n_check, prev["n"])
        np.testing.assert_allclose(rho_check, prev["rho"], atol=1e-13)
        np.testing.assert_allclose(p_check, prev["p"], atol=1e-13)
        np.testing.assert_allclose(multipletests(p_check, method="fdr_bh")[1], prev["BH_q"], atol=1e-12)
        revised = prev.copy()
        cols = ["partial_rho_adj_globalAUC", "partial_p_adj_globalAUC", "partial_n",
                "global_AUC_background_n_after_exclusion", "endpoint_removed_from_background"]
        revised[cols] = pd.DataFrame(adjusted, columns=cols, index=revised.index)
        revised["partial_BH_q"] = multipletests(revised["partial_p_adj_globalAUC"], method="fdr_bh")[1]
        revised["global_AUC_background_min_models"] = min_models
        revised["global_AUC_background_n_before_endpoint_exclusion"] = len(background)
        revised["global_AUC_adjustment"] = "Endpoint-excluded non-ferroptosis mean z-AUC"
        results.append(revised)
        raw_corr = stats.spearmanr(x, raw.mean(axis=1))
        z_corr = stats.spearmanr(x, z.mean(axis=1))
        nonferro = revised.loc[~revised["is_ferro_4"]]
        summary.append({
            "cohort": cohort, "predictor": predictor, "models": len(auc), "entries": len(revised),
            "background_min_models": min_models, "background_entries": len(background),
            "global_raw_rho": raw_corr.statistic, "global_raw_p": raw_corr.pvalue,
            "global_z_rho": z_corr.statistic, "global_z_p": z_corr.pvalue,
            "min_BH_q": revised["BH_q"].min(), "min_adjusted_BH_q": revised["partial_BH_q"].min(),
            "BH_hits": int(revised["BH_q"].lt(.05).sum()),
            "adjusted_BH_hits": int(revised["partial_BH_q"].lt(.05).sum()),
            "adjusted_positive_nominal_nonferro": int(
                (nonferro["partial_p_adj_globalAUC"].lt(.05) & nonferro["partial_rho_adj_globalAUC"].gt(0)).sum()
            ),
        })
    result = pd.concat(results, ignore_index=True)
    adjusted_cols = ["partial_rho_adj_globalAUC", "partial_p_adj_globalAUC", "partial_BH_q",
                     "partial_n", "global_AUC_background_n_after_exclusion"]
    np.testing.assert_allclose(result[adjusted_cols], prior[adjusted_cols], atol=1e-12)
    np.testing.assert_array_equal(result["endpoint_removed_from_background"], prior["endpoint_removed_from_background"])
    result.to_csv(out / S7, index=False)
    pd.DataFrame(summary).to_csv(out / "SuppFig5d_background_summary.csv", index=False)
    print(pd.DataFrame(summary).round(6).to_string(index=False))
    print(result.loc[result["is_ferro_4"], ["cohort", "predictor", "drug_name",
          "partial_rho_adj_globalAUC", "partial_p_adj_globalAUC", "partial_BH_q"]].round(6).to_string(index=False))
    print(json.dumps({"verified_unadjusted_entries": len(result), "predictor_cohort_families": len(summary)}))


if __name__ == "__main__":
    main()
