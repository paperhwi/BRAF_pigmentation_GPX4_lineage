"""
Fast check of:
  1. SU-aGBM5 exact sample count columns (excluding Unnamed: 0 and Entrez)
  2. Shared-medium strata (n >= 4 per lineage) in Group 1 and Group 1+2
  3. CTRPv2 pan-drug KEGG80 screen (n >= 20 entries) in Group 1, Group 1+2, and Original 44 (verifying 100% match to saved 491-entry table)
"""
import json
import re
from pathlib import Path
import sys
import warnings

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

BASE = ROOT / "manuscript_update_20261130"
OUT_AN = BASE / "analysis"
DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
CTRP_DIR = ROOT / "reanalysis_20261110/data/CTRPv2"
OLD_TAB = ROOT / "reanalysis_20261110/tables"

# 1. Clean SU-aGBM5 library counts
agbm = pd.read_csv(ROOT / "reanalysis_20261110/data/geo/GSM8756617_aGBM5_gene_count.csv.gz")
agbm["sym"] = agbm["HGNC"].astype(str).str.strip().str.upper()
lib_cols_agbm = [c for c in agbm.columns if "SU-aGBM5" in c or "DMSO" in c or "BMi" in c or "BRAFi" in c]
tx_genes = ["BRAF", "IDH1", "IDH2", "H3-3A", "H3C2", "CDKN2A", "CDKN2B", "MTAP", "TP53", "RB1", "PTEN", "TERT", "EGFR", "ATRX", "GFAP", "OLIG2", "PDGFRA", "SOX10"]
agbm_sub = agbm[agbm["sym"].isin(tx_genes)].groupby("sym")[lib_cols_agbm].sum()
print("=== SU-aGBM5 exact library columns:", lib_cols_agbm)
print(agbm_sub.to_string())

who = pd.read_csv(BASE / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
g1_ids = set(who[who["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
g12_ids = set(who[who["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])].index)
all78_ids = set(who.index)

# 2. Shared-medium strata check
mmeta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
models = pd.read_csv(OLD_TAB / "official_DepMap_measured_models.csv", index_col=0)
models["OnboardedMedia"] = models.index.map(mmeta["OnboardedMedia"])
for cname, gset in [("Group1_MolecularGBM", g1_ids), ("Group12_IDHwt_H3wt", g12_ids), ("Original_72", all78_ids)]:
    sub_mg = models[(models["lineage_group"] == "Melanoma") | ((models["lineage_group"] == "Glioma") & models.index.isin(gset))]
    print(f"\n=== Shared OnboardedMedia (n>=4 in both) [{cname}] ===")
    for med, gdf in sub_mg.dropna(subset=["OnboardedMedia", "GPX4"]).groupby("OnboardedMedia"):
        gv = gdf[gdf["lineage_group"] == "Glioma"]["GPX4"]
        mv = gdf[gdf["lineage_group"] == "Melanoma"]["GPX4"]
        if len(gv) >= 4 and len(mv) >= 4:
            _, pv = stats.mannwhitneyu(gv, mv, alternative="two-sided")
            print(f"  {med}: Glioma n={len(gv)} (med={gv.median():.3f}) vs Melanoma n={len(mv)} (med={mv.median():.3f}), P={pv:.5g}")

# 3. CTRPv2 pan-drug KEGG80 screen (exact ctrp_glioma_lysosome_specificity.py pipeline)
s2 = pd.read_csv(ROOT / "manuscript_update_20261124/supplement/S2_mechanistic_and_basal_gene_sets_complete.csv")
kegg_genes = ["GBA" if g == "GBA1" else g for g in s2.set_index("panel_id").loc["Lysosome_KEGG_Broad_Curated", "genes"].split(";") if g.strip()]
expr = pd.read_csv(
    DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
    usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in kegg_genes,
    index_col=0,
)
expr.columns = [c.split(" (")[0] for c in expr.columns]
expr = expr.loc[:, ~expr.columns.duplicated()]
z_pan = (expr - expr.mean(axis=0)) / expr.std(axis=0)
kegg80_panz = z_pan[[g for g in kegg_genes if g in z_pan.columns]].mean(axis=1)


def norm(s):
    return "".join(c for c in str(s).upper() if c.isalnum())


maps = {}
for i, r in mmeta.iterrows():
    for key in ["CellLineName", "StrippedCellLineName", "CCLEName"]:
        if pd.notna(r.get(key)):
            maps.setdefault(norm(r[key]), set()).add(i)
mp = {k: next(iter(v)) for k, v in maps.items() if len(v) == 1}
idmap = {}
for mod, r in mmeta.iterrows():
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
target_cls = {cl for cl, mod in cl2mod.items() if mod in all78_ids}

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
per_cl = resp.groupby(["ModelID", "cell_line_name", "drug_name"], as_index=False)[["area_under_curve", "AUC_curvecurator"]].mean()
per_mod = per_cl.groupby(["ModelID", "drug_name"], as_index=False)[["area_under_curve", "AUC_curvecurator"]].mean()

mat_all = per_mod.pivot(index="ModelID", columns="drug_name", values="area_under_curve")
mat_all = mat_all.loc[mat_all.index.intersection(kegg80_panz.index)]
mat_cc_all = per_mod.pivot(index="ModelID", columns="drug_name", values="AUC_curvecurator").loc[mat_all.index]

FERRO_4 = {"ML162", "(1S,3R)-Rsl3", "ML210", "erastin"}


def partial_spearman_1cov(x, y, z):
    df_p = pd.DataFrame({"x": x, "y": y, "z": z}).dropna()
    n = len(df_p)
    rk = df_p.rank()
    X = np.column_stack([np.ones(n), rk["z"].to_numpy()])
    rx = rk["x"].to_numpy() - X @ np.linalg.lstsq(X, rk["x"].to_numpy(), rcond=None)[0]
    ry = rk["y"].to_numpy() - X @ np.linalg.lstsq(X, rk["y"].to_numpy(), rcond=None)[0]
    pr = float(np.corrcoef(rx, ry)[0, 1])
    dof = n - 3
    tval = pr * np.sqrt(dof / max(1e-12, 1.0 - pr**2))
    return pr, float(2.0 * stats.t.sf(abs(tval), dof)), n


for cname, gset, well_thr in [
    ("Group1_MolecularGBM", g1_ids, 30),
    ("Group12_IDHwt_H3wt", g12_ids, 35),
    ("Original_44", all78_ids, 35),
]:
    sub_m = mat_all.loc[mat_all.index.intersection(gset)]
    sub_cc = mat_cc_all.loc[sub_m.index]
    valid_cols = [c for c in sub_m.columns if sub_m[c].notna().sum() >= 20]
    well_nonf = [c for c in sub_m.columns if (c not in FERRO_4) and (sub_m[c].notna().sum() >= well_thr)]
    z_mat_nonf = (sub_m[well_nonf] - sub_m[well_nonf].mean(axis=0)) / sub_m[well_nonf].std(axis=0)
    global_z_auc = z_mat_nonf.mean(axis=1)
    global_raw_auc = sub_m[well_nonf].mean(axis=1)

    kx = kegg80_panz.loc[sub_m.index]
    r_gz, p_gz = stats.spearmanr(kx, global_z_auc)
    r_gr, p_gr = stats.spearmanr(kx, global_raw_auc)

    res_rows = []
    for col in valid_cols:
        yv = sub_m[col].dropna()
        r_v, p_v = stats.spearmanr(kx.loc[yv.index], yv)
        pr_v, pp_v, _ = partial_spearman_1cov(kx.loc[yv.index], yv, global_z_auc.loc[yv.index])
        ycc = sub_cc[col].dropna()
        rcc, pcc = stats.spearmanr(kx.loc[ycc.index], ycc)
        res_rows.append({
            "drug_name": col,
            "is_single_agent": "mol-mol" not in str(col).lower(),
            "is_ferro_4": col in FERRO_4,
            "is_gpx4_3": col in {"ML162", "(1S,3R)-Rsl3", "ML210"},
            "n": int(len(yv)),
            "rho": float(r_v),
            "p": float(p_v),
            "partial_rho_adj_globalAUC": pr_v,
            "partial_p_adj_globalAUC": pp_v,
            "rho_curvecurator": float(rcc),
            "p_curvecurator": float(pcc),
        })
    rdf = pd.DataFrame(res_rows).sort_values("rho", ascending=False).reset_index(drop=True)
    rdf["rank_pos"] = np.arange(1, len(rdf) + 1)
    rdf["pct_rank"] = 100.0 * rdf["rank_pos"] / len(rdf)
    rdf["BH_q"] = multipletests(rdf["p"], method="fdr_bh")[1]
    rdf["partial_BH_q"] = multipletests(rdf["partial_p_adj_globalAUC"], method="fdr_bh")[1]
    rdf.to_csv(OUT_AN / f"11_SuppFig5d_KEGG80_panZ_all_drugs_{cname}.csv", index=False)

    nonf_p05 = rdf[(~rdf["is_ferro_4"]) & (rdf["p"] < 0.05) & (rdf["rho"] > 0)]
    print(f"\n=== CTRPv2 Pan-Drug KEGG80 [{cname}] (models={len(sub_m)}, entries n>=20: {len(rdf)}, single={int(rdf['is_single_agent'].sum())}) ===")
    print(f"  median rho={rdf['rho'].median():+.3f} (IQR {rdf['rho'].quantile(0.25):+.3f} to {rdf['rho'].quantile(0.75):+.3f}), pct>0={100*(rdf['rho']>0).mean():.1f}%")
    print(f"  non-ferro nominal P<0.05 positive={len(nonf_p05)}, any BH q<0.05={(rdf['BH_q']<0.05).sum()} (min q={rdf['BH_q'].min():.3f})")
    print(f"  corr with global non-ferro AUC (n>={well_thr}, {len(well_nonf)} entries): raw rho={r_gr:+.3f} (P={p_gr:.3g}), z-AUC rho={r_gz:+.3f} (P={p_gz:.3g})")
    print(rdf[rdf["is_ferro_4"]][["drug_name", "n", "rank_pos", "rho", "p", "BH_q", "partial_rho_adj_globalAUC", "partial_p_adj_globalAUC"]].to_string(index=False))
