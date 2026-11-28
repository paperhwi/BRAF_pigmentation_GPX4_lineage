"""
v5 new analyses (2026-11-23):
1) Full CTRPv2 pan-drug specificity screen across all 475 melanoma entries (n >= 20;
   428 single agents + 47 combinations; well-measured n >= 35: 443 entries; CurveCurator
   normalized AUC; donor-median aggregation n = 40-42 donors; global non-ferroptosis
   standardized z-AUC adjustment; and mutual pigment vs non-pigment adjustment) for:
   - AXL_minus_MITF_Orig (10-gene AXL minus 9-gene MITF; both exact sign and resistance-aligned MITF_minus_AXL)
   - Melanin_Core5 (benchmark)
   - Melanin_Enzymes3 (TYR, TYRP1, DCT)
   - AXL_minus_MITF_SOX10 (literal 7-gene pigment deletion: AXL10 minus mean[MITF, SOX10])
   - AXL_minus_MITF_Single (AXL10 minus MITF)
   - AXL_minus_NonPigment9 (AXL10 minus 9-gene non-pigment melanocyte ID)
   - Melanocyte_NonPigment9 (standalone 9-gene non-pigment melanocyte ID)
   - MITF_Single (standalone MITF)
   - AXL_Program_Orig10 (standalone 10-gene AXL program)
   on both pan-cancer Z (ddof=1, 1,673 models) and raw log2(TPM+1) scales.

2) Exact melanoma DTP (n = 6 models: M229, M238, M249, M395, M397, SKMEL28) and
   on-drug glioma (n = 3 models: BT-40 5d, STN-49 48h, SU-aGBM5 48h) values for:
   - Fetal neural progenitor / radial glia programs (both Fig. 2a 'CNS NPC/RG' =
     Disjoint_CNS_NPC_RadialGlia [53 genes] AND full Zhong GSE104276 NPC/RG [60 genes]
     & Non-cycling NPC/RG [44 genes])
   - OPC programs (both Fig. 2a 'CNS OPC' = Disjoint_CNS_OPC [18 genes] AND full
     Zhong GSE104276 OPC [60 genes] & Master_CNS_OPC_TFs_Receptors [5 genes])
   - OLIG1 and OLIG2 (Fig. 3a gene-level log2(FPKM+1) / log2(CPM+1) shifts, plus
     acute 48h, DTPP, SDR, and exact 84-assignment permutation P & 47-feature BH q).
"""
from pathlib import Path
import sys
import re
import json
import itertools
import warnings

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

V5 = ROOT / "manuscript_update_20261123"
OUT_AN = V5 / "analysis"
OUT_AN.mkdir(parents=True, exist_ok=True)

D = ROOT / "reanalysis_20261110/data/depmap24Q4"
CTRP_DIR = ROOT / "reanalysis_20261110/data/CTRPv2"
VER18 = ROOT / "verification_20261118"

MEL_CORE5 = ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]
MEL_ENZ3 = ["TYR", "TYRP1", "DCT"]
AXL_10 = ["AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"]
MITF_9 = ["MITF", "MLANA", "PMEL", "TYR", "TYRP1", "DCT", "SOX10", "GPR143", "TRPM1"]
MITF_SOX10 = ["MITF", "SOX10"]
NONPIG_9 = ["SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT", "BCL2", "CDH1", "CDK2", "MET"]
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


def exact_perm_p(mel_vals, gli_vals):
    mel_vals = np.asarray(mel_vals, dtype=float)
    gli_vals = np.asarray(gli_vals, dtype=float)
    all_v = np.concatenate([mel_vals, gli_vals])
    obs = abs(mel_vals.mean() - gli_vals.mean())
    cnt = sum(
        abs(all_v[list(ix)].mean() - np.delete(all_v, list(ix)).mean()) >= obs - 1e-12
        for ix in itertools.combinations(range(len(all_v)), len(mel_vals))
    )
    return cnt / 84.0


def run_part1_ctrp_melanoma_state_vs_pigment():
    print("=========================================================================")
    print("PART 1: FULL CTRPv2 PAN-DRUG SPECIFICITY FOR AXL-MITF & STATE AXES")
    print("=========================================================================")
    needed = sorted(set(MEL_CORE5 + MEL_ENZ3 + AXL_10 + MITF_9 + MITF_SOX10 + NONPIG_9))
    expr = pd.read_csv(
        D / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in needed,
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    z_pan = (expr - expr.mean(axis=0)) / expr.std(axis=0)  # ddof=1 across 1,673 DepMap RNA models

    sc = pd.DataFrame(index=expr.index)
    # Exact pan-Z scores
    sc["Mel5_panZ"] = z_pan[MEL_CORE5].mean(axis=1)
    sc["Enz3_panZ"] = z_pan[MEL_ENZ3].mean(axis=1)
    sc["AXL10_panZ"] = z_pan[AXL_10].mean(axis=1)
    sc["MITF9_panZ"] = z_pan[MITF_9].mean(axis=1)
    sc["MITF1_panZ"] = z_pan["MITF"]
    sc["MITF_SOX10_panZ"] = z_pan[MITF_SOX10].mean(axis=1)
    sc["NonPigment9_panZ"] = z_pan[NONPIG_9].mean(axis=1)

    sc["AXL_minus_MITF_panZ"] = sc["AXL10_panZ"] - sc["MITF9_panZ"]
    sc["MITF_minus_AXL_panZ"] = -sc["AXL_minus_MITF_panZ"]  # resistance-oriented (>0 = higher AUC, matching Mel5)
    sc["AXL_minus_MITF_SOX10_panZ"] = sc["AXL10_panZ"] - sc["MITF_SOX10_panZ"]
    sc["AXL_minus_MITF1_panZ"] = sc["AXL10_panZ"] - sc["MITF1_panZ"]
    sc["AXL_minus_NonPigment9_panZ"] = sc["AXL10_panZ"] - sc["NonPigment9_panZ"]

    # Raw log2(TPM+1) scores
    sc["Mel5_raw"] = expr[MEL_CORE5].mean(axis=1)
    sc["AXL_minus_MITF_raw"] = expr[AXL_10].mean(axis=1) - expr[MITF_9].mean(axis=1)
    sc["AXL_minus_MITF_SOX10_raw"] = expr[AXL_10].mean(axis=1) - expr[MITF_SOX10].mean(axis=1)
    sc["NonPigment9_raw"] = expr[NONPIG_9].mean(axis=1)

    # Map CTRPv2 exactly matching ctrp_glioma_lysosome_specificity.py
    m = pd.read_csv(D / "Model.csv").set_index("ModelID")
    m["lineage_group"] = "Other"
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
    target_cls = {cl for cl, mod in cl2mod.items() if mod in m.index and m.loc[mod, "lineage_group"] == "Melanoma"}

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

    mat = per_mod.pivot(index="ModelID", columns="drug_name", values="area_under_curve")
    mat = mat.loc[mat.index.intersection(sc.index)]
    mat_cc = per_mod.pivot(index="ModelID", columns="drug_name", values="AUC_curvecurator")
    mat_cc = mat_cc.loc[mat_cc.index.intersection(sc.index)]
    donors = m.loc[mat.index, "PatientID"]

    print(f"Matched CTRPv2 melanoma RNA models: {len(mat)} models across {donors.nunique()} donors")
    r_m5_am, _ = stats.spearmanr(sc.loc[mat.index, "Mel5_panZ"], sc.loc[mat.index, "AXL_minus_MITF_panZ"])
    r_m5_ams, _ = stats.spearmanr(sc.loc[mat.index, "Mel5_panZ"], sc.loc[mat.index, "AXL_minus_MITF_SOX10_panZ"])
    r_m5_np9, _ = stats.spearmanr(sc.loc[mat.index, "Mel5_panZ"], sc.loc[mat.index, "NonPigment9_panZ"])
    r_m5_axl, _ = stats.spearmanr(sc.loc[mat.index, "Mel5_panZ"], sc.loc[mat.index, "AXL10_panZ"])
    print(f"Within CTRPv2 melanoma (n={len(mat)}): Mel5 vs AXL-MITF rho={r_m5_am:+.3f}; vs AXL-[MITF,SOX10] rho={r_m5_ams:+.3f}; vs NonPigment9 rho={r_m5_np9:+.3f}; vs AXL10 rho={r_m5_axl:+.3f}")

    non_f_35 = [c for c in mat.columns if c not in FERRO_4 and mat[c].notna().sum() >= 35]
    z_mat = (mat[non_f_35] - mat[non_f_35].mean(axis=0)) / mat[non_f_35].std(axis=0)
    mean_nonf_z = z_mat.mean(axis=1)
    mean_nonf_raw = mat[non_f_35].mean(axis=1)

    features_to_test = [
        ("AXL_minus_MITF_panZ", "neg"),       # higher AXL-MITF -> lower AUC (sensitivity < 0)
        ("MITF_minus_AXL_panZ", "pos"),       # exact sign-flipped orientation (>0 = higher AUC, directly comparable to Mel5)
        ("AXL_minus_MITF_raw", "neg"),
        ("Mel5_panZ", "pos"),
        ("Enz3_panZ", "pos"),
        ("MITF9_panZ", "pos"),
        ("AXL10_panZ", "neg"),
        ("AXL_minus_MITF_SOX10_panZ", "neg"), # literal 7-gene pigment deletion!
        ("AXL_minus_MITF1_panZ", "neg"),
        ("AXL_minus_NonPigment9_panZ", "neg"),
        ("NonPigment9_panZ", "pos"),
        ("MITF1_panZ", "pos"),
    ]

    summary = {}
    valid_20 = [c for c in mat.columns if mat[c].notna().sum() >= 20]
    valid_35 = [c for c in mat.columns if mat[c].notna().sum() >= 35]

    for feat, tail_dir in features_to_test:
        f_vec = sc.loc[mat.index, feat]
        r_gz, p_gz = stats.spearmanr(f_vec, mean_nonf_z, nan_policy="omit")
        r_gr, p_gr = stats.spearmanr(f_vec, mean_nonf_raw, nan_policy="omit")

        # Donor-median matrix & score
        mat_don = mat.groupby(donors).median()
        f_don = f_vec.groupby(donors).median()

        rows = []
        for d in valid_20:
            tmp = pd.DataFrame({"f": f_vec, "y": mat[d]}).dropna()
            r, p = stats.spearmanr(tmp["f"], tmp["y"])
            mz_excl = z_mat.drop(columns=[d]).mean(axis=1) if d in non_f_35 else mean_nonf_z
            pr_g, pp_g, _ = partial_spearman(f_vec, mat[d], pd.DataFrame({"mz": mz_excl}))

            # Mutual adjustment vs Mel5_panZ (or vs AXL_minus_MITF_SOX10_panZ when feat is Mel5_panZ)
            if feat == "Mel5_panZ":
                pr_mut, pp_mut, _ = partial_spearman(f_vec, mat[d], pd.DataFrame({"cov": sc.loc[mat.index, "AXL_minus_MITF_SOX10_panZ"]}))
                pr_mut_am, pp_mut_am, _ = partial_spearman(f_vec, mat[d], pd.DataFrame({"cov": sc.loc[mat.index, "AXL_minus_MITF_panZ"]}))
            else:
                pr_mut, pp_mut, _ = partial_spearman(f_vec, mat[d], pd.DataFrame({"cov": sc.loc[mat.index, "Mel5_panZ"]}))
                pr_mut_am, pp_mut_am = np.nan, np.nan

            tmp_cc = pd.DataFrame({"f": sc.loc[mat_cc.index, feat], "y": mat_cc[d]}).dropna()
            r_cc, p_cc = stats.spearmanr(tmp_cc["f"], tmp_cc["y"]) if len(tmp_cc) >= 20 else (np.nan, np.nan)

            tmp_don = pd.DataFrame({"f": f_don, "y": mat_don[d]}).dropna()
            r_don, p_don = stats.spearmanr(tmp_don["f"], tmp_don["y"]) if len(tmp_don) >= 20 else (np.nan, np.nan)

            rows.append({
                "drug_name": d,
                "is_single_agent": "mol-mol" not in d.lower(),
                "n": len(tmp),
                "n_donors": len(tmp_don),
                "rho": float(r),
                "p": float(p),
                "partial_rho_adj_globalAUC": float(pr_g),
                "partial_p_adj_globalAUC": float(pp_g),
                "partial_rho_mutual_vs_Mel5_or_NoPigState": float(pr_mut),
                "partial_p_mutual_vs_Mel5_or_NoPigState": float(pp_mut),
                "partial_rho_adj_full_AXL_MITF": float(pr_mut_am) if np.isfinite(pr_mut_am) else np.nan,
                "partial_p_adj_full_AXL_MITF": float(pp_mut_am) if np.isfinite(pp_mut_am) else np.nan,
                "rho_curvecurator": float(r_cc),
                "p_curvecurator": float(p_cc),
                "rho_donor_median": float(r_don),
                "p_donor_median": float(p_don),
                "is_gpx4_3": d in GPX4_3,
                "is_ferro_4": d in FERRO_4,
            })

        asc = (tail_dir == "neg")
        cdf = pd.DataFrame(rows).sort_values("rho", ascending=asc).reset_index(drop=True)
        cdf["rank_in_expected_tail"] = np.arange(1, len(cdf) + 1)
        cdf["pct_rank"] = 100.0 * cdf["rank_in_expected_tail"] / len(cdf)
        cdf["BH_q"] = multipletests(cdf["p"], method="fdr_bh")[1]
        cdf["partial_BH_q"] = multipletests(cdf["partial_p_adj_globalAUC"], method="fdr_bh")[1]
        cdf["mutual_BH_q"] = multipletests(cdf["partial_p_mutual_vs_Mel5_or_NoPigState"], method="fdr_bh")[1]

        # Single-agent subset (428) & n>=35 subset (443) & donor-median BH
        sa = cdf[cdf["is_single_agent"]].copy().reset_index(drop=True)
        sa["sa_rank"] = np.arange(1, len(sa) + 1)
        sa["sa_BH_q"] = multipletests(sa["p"], method="fdr_bh")[1]

        n35 = cdf[cdf["n"] >= 35].copy().reset_index(drop=True)
        n35["n35_rank"] = np.arange(1, len(n35) + 1)
        n35["n35_BH_q"] = multipletests(n35["p"], method="fdr_bh")[1]

        don_valid = cdf.dropna(subset=["p_donor_median"]).sort_values("rho_donor_median", ascending=asc).reset_index(drop=True)
        don_valid["don_rank"] = np.arange(1, len(don_valid) + 1)
        don_valid["don_BH_q"] = multipletests(don_valid["p_donor_median"], method="fdr_bh")[1]

        cc_valid = cdf.dropna(subset=["p_curvecurator"]).sort_values("rho_curvecurator", ascending=asc).reset_index(drop=True)
        cc_valid["cc_rank"] = np.arange(1, len(cc_valid) + 1)
        cc_valid["cc_BH_q"] = multipletests(cc_valid["p_curvecurator"], method="fdr_bh")[1]

        if feat in ("AXL_minus_MITF_panZ", "AXL_minus_MITF_raw", "AXL_minus_MITF_SOX10_panZ", "NonPigment9_panZ", "AXL10_panZ", "MITF1_panZ"):
            cdf.to_csv(OUT_AN / f"melanoma_CTRPv2_{feat}_all_entries_n20.csv", index=False)

        print(f"\n--- {feat} (expected ferro tail: {tail_dir}, n_entries={len(cdf)}) ---")
        print(f"  All 475 rho: median={cdf.rho.median():+.3f}, IQR=[{cdf.rho.quantile(0.25):+.3f}, {cdf.rho.quantile(0.75):+.3f}], >0={(cdf.rho>0).sum()}/475 ({(cdf.rho>0).mean()*100:.1f}%)")
        print(f"  Global non-ferro zAUC ({len(non_f_35)} entries): rho={r_gz:+.3f} (P={p_gz:.3f}) | raw AUC: rho={r_gr:+.3f} (P={p_gr:.3f})")
        print(f"  Total BH q<0.05 hits (475): {(cdf.BH_q < 0.05).sum()} (top 10 drugs: {list(cdf.head(8)['drug_name'])})")
        print(f"  Total mutual-adj BH q<0.05 hits: {(cdf.mutual_BH_q < 0.05).sum()} | nominal P<0.01: {(cdf.partial_p_mutual_vs_Mel5_or_NoPigState < 0.01).sum()}")
        for dkey in ["ML162", "(1S,3R)-Rsl3", "ML210", "erastin"]:
            r0 = cdf[cdf.drug_name == dkey].iloc[0]
            rsa = sa[sa.drug_name == dkey].iloc[0]
            rn35 = n35[n35.drug_name == dkey].iloc[0]
            rdon = don_valid[don_valid.drug_name == dkey].iloc[0]
            rcc = cc_valid[cc_valid.drug_name == dkey].iloc[0]
            print(
                f"    {dkey:14s} (n={int(r0.n)}): rank #{int(r0.rank_in_expected_tail):3d}/475 (SA #{int(rsa.sa_rank)}/428, n35 #{int(rn35.n35_rank)}/443, Don #{int(rdon.don_rank)}/{len(don_valid)}, CC #{int(rcc.cc_rank)}/{len(cc_valid)}) | "
                f"rho={r0.rho:+.3f} (P={r0.p:.3g}, BH q={r0.BH_q:.4g}, SA q={rsa.sa_BH_q:.4g}, Don q={rdon.don_BH_q:.4g}) | "
                f"globalAUC-adj={r0.partial_rho_adj_globalAUC:+.3f} (P={r0.partial_p_adj_globalAUC:.3g}) | "
                f"mutual-adj={r0.partial_rho_mutual_vs_Mel5_or_NoPigState:+.3f} (P={r0.partial_p_mutual_vs_Mel5_or_NoPigState:.3g}, q={r0.mutual_BH_q:.3g})"
            )
            if feat == "Mel5_panZ":
                print(f"      [Mel5 adj for FULL AXL-MITF19]: partial_rho={r0.partial_rho_adj_full_AXL_MITF:+.3f} (P={r0.partial_p_adj_full_AXL_MITF:.3g})")

        summary[feat] = {
            "expected_tail": tail_dir,
            "n_entries": int(len(cdf)),
            "median_rho": float(cdf.rho.median()),
            "iqr_rho": [float(cdf.rho.quantile(0.25)), float(cdf.rho.quantile(0.75))],
            "pct_pos": float((cdf.rho > 0).mean() * 100.0),
            "pct_neg": float((cdf.rho < 0).mean() * 100.0),
            "global_nonferro_zAUC_rho": float(r_gz),
            "global_nonferro_zAUC_p": float(p_gz),
            "n_bh_q05": int((cdf.BH_q < 0.05).sum()),
            "top10_entries": cdf.head(10)[["rank_in_expected_tail", "drug_name", "n", "rho", "p", "BH_q"]].to_dict(orient="records"),
            "ferro_4": cdf[cdf.is_ferro_4].to_dict(orient="records"),
        }

    (OUT_AN / "melanoma_state_vs_pigment_pan_drug_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )


def run_part2_dtp_npc_opc_olig_exact_numbers():
    print("\n=========================================================================")
    print("PART 2: EXACT MELANOMA DTP & GLIOMA VALUES FOR NPC/RG, OPC, OLIG1, OLIG2")
    print("=========================================================================")
    f2 = pd.read_csv(ROOT / "manuscript_update_20261122/figures/source_data/Fig2a_model_scores.csv")
    f3 = pd.read_csv(ROOT / "manuscript_update_20261122/figures/source_data/Fig3a_gene_effects.csv")
    s4_path = sorted((ROOT / "manuscript_update_20261122/supplement").glob("S4_*"))[0]
    s4 = pd.read_csv(s4_path)

    print("--- S4 catalog entries for NPC/RG, OPC, OLIG1, OLIG2 ---")
    hit_s4 = s4[s4["feature"].str.contains("NPC|OPC|OLIG", case=False, na=False)]
    print(hit_s4.to_string(index=False))

    prog_feats = [
        "Disjoint_CNS_NPC_RadialGlia",           # Plotted in Fig. 2a as "CNS NPC/RG" (53 genes)
        "Dev_CNS_NPC_Zhong_GSE104276_Full",      # Full Zhong NPC/RG (60 genes, includes cell-cycle overlap)
        "Dev_CNS_NPC_Zhong_GSE104276_NonCycling",# Non-cycling Zhong NPC/RG (44 genes)
        "Disjoint_CNS_OPC",                      # Plotted in Fig. 2a as "CNS OPC" (18 genes)
        "Dev_CNS_OPC_Zhong_GSE104276_Full",      # Full Zhong OPC (60 genes)
        "Master_CNS_OPC_TFs_Receptors",          # Curated 5-gene OPC TF/receptor panel (OLIG1, OLIG2, PDGFRA, SOX10, NKX2-2)
    ]
    rows_out = []
    print("\n--- Per-model & summary values for CNS NPC/RG and OPC programs (DTP melanoma vs primary glioma) ---")
    for pf in prog_feats:
        mel = f2[(f2.lineage == "Melanoma") & (f2.feature == pf)].set_index("model")["score"]
        gli = f2[(f2.lineage == "Glioma") & (f2.feature == pf)].set_index("model")["score"]
        ep = exact_perm_p(mel.values, gli.values)
        print(f"\n  [{pf}]")
        print(f"    Melanoma DTP (n=6): mean={mel.mean():+.4f} (SD={mel.std(ddof=1):.4f}, SEM={mel.sem():.4f}, median={mel.median():+.4f}, range={mel.min():+.4f} to {mel.max():+.4f}, pos={(mel>0).sum()}/6)")
        print("      Per-model:", {k: round(float(v), 4) for k, v in mel.items()})
        print(f"    Glioma on-drug (n=3): mean={gli.mean():+.4f} (range={gli.min():+.4f} to {gli.max():+.4f}, pos={(gli>0).sum()}/3)")
        print("      Per-model:", {k: round(float(v), 4) for k, v in gli.items()})
        print(f"    Exact 84-assignment permutation P = {ep:.4f}")
        rows_out.append({
            "type": "program", "feature": pf,
            "mel_DTP_mean": float(mel.mean()), "mel_DTP_median": float(mel.median()),
            "mel_DTP_min": float(mel.min()), "mel_DTP_max": float(mel.max()),
            "mel_n_pos": int((mel > 0).sum()),
            "gli_mean": float(gli.mean()), "gli_min": float(gli.min()), "gli_max": float(gli.max()),
            "exact_perm_p": float(ep),
        })

    print("\n--- Per-model & summary values for OLIG1 and OLIG2 (Fig. 3a) ---")
    gd_all = pd.read_csv(VER18 / "lineage/gene_deltas_original_scale.csv.gz")
    for g in ["OLIG1", "OLIG2"]:
        mel = f3[(f3.lineage == "Melanoma") & (f3.gene == g)].set_index("model")["delta"]
        gli = f3[(f3.lineage == "Glioma") & (f3.gene == g)].set_index("model")["delta"]
        ep = exact_perm_p(mel.values, gli.values)
        print(f"\n  [{g}]")
        print(f"    Melanoma DTP (n=6): mean={mel.mean():+.4f} (SD={mel.std(ddof=1):.4f}, SEM={mel.sem():.4f}, median={mel.median():+.4f}, range={mel.min():+.4f} to {mel.max():+.4f}, neg={(mel<0).sum()}/6)")
        print("      Per-model:", {k: round(float(v), 4) for k, v in mel.items()})
        print(f"    Glioma on-drug (n=3): mean={gli.mean():+.4f} (range={gli.min():+.4f} to {gli.max():+.4f})")
        print("      Per-model:", {k: round(float(v), 4) for k, v in gli.items()})
        print(f"    Exact 84-assignment permutation P = {ep:.4f}")
        # Check across other melanoma stages (48h, DTPP, SDR) too!
        for cond in ["BRAFi2D", "DTP", "DTPP", "SDR"]:
            sub_c = gd_all[(gd_all.lineage == "Melanoma") & (gd_all.gene == g) & (gd_all.condition == cond)]
            if len(sub_c):
                print(f"      Melanoma stage {cond:8s} (n={len(sub_c)}): mean={sub_c.delta.mean():+.4f}, range=[{sub_c.delta.min():+.4f}, {sub_c.delta.max():+.4f}]")
        rows_out.append({
            "type": "gene", "feature": g,
            "mel_DTP_mean": float(mel.mean()), "mel_DTP_median": float(mel.median()),
            "mel_DTP_min": float(mel.min()), "mel_DTP_max": float(mel.max()),
            "mel_n_pos": int((mel > 0).sum()),
            "gli_mean": float(gli.mean()), "gli_min": float(gli.min()), "gli_max": float(gli.max()),
            "exact_perm_p": float(ep),
        })

    pd.DataFrame(rows_out).to_csv(OUT_AN / "melanoma_DTP_NPC_OPC_OLIG1_OLIG2_exact_values.csv", index=False)


if __name__ == "__main__":
    run_part1_ctrp_melanoma_state_vs_pigment()
    run_part2_dtp_npc_opc_olig_exact_numbers()
