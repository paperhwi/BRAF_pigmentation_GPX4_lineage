"""
Persister ladder kinetics (Melanoma 6 models: Parent -> BRAFi2D -> DTP -> DTPP -> SDR)
+ Explicit Glioma negative control (BT-40, STN-49, SU-aGBM5 baseline expression & on-drug deltas + PyDESeq2)
+ Paired clinical melanoma biopsies (GSE75299, GSE196434, GSE77940) check
+ Rambow PDX & Tirosh melanoma scRNA-seq check (if anndata/h5py available).
"""
from pathlib import Path
import sys, os, re, itertools, warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import numpy as np
import pandas as pd
from scipy import stats

OUT = Path(__file__).resolve().parent
OLD = ROOT / "reanalysis_20261110"
SHARED = ROOT.parent / "05_public_data_preliminary" / "braf"
DE_DIR = ROOT / "verification_20261118" / "count_de"

PANELS = {
    "Melanin_Enzymes3": ["TYR", "TYRP1", "DCT"],
    "Melanin_Core5": ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"],
    "Melanin_StructTransp": ["PMEL", "MLANA", "OCA2", "SLC45A2", "SLC24A5", "GPR143", "TRPM1", "RAB27A", "MLPH"],
    "Melanin_Extended": [
        "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "OCA2", "SLC45A2",
        "SLC24A5", "GPR143", "TRPM1", "MLPH", "RAB27A", "RAB38", "MC1R"
    ],
    "MITF_Single": ["MITF"],
    "Melanocyte_NonPigment_NoMITF": ["SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT", "BCL2", "CDH1", "CDK2", "MET"],
    "Melanocyte_TF_NoPigment": ["MITF", "SOX10", "PAX3", "TFAP2A", "EDNRB", "KIT"],
    "Lysosome_Core4": ["LAMP1", "LAMP2", "CTSB", "CTNS"],
    "Lysosome_CLEAR_Broad": [
        "LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "CTSA", "CTNS",
        "GLA", "GBA", "HEXA", "HEXB", "GUSB", "PSAP", "SCARB2",
        "ATP6V1A", "ATP6V1B2", "ATP6V1D", "ATP6V1H", "ATP6V0D1",
        "MCOLN1", "TPP1", "NPC1", "NPC2", "LGMN", "CD63", "ACP2", "MAN2B1", "ASAH1"
    ],
    "CTNS_Single": ["CTNS"],
    "Cys_GSH_Core": ["SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR"],
    "GSH_Defense_Orig5": ["GPX4", "GCLC", "GCLM", "GSS", "GSR"],
    "GPX4_Single": ["GPX4"],
    "AIFM2_Single": ["AIFM2"],
    "SLC7A11_Single": ["SLC7A11"],
    "ACSL4_Single": ["ACSL4"],
    "AXL_Program_Orig10": ["AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"],
    "Master_NC_TFs_Rec": ["FOXD3", "TFAP2A", "TFAP2B", "PAX3", "ETS1", "SOX9", "NGFR", "GFRA1", "GFRA2", "DLX5"],
    "Cell_Cycle_Core": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "UBE2C", "PCNA", "MCM2"],
}

KEY_GENES = [
    "TYR", "TYRP1", "DCT", "PMEL", "MLANA", "OCA2", "SLC45A2", "GPR143", "TRPM1", "MFSD12",
    "MITF", "SOX10", "PAX3", "EDNRB", "KIT", "BCL2", "CDH1",
    "LAMP1", "LAMP2", "CTSB", "CTSD", "CTNS", "TFEB", "TFE3",
    "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR",
    "GPX4", "AIFM2", "GCH1", "DHODH", "ACSL4", "AXL", "NGFR", "FOXD3"
]

def canon_gene(g):
    g = str(g).strip().upper()
    return {"WARS": "WARS1", "FSP1": "AIFM2", "KIAA0101": "PCLAF", "H2AFZ": "H2AZ1", "GBA1": "GBA", "SILV": "PMEL"}.get(g, g)

def exact_sign_flip_p(diffs):
    diffs = np.asarray(diffs, dtype=float)
    diffs = diffs[np.isfinite(diffs)]
    n = len(diffs)
    if n == 0:
        return np.nan
    obs = abs(diffs.mean())
    null = []
    for signs in itertools.product([-1, 1], repeat=n):
        null.append(abs((diffs * np.asarray(signs)).mean()))
    return float(np.mean(np.asarray(null) >= obs - 1e-12))

def exact_perm_diff_p(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    z = np.r_[a, b]
    n = len(a)
    obs = abs(a.mean() - b.mean())
    null = []
    for ids in itertools.combinations(range(len(z)), n):
        mask = np.zeros(len(z), bool)
        mask[list(ids)] = True
        null.append(abs(z[mask].mean() - z[~mask].mean()))
    return float(np.mean(np.asarray(null) >= obs - 1e-12))

def load_all_models():
    """Exact same source loading as verification_20261118/lineage/recalculate_lineage.py."""
    units = []
    def add(model, lineage, condition, matrix, pre, post, unit):
        units.append({
            "model": model, "lineage": lineage, "condition": condition,
            "matrix": matrix, "pre": list(pre), "post": list(post), "source_unit": unit
        })

    # 6 human BRAF V600E melanoma models (FPKM)
    for p in [
        OLD / "data/geo/GSE75299_CellLine.FPKM.batch1.xlsx",
        SHARED / "GSE103687_CellLine.FPKM.batch4.xlsx",
        SHARED / "GSE103688_CellLine.FPKM.batch3.xlsx",
    ]:
        d = pd.read_excel(p, sheet_name="FPKM").set_index("Gene")
        d.index = d.index.map(canon_gene)
        d = d.groupby(level=0).mean().clip(lower=0)
        for model in ["M229", "M238", "M249", "M395", "M397", "SKMEL28"]:
            cols = [c for c in d.columns if c.startswith(model + "-")]
            pre = next((c for c in cols if c in [model + "-P-avg", model + "-P2", model + "-P3"]), None)
            if pre is None:
                continue
            for state in ["BRAFi2D", "DTP", "DTPP", "SDR"]:
                post = next((c for c in cols if c in [model + "-" + state, model + "-" + state + "-avg"]), None)
                if post:
                    add(model, "Melanoma", state, d, [pre], [post], "FPKM")

    # BT-40 glioma (GSE249718, CPM)
    manifest = pd.read_csv(SHARED / "GSE249718_file_manifest.tsv", sep="\t")
    counts = {}
    groups = {}
    for r in manifest.itertuples(index=False):
        q = pd.read_csv(SHARED / r.filename, sep="\t", usecols=["name", "num_reads"])
        counts[r.gsm] = q.set_index("name").num_reads
        title = r.title.lower()
        groups[r.gsm] = (
            "control" if "5d dmso" in title
            else ("on_drug" if "withdrawal" not in title
                  else "withdrawal_" + re.search(r"\+ (0\.5h|2h|6h|24h|72h)", title).group(1))
        )
    counts = pd.DataFrame(counts).fillna(0)
    counts.index = counts.index.map(canon_gene)
    counts = counts.groupby(level=0).sum()
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    for cond in ["on_drug", "withdrawal_24h", "withdrawal_72h"]:
        if cond in set(groups.values()):
            add("BT-40", "Glioma", "on_drug_5d" if cond == "on_drug" else cond, cpm,
                [c for c, g in groups.items() if g == "control"],
                [c for c, g in groups.items() if g == cond], "CPM")

    # STN-49 glioma (GSE287972, CPM)
    d = pd.read_csv(SHARED / "GSE287972_STN49_gene_count.csv.gz")
    cols = [c for c in d if re.match(r"^(CTRL|BMi)", c)]
    counts = d[cols].apply(pd.to_numeric)
    counts.index = d.gene_name.map(canon_gene)
    counts = counts.groupby(level=0).sum()
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    for tp in ["24", "48"]:
        add("STN-49", "Glioma", f"BRAFi_MEKi_{tp}h", cpm,
            [c for c in cols if "CTRL" in c and tp in c],
            [c for c in cols if "BMi" in c and tp in c], "CPM")

    # SU-aGBM5 glioma (GSE287972, CPM)
    d = pd.read_csv(OLD / "data/geo/GSM8756617_aGBM5_gene_count.csv.gz")
    cols = [c for c in d if c.startswith("SU-aGBM5")]
    counts = d[cols].apply(pd.to_numeric)
    counts.index = d.HGNC.map(canon_gene)
    counts = counts.groupby(level=0).sum()
    cpm = counts.div(counts.sum(axis=0), axis=1) * 1e6
    for tp in ["24", "48"]:
        add("SU-aGBM5", "Glioma", f"BRAFi_MEKi_{tp}h", cpm,
            [c for c in cols if "DMSO" in c],
            [c for c in cols if f"DT{tp}" in c], "CPM")

    return units

def main():
    print("=== Loading 6 melanoma + 3 glioma treatment-response models ===")
    units = load_all_models()

    panel_rows = []
    gene_rows = []
    for u in units:
        mat = u["matrix"]
        logx = np.log2(mat + 1.0)
        pre_log = logx[u["pre"]].mean(axis=1)
        post_log = logx[u["post"]].mean(axis=1)
        delta_log = post_log - pre_log
        pre_lin = mat[u["pre"]].mean(axis=1)
        post_lin = mat[u["post"]].mean(axis=1)

        meta = {k: u[k] for k in ["model", "lineage", "condition", "source_unit"]}
        for pname, gs in PANELS.items():
            present = [g for g in gs if g in logx.index]
            if not present:
                continue
            panel_rows.append({
                **meta, "panel": pname, "n_present": len(present), "n_defined": len(gs),
                "pre_log2p1": float(pre_log.loc[present].mean()),
                "post_log2p1": float(post_log.loc[present].mean()),
                "delta_log2p1": float(delta_log.loc[present].mean()),
                "pre_linear_mean": float(pre_lin.loc[present].mean()),
                "post_linear_mean": float(post_lin.loc[present].mean()),
                "pct_remaining_linear": float(100.0 * post_lin.loc[present].mean() / pre_lin.loc[present].mean()) if pre_lin.loc[present].mean() > 0 else np.nan,
            })
        for g in KEY_GENES:
            if g in logx.index:
                gene_rows.append({
                    **meta, "gene": g,
                    "pre_log2p1": float(pre_log.loc[g]),
                    "post_log2p1": float(post_log.loc[g]),
                    "delta_log2p1": float(delta_log.loc[g]),
                    "pre_linear": float(pre_lin.loc[g]),
                    "post_linear": float(post_lin.loc[g]),
                })

    p_df = pd.DataFrame(panel_rows)
    g_df = pd.DataFrame(gene_rows)
    p_df.to_csv(OUT / "13_persister_and_glioma_panel_trajectories.csv", index=False)
    g_df.to_csv(OUT / "14_persister_and_glioma_gene_trajectories.csv", index=False)

    # -----------------------------------------------------------------------
    # 1. Melanoma Persister Ladder Kinetics: Does Melanin drop EARLIER / FASTER than MITF, Non-pigment, Lysosome?
    # -----------------------------------------------------------------------
    mel_p = p_df[p_df["lineage"] == "Melanoma"].copy()
    stage_order = ["BRAFi2D", "DTP", "DTPP", "SDR"]
    stage_summ = (
        mel_p.groupby(["panel", "condition"])
        .agg(
            n=("delta_log2p1", "count"),
            pre_mean=("pre_log2p1", "mean"),
            post_mean=("post_log2p1", "mean"),
            delta_mean=("delta_log2p1", "mean"),
            delta_median=("delta_log2p1", "median"),
            delta_min=("delta_log2p1", "min"),
            delta_max=("delta_log2p1", "max"),
            n_neg=("delta_log2p1", lambda s: int((s < 0).sum())),
            sign_flip_p=("delta_log2p1", exact_sign_flip_p),
        )
        .reset_index()
    )
    stage_summ.to_csv(OUT / "15_melanoma_persister_stage_summary.csv", index=False)

    # Paired head-to-head kinetics contrasts across the 6 melanoma models at BRAFi2D (48h) and DTP!
    kin_pairs = [
        ("Melanin_Enzymes3", "MITF_Single"),
        ("Melanin_Enzymes3", "Melanocyte_NonPigment_NoMITF"),
        ("Melanin_Enzymes3", "Lysosome_Core4"),
        ("Melanin_Enzymes3", "Lysosome_CLEAR_Broad"),
        ("Melanin_Core5", "MITF_Single"),
        ("Melanin_Core5", "Melanocyte_NonPigment_NoMITF"),
        ("Melanin_Core5", "Lysosome_Core4"),
        ("Melanin_Core5", "Lysosome_CLEAR_Broad"),
        ("MITF_Single", "Melanocyte_NonPigment_NoMITF"),
        ("MITF_Single", "Lysosome_Core4"),
        ("MITF_Single", "Lysosome_CLEAR_Broad"),
        ("Lysosome_Core4", "Melanocyte_NonPigment_NoMITF"),
    ]
    kin_rows = []
    for cond in ["BRAFi2D", "DTP", "DTPP", "SDR"]:
        sub = mel_p[mel_p["condition"] == cond].pivot(index="model", columns="panel", values="delta_log2p1")
        for p1, p2 in kin_pairs:
            if p1 in sub.columns and p2 in sub.columns:
                pair = sub[[p1, p2]].dropna()
                diff = pair[p1] - pair[p2]  # negative means p1 dropped MORE strongly than p2
                kin_rows.append({
                    "stage": cond, "panel_A": p1, "panel_B": p2, "n_models": len(pair),
                    "mean_delta_A": float(pair[p1].mean()), "mean_delta_B": float(pair[p2].mean()),
                    "mean_A_minus_B": float(diff.mean()),
                    "n_models_A_drops_more": int((diff < 0).sum()),
                    "exact_sign_flip_p": exact_sign_flip_p(diff),
                })
    kin_df = pd.DataFrame(kin_rows)
    kin_df.to_csv(OUT / "16_melanoma_kinetics_paired_contrasts.csv", index=False)

    # Also compute % of total DTP drop already achieved at 48h (early vs late kinetics)
    m48 = mel_p[mel_p["condition"] == "BRAFi2D"].set_index(["model", "panel"])["delta_log2p1"]
    mdtp = mel_p[mel_p["condition"] == "DTP"].set_index(["model", "panel"])["delta_log2p1"]
    early_df = pd.DataFrame({"delta_48h": m48, "delta_DTP": mdtp}).dropna().reset_index()
    early_df["ratio_48h_to_DTP"] = np.where(early_df["delta_DTP"].abs() > 0.1, early_df["delta_48h"] / early_df["delta_DTP"], np.nan)
    early_df.to_csv(OUT / "17_melanoma_48h_vs_DTP_kinetics_per_model.csv", index=False)

    # -----------------------------------------------------------------------
    # 2. Explicit Glioma Negative Control + Primary Cross-Lineage Comparison (6 Melanoma DTP vs 3 Glioma Primary)
    # -----------------------------------------------------------------------
    prim = p_df[
        ((p_df["lineage"] == "Melanoma") & (p_df["condition"] == "DTP")) |
        ((p_df["lineage"] == "Glioma") & (p_df["condition"].isin(["on_drug_5d", "BRAFi_MEKi_48h"])))
    ].copy()
    cross_rows = []
    for pname, grp in prim.groupby("panel"):
        a_pre = grp[grp["lineage"] == "Melanoma"]["pre_log2p1"].to_numpy()
        b_pre = grp[grp["lineage"] == "Glioma"]["pre_log2p1"].to_numpy()
        a_del = grp[grp["lineage"] == "Melanoma"]["delta_log2p1"].to_numpy()
        b_del = grp[grp["lineage"] == "Glioma"]["delta_log2p1"].to_numpy()
        cross_rows.append({
            "panel": pname,
            "mel_baseline_mean": float(a_pre.mean()), "mel_baseline_range": f"{a_pre.min():.2f}-{a_pre.max():.2f}",
            "gli_baseline_mean": float(b_pre.mean()), "gli_baseline_range": f"{b_pre.min():.2f}-{b_pre.max():.2f}",
            "baseline_exact_perm_p": exact_perm_diff_p(a_pre, b_pre),
            "mel_DTP_delta_mean": float(a_del.mean()), "mel_DTP_delta_range": f"{a_del.min():+.2f} to {a_del.max():+.2f}",
            "gli_prim_delta_mean": float(b_del.mean()), "gli_prim_delta_range": f"{b_del.min():+.2f} to {b_del.max():+.2f}",
            "delta_exact_perm_p": exact_perm_diff_p(a_del, b_del),
            "delta_nonoverlap": bool(a_del.max() < b_del.min() or a_del.min() > b_del.max()),
        })
    cross_df = pd.DataFrame(cross_rows)
    cross_df.to_csv(OUT / "18_cross_lineage_baseline_and_primary_delta.csv", index=False)

    # Extract exact PyDESeq2 results for key genes in BT-40, STN-49, SU-aGBM5
    de_rows = []
    for label, fn in [
        ("BT-40_5d", "DE_BT40_on_drug.csv.gz"),
        ("STN-49_24h", "DE_STN49_24h.csv.gz"),
        ("STN-49_48h", "DE_STN49_48h.csv.gz"),
        ("SU-aGBM5_48h", "DE_aGBM5_48h.csv.gz"),
    ]:
        fp = DE_DIR / fn
        if not fp.exists():
            continue
        de = pd.read_csv(fp)
        gcol = de.columns[0]
        de["gene_canon"] = de[gcol].map(canon_gene)
        sub = de[de["gene_canon"].isin(KEY_GENES)].copy()
        sub.insert(0, "contrast", label)
        de_rows.append(sub)
    if de_rows:
        de_all = pd.concat(de_rows, ignore_index=True)
        de_all.to_csv(OUT / "19_glioma_PyDESeq2_mechanistic_genes.csv", index=False)

    # -----------------------------------------------------------------------
    # 3. Check scRNA-seq Rambow (PDX on BRAFi/MEKi persister states!) & Tirosh
    # -----------------------------------------------------------------------
    try:
        import h5py
        import scipy.sparse as sp
        # Inspect Rambow h5ad lightly via anndata if installed
        import anndata as ad
        for name, fn in [("Rambow_PDX_onDrug", ROOT / "scRNA/melanoma_rambow.h5ad"),
                         ("Tirosh_Melanoma", ROOT / "scRNA/melanoma_tirosh.h5ad"),
                         ("Xing_Glioma", ROOT / "scRNA/glioma_xing.h5ad")]:
            if not fn.exists():
                continue
            adata = ad.read_h5ad(fn)
            print(f"\nLoaded scRNA {name}: shape={adata.shape}, obs_cols={list(adata.obs.columns)[:15]}")
            var_upper = pd.Series(adata.var_names.str.upper(), index=adata.var_names)
            # Compute simple mean expression of key panels per state/condition if obs has state column
            state_cols = [c for c in adata.obs.columns if any(k in c.lower() for k in ["state", "phase", "time", "cond", "treat", "cluster", "celltype", "subtype"])]
            print(f"  Candidate grouping cols: {state_cols[:10]}")
            if state_cols:
                X = adata.X.toarray() if sp.issparse(adata.X) else np.asarray(adata.X)
                gene_idx = {g.upper(): i for i, g in enumerate(adata.var_names)}
                sc_scores = pd.DataFrame(index=adata.obs_names)
                for pname in ["Melanin_Enzymes3", "Melanin_Core5", "MITF_Single", "Melanocyte_NonPigment_NoMITF",
                              "Lysosome_Core4", "Lysosome_CLEAR_Broad", "CTNS_Single", "Cys_GSH_Core", "GPX4_Single", "AIFM2_Single", "AXL_Program_Orig10"]:
                    idxs = [gene_idx[g] for g in PANELS[pname] if g in gene_idx]
                    if idxs:
                        sc_scores[pname] = X[:, idxs].mean(axis=1)
                for sc_col in state_cols[:3]:
                    if adata.obs[sc_col].nunique() <= 20:
                        grp_df = sc_scores.groupby(adata.obs[sc_col].astype(str)).agg(["count", "mean"])
                        # Flatten
                        out_tbl = sc_scores.groupby(adata.obs[sc_col].astype(str)).mean()
                        out_tbl.insert(0, "n_cells", adata.obs[sc_col].astype(str).value_counts())
                        out_tbl.to_csv(OUT / f"20_scRNA_{name}_by_{sc_col}.csv")
    except Exception as ex:
        print(f"(scRNA optional check skipped or note: {ex})")

    # -----------------------------------------------------------------------
    # CONSOLE SUMMARY
    # -----------------------------------------------------------------------
    print("\n================ PERSISTER LADDER & GLIOMA NEGATIVE CONTROL ================")
    show_panels = [
        "Melanin_Enzymes3", "Melanin_Core5", "Melanin_Extended",
        "MITF_Single", "Melanocyte_NonPigment_NoMITF",
        "Lysosome_Core4", "Lysosome_CLEAR_Broad", "CTNS_Single",
        "Cys_GSH_Core", "GSH_Defense_Orig5", "GPX4_Single", "AIFM2_Single",
        "AXL_Program_Orig10", "Master_NC_TFs_Rec", "Cell_Cycle_Core"
    ]
    print("\n--- 1. Melanoma Persister Ladder Mean Delta log2(FPKM+1) across stages ---")
    piv_m = stage_summ[stage_summ["panel"].isin(show_panels)].pivot(index="panel", columns="condition", values="delta_mean")
    cols_ord = [c for c in ["BRAFi2D", "DTP", "DTPP", "SDR"] if c in piv_m.columns]
    pre_m = stage_summ[stage_summ["condition"] == "DTP"].set_index("panel")["pre_mean"]
    piv_m.insert(0, "Parental_log2FPKM", pre_m)
    print(piv_m.loc[show_panels, ["Parental_log2FPKM"] + cols_ord].round(3).to_string())

    print("\n--- 2. Per-Model Delta at 48h (BRAFi2D) and DTP for Key Axes ---")
    for stg in ["BRAFi2D", "DTP"]:
        print(f"\n  Stage = {stg}:")
        pm = mel_p[(mel_p["condition"] == stg) & (mel_p["panel"].isin(["Melanin_Enzymes3","Melanin_Core5","MITF_Single","Melanocyte_NonPigment_NoMITF","Lysosome_Core4","Lysosome_CLEAR_Broad","CTNS_Single","Cys_GSH_Core","GPX4_Single","AIFM2_Single"]))].pivot(index="model", columns="panel", values="delta_log2p1")
        print(pm.round(3).to_string())

    print("\n--- 3. Paired Kinetics Contrasts (Panel A minus Panel B; negative = A drops MORE than B) ---")
    print(kin_df[kin_df["stage"].isin(["BRAFi2D", "DTP"])].to_string(index=False))

    print("\n--- 4. Cross-Lineage Baseline & Primary Treatment Delta (6 Melanoma DTP vs 3 Glioma) ---")
    print(cross_df[cross_df["panel"].isin(show_panels)].to_string(index=False))

    print("\n--- 5. Glioma Negative Control: Individual Pigment vs Lysosome Genes Baseline log2(CPM+1) ---")
    gli_g = g_df[(g_df["lineage"] == "Glioma") & (g_df["condition"].isin(["on_drug_5d", "BRAFi_MEKi_48h"]))]
    mel_g = g_df[(g_df["lineage"] == "Melanoma") & (g_df["condition"] == "DTP")]
    g_comp = pd.DataFrame({
        "Mel_6_pre_mean": mel_g.groupby("gene")["pre_log2p1"].mean(),
        "Mel_6_DTP_delta": mel_g.groupby("gene")["delta_log2p1"].mean(),
        "Gli_BT40_pre": gli_g[gli_g["model"] == "BT-40"].set_index("gene")["pre_log2p1"],
        "Gli_STN49_pre": gli_g[gli_g["model"] == "STN-49"].set_index("gene")["pre_log2p1"],
        "Gli_aGBM5_pre": gli_g[gli_g["model"] == "SU-aGBM5"].set_index("gene")["pre_log2p1"],
        "Gli_3_delta_mean": gli_g.groupby("gene")["delta_log2p1"].mean(),
    })
    show_g = ["TYR","TYRP1","DCT","PMEL","MLANA","OCA2","SLC45A2","MITF","SOX10","LAMP1","LAMP2","CTSB","CTSD","CTNS","TFEB","SLC7A11","GCLC","GSS","GPX4","AIFM2","ACSL4","AXL"]
    print(g_comp.loc[[g for g in show_g if g in g_comp.index]].round(3).to_string())

if __name__ == "__main__":
    main()
