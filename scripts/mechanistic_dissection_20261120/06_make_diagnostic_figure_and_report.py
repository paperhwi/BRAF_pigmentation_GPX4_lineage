"""
Generate a crisp 6-panel diagnostic summary figure (PNG + PDF) summarizing
all mechanistic dissection results (Melanin vs Lysosome vs Cys/GSH vs MITF/AXL vs FSP1).
"""
from pathlib import Path
import sys, warnings
warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

OUT = Path(__file__).resolve().parent

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 200,
})

def main():
    # Load verified result tables
    part_gpx = pd.read_csv(OUT / "04_melanoma_partial_spearman.csv")
    part_ctrp = pd.read_csv(OUT / "25_full_CTRP_melanoma_partial_spearman.csv")
    cv_df = pd.read_csv(OUT / "07_melanoma_strict_nested_CV.csv")
    mz = pd.read_csv(OUT / "master_depmap_scores_rawLog2TPM.csv", index_col=0)
    ctrp_raw_full = pd.read_csv(ROOT / "reanalysis_20261110/tables/CTRP_corrected_model_join.csv").set_index("ModelID")
    expr = pd.read_csv(
        ROOT / "reanalysis_20261110/data/depmap24Q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in ["TYR", "TYRP1", "DCT", "PMEL", "MLANA", "LAMP1", "LAMP2", "CTSB", "CTNS", "AIFM2"],
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]
    ctrp_raw_full = ctrp_raw_full.join(expr[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean(axis=1).rename("Melanin_Core5"), how="inner")

    med_lib = pd.read_csv(OUT / "29_library_adjusted_between_lineage_mediation.csv")
    med_ctrp = pd.read_csv(OUT / "32_CTRP_between_lineage_mediation.csv")
    p15 = pd.read_csv(OUT / "15_melanoma_persister_stage_summary.csv")
    fsp_bt = pd.read_csv(OUT / "21_ferroptosis_defense_lineage_comparison_GPX4_vs_AIFM2.csv")

    fig = plt.figure(figsize=(16.5, 10.2), facecolor="white")
    gs = GridSpec(2, 3, figure=fig, hspace=0.40, wspace=0.36, left=0.10, right=0.945, top=0.915, bottom=0.07)
    fig.suptitle(
        "Mechanistic Dissection: Melanin Biosynthesis vs. General Lysosome vs. Cys/GSH vs. FSP1 (AIFM2)",
        fontsize=12.5, fontweight="bold", y=0.97
    )

    # -------------------------------------------------------------------------
    # PANEL A: Full 5-axis Partial Spearman in Melanoma (GPX4, ML210, RSL3, ML162)
    # -------------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    # Collect partial rho for each axis adjusted for all other 4 axes
    axes_labels = [
        ("Melanin_Core5", "Melanin\n(Core 5)", "Lysosome_Core4+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10", "Lysosome_KEGG_Full+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10"),
        ("Melanin_Enzymes3", "Melanin\n(Enzymes 3)", "Lysosome_Core4+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10", "Lysosome_KEGG_Full+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10"),
        ("Lysosome_Core4", "Lysosome\n(Core 4)", "Melanin_Core5+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10", "Melanin_Core5+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10"),
        ("Cys_GSH_Core", "Cys / GSH\n(Core 6)", "Melanin_Core5+Lysosome_Core4+MITF_Single+AXL_Program_Orig10", "Melanin_Core5+Lysosome_KEGG_Full+MITF_Single+AXL_Program_Orig10"),
        ("MITF_Single", "MITF\n(adj. Mel5)", "Melanin_Core5", "Melanin_Core5"),
        ("AXL_Program_Orig10", "AXL prog.\n(adj. Mel5)", "Melanin_Core5", "Melanin_Core5"),
    ]
    gpx_sub = part_gpx[(part_gpx["scale"] == "pan_z") & (part_gpx["unit"] == "model") & (part_gpx["endpoint"] == "GPX4_Chronos")]
    eps = [("GPX4_Chronos", "#1F4E79", "GPX4 CRISPR (n=65)"), ("ML210", "#D95F02", "ML210 (n=43)"), ("RSL3", "#E7298A", "RSL3 (n=45)"), ("ML162", "#7570B3", "ML162 (n=44)")]
    x = np.arange(len(axes_labels))
    w = 0.19
    for ei, (ep, col, lab) in enumerate(eps):
        vals = []
        pvals = []
        for pred, _, adj_g, adj_c in axes_labels:
            if ep == "GPX4_Chronos":
                r = gpx_sub[(gpx_sub["predictor"] == pred) & (gpx_sub["adjusted_for"] == adj_g)].iloc[0]
            else:
                r = part_ctrp[(part_ctrp["drug"] == ep) & (part_ctrp["predictor"] == pred) & (part_ctrp["adjusted_for"] == adj_c)].iloc[0]
            vals.append(r["partial_rho"])
            pvals.append(r["partial_p"])
        bars = ax.bar(x + (ei - 1.5) * w, vals, width=w, color=col, alpha=0.88, label=lab)
        for bi, (v, pv) in enumerate(zip(vals, pvals)):
            if pv < 0.01:
                star = "**" if pv >= 0.001 else "***"
                ax.text(x[bi] + (ei - 1.5) * w, v + (0.02 if v >= 0 else -0.05), star, ha="center", va="bottom" if v >= 0 else "top", fontsize=6.5, fontweight="bold", color=col)
            elif pv < 0.05:
                ax.text(x[bi] + (ei - 1.5) * w, v + (0.02 if v >= 0 else -0.05), "*", ha="center", va="bottom" if v >= 0 else "top", fontsize=6.5, fontweight="bold", color=col)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(x)
    ax.set_xticklabels([a[1] for a in axes_labels], fontsize=7.5)
    ax.set_ylim(-0.32, 0.62)
    ax.set_ylabel("Partial Spearman ρ (resistance > 0)")
    ax.set_title("A. Mutually Adjusted Independence in Melanoma")
    ax.legend(frameon=False, fontsize=6.8, ncol=2, loc="upper right")

    # -------------------------------------------------------------------------
    # PANEL B: Strict Fully Nested Donor-Grouped CV (R²)
    # -------------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 1])
    cv_order = [
        ("Melanin_Core5_only", "Melanin Core 5"),
        ("Melanin_Enzymes3_only", "Melanin Enzymes 3"),
        ("Benchmark_AXL_minus_MITF_Orig", "AXL − MITF (Orig 19)"),
        ("AXL_minus_MITF_Single", "AXL − MITF (1 gene)"),
        ("MITF_Single_only", "MITF alone"),
        ("Melanocyte_NonPigment_only", "Non-pigment Mel. ID"),
        ("AXL_Program_only", "AXL program alone"),
        ("Lysosome_CLEAR_Broad_only", "Lysosome CLEAR 28"),
        ("Lysosome_Core4_only", "Lysosome Core 4"),
        ("CTNS_only", "CTNS alone"),
        ("Cys_GSH_Core_only", "Cys / GSH Core 6"),
    ]
    y_pos = np.arange(len(cv_order))
    cv_eps = [("GPX4_Chronos", "#1F4E79", "GPX4 (n=65)"), ("ML210_manuscript_n42", "#D95F02", "ML210 (n=42)"), ("RSL3", "#E7298A", "RSL3 (n=45)"), ("ML162", "#7570B3", "ML162 (n=44)")]
    h = 0.19
    for ei, (ep, col, lab) in enumerate(cv_eps):
        sub = cv_df[cv_df["endpoint"] == ep].set_index("model")
        vals = [sub.loc[m, "R2_global"] for m, _ in cv_order]
        ax.barh(y_pos + (1.5 - ei) * h, vals, height=h, color=col, alpha=0.86, label=lab)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([lab for _, lab in cv_order], fontsize=7.5)
    ax.invert_yaxis()
    ax.set_xlim(-0.35, 0.52)
    ax.set_xlabel("Strict Nested Donor-Grouped Out-of-Fold R²")
    ax.set_title("B. Fully Nested Predictive Accuracy (Melanoma)")
    ax.legend(frameon=False, fontsize=6.7, loc="lower right")

    # -------------------------------------------------------------------------
    # PANEL C: Cross-Lineage Control — Stratified Melanoma vs Diffuse Glioma (GPX4 & RSL3)
    # -------------------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 2])
    # Dual side-by-side boxplot using normalized or twin axis — cleaner: plot RSL3 AUC & GPX4 Chronos as stacked/split?
    # Let's plot GPX4 Chronos on left half, and RSL3 AUC on twin y-axis on right half with clear divider!
    gli_gpx = mz[mz["lineage_group"] == "Glioma"]["GPX4_Chronos"].dropna().to_numpy()
    mel_df = mz[mz["lineage_group"] == "Melanoma"].dropna(subset=["GPX4_Chronos", "Melanin_Core5"])
    mel_am_gpx = mel_df[mel_df["Melanin_Core5"] < 5.0]["GPX4_Chronos"].to_numpy()
    mel_pg_gpx = mel_df[mel_df["Melanin_Core5"] >= 5.0]["GPX4_Chronos"].to_numpy()

    gli_rsl = ctrp_raw_full[ctrp_raw_full["lineage_group"] == "Glioma"]["RSL3"].dropna().to_numpy()
    mel_c = ctrp_raw_full[ctrp_raw_full["lineage_group"] == "Melanoma"].dropna(subset=["RSL3", "Melanin_Core5"])
    mel_am_rsl = mel_c[mel_c["Melanin_Core5"] < 5.0]["RSL3"].to_numpy()
    mel_pg_rsl = mel_c[mel_c["Melanin_Core5"] >= 5.0]["RSL3"].to_numpy()

    pos1 = [0, 1, 2]
    colors3 = ["#4C72B0", "#DD8452", "#55A868"]
    bp1 = ax.boxplot([gli_gpx, mel_am_gpx, mel_pg_gpx], positions=pos1, widths=0.52, patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=1.5))
    for patch, c in zip(bp1["boxes"], colors3):
        patch.set_facecolor(c); patch.set_alpha(0.75)
    rng = np.random.default_rng(42)
    for p, arr, c in zip(pos1, [gli_gpx, mel_am_gpx, mel_pg_gpx], colors3):
        ax.scatter(p + rng.uniform(-0.14, 0.14, len(arr)), arr, s=11, color=c, edgecolor="black", lw=0.3, alpha=0.8, zorder=3)
    ax.set_ylabel("GPX4 CRISPR Chronos (more neg = more dep.)", color="#1F4E79")
    ax.set_ylim(-2.15, 0.30)

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    pos2 = [3.6, 4.6, 5.6]
    bp2 = ax2.boxplot([gli_rsl, mel_am_rsl, mel_pg_rsl], positions=pos2, widths=0.52, patch_artist=True, showfliers=False, medianprops=dict(color="black", lw=1.5))
    for patch, c in zip(bp2["boxes"], colors3):
        patch.set_facecolor(c); patch.set_alpha(0.75)
    for p, arr, c in zip(pos2, [gli_rsl, mel_am_rsl, mel_pg_rsl], colors3):
        ax2.scatter(p + rng.uniform(-0.14, 0.14, len(arr)), arr, s=11, color=c, edgecolor="black", lw=0.3, alpha=0.8, zorder=3)
    ax2.set_ylabel("RSL3 AUC (lower = more sensitive)", color="#B03A2E")
    ax2.set_ylim(1.5, 16.5)

    ax.axvline(2.8, color="gray", ls="--", lw=0.9)
    ax.set_xticks(pos1 + pos2)
    ax.set_xticklabels([
        f"Glioma\n(n={len(gli_gpx)})", f"Mel.\nLow-Pig\n(n={len(mel_am_gpx)})", f"Mel.\nPigment\n(n={len(mel_pg_gpx)})",
        f"Glioma\n(n={len(gli_rsl)})", f"Mel.\nLow-Pig\n(n={len(mel_am_rsl)})", f"Mel.\nPigment\n(n={len(mel_pg_rsl)})"
    ], fontsize=6.8)
    ax.text(1.0, 0.17, "GPX4 CRISPR", ha="center", fontsize=8, fontweight="bold", color="#1F4E79")
    ax.text(4.6, 0.17, "RSL3 Drug AUC", ha="center", fontsize=8, fontweight="bold", color="#B03A2E")
    ax.text(4.55, -1.98, "Low-Pig vs Glioma:\nRSL3 p=0.63 | ML162 p=0.79 (NS)", ha="center", fontsize=6.5, bbox=dict(boxstyle="round,pad=0.25", fc="#FFF7E6", ec="#DD8452", lw=0.7))
    ax.set_title("C. Amelanotic Melanoma Converges on Glioma")

    # -------------------------------------------------------------------------
    # PANEL D: Between-Lineage Gap Mediation (% of Glioma-vs-Melanoma Gap Explained)
    # -------------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 0])
    med_items = [
        ("Melanin Core 5", "Library_+_Melanin_Core5", "Adj_Melanin_Core5"),
        ("Melanin Enzymes 3", "Library_+_Melanin_Enzymes3", "Adj_Melanin_Enzymes3"),
        ("MITF alone", "Library_+_MITF_Single", "Adj_MITF_Single"),
        ("FSP1 (AIFM2) expr", "Library_+_FSP1_AIFM2", "Adj_FSP1_AIFM2"),
        ("Lysosome Core 4", "Library_+_Lysosome_Core4", "Adj_Lysosome_Core4"),
        ("Lysosome KEGG (80)", "Library_+_Lysosome_KEGG_Full", "Adj_Lysosome_KEGG_Full"),
        ("Cys / GSH Core 6", "Library_+_Cys_GSH_Core", "Adj_Cys_GSH_Core"),
    ]
    y_m = np.arange(len(med_items))
    ml_idx = med_lib.set_index("model")
    rsl_idx = med_ctrp[med_ctrp["drug"] == "RSL3"].set_index("model")
    ml162_idx = med_ctrp[med_ctrp["drug"] == "ML162"].set_index("model")

    v_crispr = [np.clip(ml_idx.loc[k1, "pct_of_lib_adj_gap_explained"], -10, 120) for _, k1, _ in med_items]
    v_rsl3 = [np.clip(rsl_idx.loc[k2, "pct_gap_explained"], -10, 120) for _, _, k2 in med_items]
    v_ml162 = [np.clip(ml162_idx.loc[k2, "pct_gap_explained"], -10, 120) for _, _, k2 in med_items]

    ax.barh(y_m - 0.24, v_crispr, height=0.23, color="#1F4E79", label="GPX4 CRISPR (lib-adj.)")
    ax.barh(y_m, v_rsl3, height=0.23, color="#E7298A", label="CTRP RSL3")
    ax.barh(y_m + 0.24, v_ml162, height=0.23, color="#7570B3", label="CTRP ML162")
    ax.axvline(0, color="black", lw=0.8)
    ax.axvline(100, color="gray", ls=":", lw=0.9)
    ax.set_yticks(y_m)
    ax.set_yticklabels([it[0] for it in med_items], fontsize=7.6)
    ax.invert_yaxis()
    ax.set_xlim(-12, 130)
    ax.set_xlabel("% of Glioma−Melanoma Gap Explained (capped at 120%)")
    ax.set_title("D. Mediation of Between-Lineage GPX4 Gap")
    ax.legend(frameon=False, fontsize=6.8, loc="lower right")

    # -------------------------------------------------------------------------
    # PANEL E: Melanoma Persister Ladder Kinetics (6 Models: 48h -> DTP -> DTPP -> SDR)
    # -------------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 1])
    stages = ["Parental", "BRAFi2D", "DTP", "DTPP", "SDR"]
    sx = np.arange(len(stages))
    trajs = [
        ("Melanin_Enzymes3", "Melanin Enzymes 3 (TYR/TYRP1/DCT)", "#D95F02", "-", "o"),
        ("Melanin_Core5", "Melanin Core 5", "#E6AB02", "--", "s"),
        ("MITF_Single", "MITF (single gene)", "#1F4E79", "-", "^"),
        ("Lysosome_Core4", "Lysosome Core 4 (LAMP1/2/CTSB/CTNS)", "#1B9E77", "-", "D"),
        ("AIFM2_Single", "FSP1 (AIFM2)", "#7570B3", ":", "v"),
        ("AXL_Program_Orig10", "AXL dediff. program", "#E7298A", "-.", "P"),
    ]
    for pname, lab, col, ls, mk in trajs:
        sub = p15[p15["panel"] == pname].set_index("condition")
        ys = [0.0] + [sub.loc[st, "delta_mean"] for st in stages[1:]]
        ax.plot(sx, ys, color=col, linestyle=ls, marker=mk, ms=5.5, lw=1.8, label=lab)
    ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(sx)
    ax.set_xticklabels(["Parental\n(n=6)", "BRAFi 48h\n(n=6)", "DTP\n(n=6)", "DTPP\n(n=6)", "SDR\n(n=2)"], fontsize=7.6)
    ax.set_ylabel("Mean Δ log₂(FPKM + 1) vs. Parental")
    ax.set_ylim(-3.3, 2.35)
    ax.set_title("E. Melanoma Persister Ladder (Bulk Kinetics)")
    ax.legend(frameon=False, fontsize=6.4, loc="lower left")
    ax.annotate("Bulk DTP mixes pigmented + NCSC;\nin Rambow scRNA NGFR+ MRD:\nMelanin = 0.27 vs 3.30 (pigmented)",
                xy=(2, 0.73), xytext=(0.05, 1.48), fontsize=6.5,
                arrowprops=dict(arrowstyle="->", color="#666666", lw=0.8),
                bbox=dict(boxstyle="round,pad=0.25", fc="#FFFDF5", ec="#CCCCCC", lw=0.7))

    # -------------------------------------------------------------------------
    # PANEL F: FSP1 (AIFM2) vs GPX4 Specificity (CRISPR KO vs RNA Buffering)
    # -------------------------------------------------------------------------
    ax = fig.add_subplot(gs[1, 2])
    genes_f = ["GPX4", "AIFM2\n(FSP1)", "SLC7A11", "GCH1", "DHODH"]
    g_raw = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH"]
    sub_f = fsp_bt[(fsp_bt["modality"] == "CRISPR_Chronos") & (fsp_bt["unit"] == "model")].set_index("gene")
    g_meds = [sub_f.loc[g, "glioma_median"] for g in g_raw]
    m_meds = [sub_f.loc[g, "melanoma_median"] for g in g_raw]
    p_fs = [sub_f.loc[g, "MW_p"] for g in g_raw]
    xf = np.arange(len(genes_f))
    ax.bar(xf - 0.18, g_meds, width=0.35, color="#4C72B0", label="Diffuse Glioma (n=72)")
    ax.bar(xf + 0.18, m_meds, width=0.35, color="#55A868", label="Melanoma (n=66)")
    ax.axhline(0, color="black", lw=0.8)
    ax.axhline(-0.5, color="gray", ls="--", lw=0.8, alpha=0.7)
    ax.text(4.42, -0.52, "Essentiality (−0.5)", ha="right", va="top", fontsize=6.5, color="gray")
    for i, (gm, mm, pv) in enumerate(zip(g_meds, m_meds, p_fs)):
        lbl = "p=4.7e-11" if i == 0 else (f"p={pv:.2f}\n(NS)" if pv >= 0.05 else f"p={pv:.1e}")
        y_txt = min(gm, mm) - 0.05 if min(gm, mm) < -0.1 else max(gm, mm) + 0.03
        va = "top" if min(gm, mm) < -0.1 else "bottom"
        ax.text(i, y_txt, lbl, ha="center", va=va, fontsize=6.5, fontweight="bold" if i == 0 else "normal")
    ax.set_xticks(xf)
    ax.set_xticklabels(genes_f, fontsize=7.8)
    ax.set_ylim(-1.32, 0.45)
    ax.set_ylabel("Median DepMap 24Q4 CRISPR Chronos")
    ax.set_title("F. Lineage Difference Is Strictly GPX4-Specific")
    ax.legend(frameon=False, fontsize=7.0, loc="upper right")
    ax.text(0.98, 0.05, "AIFM2 RNA expr buffers GPX4 KO\nin BOTH lineages (parallel defense):\n• Glioma ρ=+0.32 (p=0.009)\n• Melanoma ρ=+0.34 (p=0.006)\n• Pan-cancer ρ=+0.34 (p=1e-31)",
            transform=ax.transAxes, ha="right", va="bottom", fontsize=6.6,
            bbox=dict(boxstyle="round,pad=0.3", fc="#EEF5FC", ec="#4C72B0", lw=0.7))

    fig.savefig(OUT / "Diagnostic_Figure_Melanin_vs_Lysosome_vs_FSP1.png", dpi=220)
    fig.savefig(OUT / "Diagnostic_Figure_Melanin_vs_Lysosome_vs_FSP1.pdf")
    print("Saved Diagnostic_Figure_Melanin_vs_Lysosome_vs_FSP1.png & .pdf")

if __name__ == "__main__":
    main()
