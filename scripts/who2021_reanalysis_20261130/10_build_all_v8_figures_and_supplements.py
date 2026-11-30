"""
v8 audited physical-scale figures4papers figure & supplement builder (2026-11-30).
Generates ALL 7 main figures and ALL 6 supplementary figures in:
  - 600 dpi PNG
  - 600 dpi LZW-compressed TIF
  - Editable SVG
  - Vector PDF
and bundles synchronized S0-S9 supplements in manuscript_update_20261130/supplement.
"""
from pathlib import Path
import json
import shutil
import sys
import warnings

warnings.filterwarnings("ignore")

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageOps

V6 = ROOT / "manuscript_update_20261124"
V7 = ROOT / "manuscript_update_20261128"
V8 = ROOT / "manuscript_update_20261130"

BASE = V8 / "figures"
MAIN_DIR = BASE / "main"
SUPP_DIR = BASE / "supplementary"
QA_DIR = BASE / "qa"
SRC_DIR = BASE / "source_data"
SUPP_OUT = V8 / "supplement"

AN_V3 = ROOT / "manuscript_update_20261121/analysis"
AN_V5 = ROOT / "manuscript_update_20261123/analysis"
AN_V6 = V6 / "analysis"
AN_V8 = V8 / "analysis"

for d in (MAIN_DIR, SUPP_DIR, QA_DIR, SRC_DIR, SUPP_OUT):
    d.mkdir(parents=True, exist_ok=True)

OLD = ROOT / "reanalysis_20261110/tables"
DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
DEP_VER = ROOT / "verification_20261118/dependency"
MECH = ROOT / "mechanistic_dissection_20261120"
AUDIT = ROOT / "audit_20261120_latest"
SUPP_V2 = ROOT / "manuscript_update_20261120/revision_20261120_v2/supplement"

WHO_DF = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
G1_IDS = set(WHO_DF[WHO_DF["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
G12_IDS = set(WHO_DF[WHO_DF["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])].index)

PALETTE = {
    "blue_main": "#0F4D92",
    "blue_secondary": "#3775BA",
    "blue_pale": "#EBF2FA",
    "green_1": "#DDF3DE",
    "green_2": "#AADCA9",
    "green_3": "#8BCF8B",
    "red_1": "#F6CFCB",
    "red_2": "#E9A6A1",
    "red_strong": "#C03830",
    "red_pale": "#FCEFEE",
    "teal": "#42949E",
    "violet": "#9A4D8E",
    "slate_violet": "#6B4C8C",
    "neutral": "#CFCECE",
    "grey": "#767676",
    "dark_grey": "#4D4D4D",
    "ink": "#272727",
}

MEL = PALETTE["red_strong"]
GLI = PALETTE["blue_main"]
GLI2 = PALETTE["blue_secondary"]
GRN = PALETTE["green_3"]
TEAL = PALETTE["teal"]
VIO = PALETTE["violet"]
SVIO = PALETTE["slate_violet"]
NEUT = PALETTE["neutral"]
GREY = PALETTE["grey"]
INK = PALETTE["ink"]

PHYS_W = 7.4
MANIFEST = []


def apply_f4p_physical_style():
    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans", "sans-serif"],
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "font.size": 8.4,
        "axes.labelsize": 8.6,
        "axes.titlesize": 9.0,
        "axes.titleweight": "bold",
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "legend.fontsize": 7.6,
        "axes.linewidth": 1.35,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "legend.frameon": False,
        "xtick.major.width": 1.35,
        "ytick.major.width": 1.35,
        "xtick.major.size": 3.8,
        "ytick.major.size": 3.8,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "savefig.facecolor": "white",
        "text.color": INK,
        "axes.labelcolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "hatch.linewidth": 0.75,
    })


def panel(ax, letter, title, xoff=-0.18, yoff=1.05):
    ax.set_title(title, loc="left", pad=8, fontweight="bold", fontsize=9.0, color=INK)
    ax.text(xoff, yoff, letter, transform=ax.transAxes, fontweight="bold",
            fontsize=12.5, va="bottom", ha="left", color=INK)


def fmtp_math(p, prefix="P"):
    if p < 1e-3:
        e = int(np.floor(np.log10(p)))
        m = p / (10 ** e)
        return rf"$\it{{{prefix}}}$={m:.1f}×$10^{{{e}}}$"
    if p < 0.01:
        return rf"$\it{{{prefix}}}$={p:.4f}" if p < 0.005 else rf"$\it{{{prefix}}}$={p:.3f}"
    return rf"$\it{{{prefix}}}$={p:.2f}"


def points_and_iqr(ax, values, x, color, marker="o", open_face=False, seed=1, size=18):
    values = np.asarray(values, dtype=float)
    rng = np.random.default_rng(seed)
    jitter = rng.uniform(-0.15, 0.15, len(values)) if len(values) > 1 else np.array([0.0])
    ax.scatter(
        x + jitter, values, s=size, marker=marker,
        facecolors="white" if open_face else color,
        edgecolors=color, linewidths=0.85, alpha=0.82, zorder=3
    )
    med = np.median(values)
    if len(values) >= 5:
        q25, q75 = np.quantile(values, [0.25, 0.75])
        ax.plot([x, x], [q25, q75], color=INK, lw=1.6, zorder=4)
        ax.plot([x - 0.20, x + 0.20], [med, med], color=INK, lw=2.0, zorder=5)
    elif len(values) >= 1:
        ax.plot([x - 0.20, x + 0.20], [med, med], color=INK, lw=2.0, zorder=5)


def save_csv(df, name):
    p = SRC_DIR / name
    df.to_csv(p, index=False)
    return f"source_data/{name}"


def save_fig(fig, fig_id, basename, is_main, src_files):
    target_dir = MAIN_DIR if is_main else SUPP_DIR
    png_p = target_dir / f"{basename}.png"
    tif_p = target_dir / f"{basename}.tif"
    svg_p = target_dir / f"{basename}.svg"
    pdf_p = target_dir / f"{basename}.pdf"

    fig.savefig(png_p, dpi=600, facecolor="white")
    fig.savefig(svg_p, facecolor="white")
    fig.savefig(pdf_p, facecolor="white")
    plt.close(fig)

    img_rgb = Image.open(png_p).convert("RGB")
    img_rgb.save(tif_p, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    ImageOps.grayscale(img_rgb).save(QA_DIR / f"{basename}_grayscale.png")

    files = [str(p.relative_to(BASE).as_posix()) for p in (png_p, tif_p, svg_p, pdf_p)]
    MANIFEST.append({
        "id": fig_id,
        "basename": basename,
        "section": "main" if is_main else "supplementary",
        "files": files,
        "source_data": src_files,
    })
    print(f"  [OK] {fig_id} -> {target_dir.name}/{basename}.{{png,tif,svg,pdf}}")


def build_supplement_manifests():
    """Bundle verified S0-S9 including updated S7, S8, and new WHO 2021 S9 workbook."""
    for f in sorted((V7 / "supplement").glob("*")):
        if f.is_file() and not f.name.startswith("S8_"):
            shutil.copy2(f, SUPP_OUT / f.name)

    # S8 & S9 were already created by script 09 in SUPP_OUT; verify they exist!
    assert (SUPP_OUT / "S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx").exists()
    assert (SUPP_OUT / "S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx").exists()

    # Update S7 to include WHO 2021 Group 1 Molecular GBM (440 entries) alongside Group 1+2 (487) and Original (491) + Melanoma
    g_g1 = pd.read_csv(AN_V8 / "11_SuppFig5d_KEGG80_panZ_all_drugs_Group1_MolecularGBM.csv")
    g_g1.insert(0, "cohort", "WHO2021_Group1_Molecular_GBM")
    g_g1.insert(1, "predictor", "Lysosome_KEGG_80_panZ")

    g_g12 = pd.read_csv(AN_V8 / "11_SuppFig5d_KEGG80_panZ_all_drugs_Group12_IDHwt_H3wt.csv")
    g_g12.insert(0, "cohort", "WHO2021_Group12_IDHwt_H3wt_Glioma")
    g_g12.insert(1, "predictor", "Lysosome_KEGG_80_panZ")

    s7_old = pd.read_csv(V7 / "supplement/S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv")
    s7_old["cohort"] = s7_old["cohort"].replace({"Diffuse_Glioma": "Sensitivity_Original_Diffuse_Glioma_44"})
    s7_new = pd.concat([g_g1, g_g12, s7_old], ignore_index=True)
    s7_new.to_csv(SUPP_OUT / "S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv", index=False)

    # Update S0 Master Reproducibility Manifest JSON with WHO 2021 CNS5 model IDs and S0-S9 file list
    s0_path = SUPP_OUT / "S0_Master_Reproducibility_Manifest.json"
    s0 = json.loads(s0_path.read_text(encoding="utf-8"))
    s0["WHO2021_CNS5_Glioma_Classification_Summary"] = {
        "Total_Unique_Glioma_Models_Audited": 78,
        "Group1_Molecular_GBM_All_n60": sorted(G1_IDS),
        "Group1_Molecular_GBM_CRISPR_n55": sorted(set(s0["DepMap_24Q4_CRISPR_Glioma_n72"]) & G1_IDS),
        "Group1_Molecular_GBM_RNA_CRISPR_n50": sorted(set(s0["DepMap_24Q4_RNA_CRISPR_Glioma_n64"]) & G1_IDS),
        "Group12_IDHwt_H3wt_All_n74": sorted(G12_IDS),
        "Group12_IDHwt_H3wt_CRISPR_n69": sorted(set(s0["DepMap_24Q4_CRISPR_Glioma_n72"]) & G12_IDS),
        "Group12_IDHwt_H3wt_RNA_CRISPR_n61": sorted(set(s0["DepMap_24Q4_RNA_CRISPR_Glioma_n64"]) & G12_IDS),
        "Group3_Excluded_NonGBM_n4": {
            "ACH-002806 (TB096)": "IDH1 p.R132H + TP53 + ATRX (Astrocytoma, IDH-mutant, WHO grade 3)",
            "ACH-000622 (KNS-42)": "H3-3A p.G35V (H3.3 G34V) + pediatric 16Y (Diffuse hemispheric glioma, H3 G34-mutant)",
            "ACH-000126 (KG-1-C)": "Pediatric 13Y + BRAF p.V600E + CDKN2A/B homdel (CTRPv2-only)",
            "ACH-000676 (LN-464)": "Cellosaurus-confirmed ACN melanoma cross-contaminant",
        },
        "Treatment_Response_3_Models_Terminology": "BRAF V600E high-grade astrocytic glioma models (BT-40 [14Y juvenile PXA-like, CDKN2A/B homdel, IDH/H3 WT], STN-49 [13Y pediatric BRAF V600E HGG/epithelioid GBM, TP53/RB1 mut, CDKN2A/B expressed], SU-aGBM5 [young-patient BRAF V600E GBM, RNA-seq CDKN2A/B 0-1 reads])",
    }
    s0["Supplement_files_S0_to_S9"] = sorted(p.name for p in SUPP_OUT.glob("S[0-9]_*"))
    s0.pop("Supplement_files_S0_to_S8", None)
    s0_path.write_text(json.dumps(s0, indent=2), encoding="utf-8")
    print(f"  [OK] Supplement S0-S9 bundled in {SUPP_OUT}")


def copy_unchanged_treatment_figures():
    """Copy unchanged treatment/scRNA figures (Fig2, Fig3, Fig4, SuppFig2, SuppFig3, SuppFig6) and export 600-dpi LZW TIFs."""
    v6_manifest = json.loads((V6 / "figures/manifest.json").read_text(encoding="utf-8"))
    keep_ids = {"Fig2", "Fig3", "Fig4", "SuppFig2", "SuppFig3", "SuppFig6"}
    for entry in v6_manifest:
        if entry["id"] not in keep_ids:
            continue
        target_dir = MAIN_DIR if entry["section"] == "main" else SUPP_DIR
        bname = entry["basename"]
        for ext in ("png", "pdf", "svg"):
            shutil.copy2(V7 / "figures" / entry["section"] / f"{bname}.{ext}", target_dir / f"{bname}.{ext}")
        # Create LZW-compressed TIF companion
        img_rgb = Image.open(target_dir / f"{bname}.png").convert("RGB")
        img_rgb.save(target_dir / f"{bname}.tif", format="TIFF", compression="tiff_lzw", dpi=(600, 600))
        ImageOps.grayscale(img_rgb).save(QA_DIR / f"{bname}_grayscale.png")
        for srel in entry["source_data"]:
            shutil.copy2(V7 / "figures" / srel, BASE / srel)
        MANIFEST.append({
            "id": entry["id"],
            "basename": bname,
            "section": entry["section"],
            "files": [f"{entry['section']}/{bname}.{ext}" for ext in ("png", "tif", "svg", "pdf")],
            "source_data": entry["source_data"],
        })
        print(f"  [COPY+TIF] {entry['id']} (treatment/scRNA cohort unchanged)")


# ==============================================================================
# FIG. 1 (Primary WHO 2021 Group 1 Molecular GBM; Panel c = 'GPX4-targeting compound response')
# ==============================================================================
def build_fig1():
    models = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
    d = models[(models.lineage_group == "Melanoma") | ((models.lineage_group == "Glioma") & models.index.isin(G1_IDS))].copy()
    ct = pd.read_csv(OLD / "CTRP_corrected_model_join.csv")
    ct = ct[(ct.lineage_group == "Melanoma") | ((ct.lineage_group == "Glioma") & ct["ModelID"].isin(G1_IDS))].copy()

    f1b_st = pd.read_csv(AN_V8 / "02_Fig1b_between_lineage_CRISPR_recomputed.csv").query("cohort == 'Group1_MolecularGBM'").set_index("gene")
    f1c_st = pd.read_csv(AN_V8 / "03_Fig1c_between_lineage_CTRPv2_recomputed.csv").query("cohort == 'Group1_MolecularGBM'").set_index("drug")
    cv_old = pd.read_csv(DEP_VER / "CTRP_reproduced_and_grouped_CV_performance.csv")
    cv_v6 = pd.read_csv(AN_V6 / "item2_Fig1d_state_vs_state_plus_BRAF_CV.csv")
    v6_sum = json.loads((AN_V6 / "v6_items_1_to_4_summary.json").read_text(encoding="utf-8"))["item2_fig1d_cv"]

    fig, axs = plt.subplots(2, 2, figsize=(PHYS_W, 6.75))
    fig.subplots_adjust(left=0.105, right=0.975, bottom=0.155, top=0.935, wspace=0.45, hspace=0.52)

    # Panel a: BRAF V600E vs models without a recorded V600E call
    ax = axs[0, 0]
    xpos = [0.0, 1.05, 2.30, 3.35]
    gdata, labels = [], []
    for idx, (xp, lin, status) in enumerate([
        (xpos[0], "Melanoma", True),
        (xpos[1], "Melanoma", False),
        (xpos[2], "Glioma", True),
        (xpos[3], "Glioma", False),
    ]):
        sub = d[(d.lineage_group == lin) & ((d.BRAF_status == "V600E") == status)]
        points_and_iqr(ax, sub.GPX4, xp, MEL if lin == "Melanoma" else GLI,
                       marker="o" if lin == "Melanoma" else "s", open_face=not status, seed=idx + 1, size=17)
        if status:
            labels.append(f"V600E\n(n={len(sub)})")
        else:
            labels.append(f"Models without\na recorded\nV600E call ({len(sub)})")
        gdata.append(sub.rename_axis("ModelID").reset_index().assign(
            panel="a",
            cohort_label="Melanoma" if lin == "Melanoma" else "Molecular_GBM_Group1",
            group_label="V600E" if status else "models_without_a_recorded_V600E_call"
        ))
    ax.axhline(-1.0, color=NEUT, ls="--", lw=1.1, zorder=0)
    ax.axvline(1.69, color=NEUT, ls=":", lw=1.0, zorder=0)
    ax.set(xticks=xpos, xticklabels=labels, ylabel=r"$\it{GPX4}$ Chronos effect",
           xlim=(-0.48, 3.98), ylim=(-4.05, 0.72))
    ax.tick_params(axis="x", labelsize=7.5, pad=2.5)
    ax.text(0.52, 0.28, r"Melanoma ($\it{P}$=0.48)", ha="center", fontsize=7.6, color=MEL, fontweight="bold")
    ax.text(2.82, 0.28, r"Mol. GBM ($\it{P}$=0.46)", ha="center", fontsize=7.6, color=GLI, fontweight="bold")
    panel(ax, "a", r"$\it{BRAF}$ allelic status", xoff=-0.22)

    # Panel b: Basal genetic dependency
    ax = axs[0, 1]
    summary = []
    for yi, (gene, lin) in enumerate([("GPX4", "Melanoma"), ("GPX4", "Glioma"), ("SLC7A11", "Melanoma"), ("SLC7A11", "Glioma")]):
        vals = d.loc[d.lineage_group == lin, gene].dropna()
        q = np.quantile(vals, [0.25, 0.5, 0.75])
        col = MEL if lin == "Melanoma" else GLI
        mark = "o" if lin == "Melanoma" else "s"
        ax.errorbar(q[1], yi, xerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt=mark, color=col,
                    ecolor=col, elinewidth=1.7, capsize=4, capthick=1.5, markersize=6.0,
                    markeredgecolor=INK, markeredgewidth=0.7, zorder=4)
        summary.append({"gene": gene, "lineage": "Melanoma" if lin == "Melanoma" else "Molecular_GBM_Group1",
                        "n": len(vals), "q25": q[0], "median": q[1], "q75": q[2]})
    ax.axvline(0, color=NEUT, lw=1.1, ls="--", zorder=0)
    ax.text(-0.76, 0.50, fmtp_math(float(f1b_st.loc["GPX4", "MW_p"]), "P"), ha="center", va="center", fontsize=7.8, fontweight="bold", color=INK)
    ax.text(-0.42, 2.50, fmtp_math(float(f1b_st.loc["SLC7A11", "MW_p"]), "P"), ha="center", va="center", fontsize=7.8, color=GREY)
    ax.set(
        yticks=range(4),
        yticklabels=[r"$\it{GPX4}$ · Mel", r"$\it{GPX4}$ · GBM", r"$\it{SLC7A11}$ · Mel", r"$\it{SLC7A11}$ · GBM"],
        xlabel="Chronos (median, IQR)", xlim=(-1.55, 0.30), xticks=[-1.5, -1.0, -0.5, 0.0]
    )
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel(ax, "b", "Basal genetic dependency", xoff=-0.34)

    # Panel c: GPX4-targeting compound response
    ax = axs[1, 0]
    ctrows = []
    xt_c = []
    for i, drug in enumerate(["ML210", "RSL3", "ML162"]):
        n_mel_d = int(ct.loc[ct.lineage_group == "Melanoma", drug].notna().sum())
        n_gbm_d = int(ct.loc[ct.lineage_group == "Glioma", drug].notna().sum())
        xt_c.append(f"{drug}\n({n_mel_d}/{n_gbm_d})")
        for lin, off, col, mark in [("Melanoma", -0.20, MEL, "o"), ("Glioma", 0.20, GLI, "s")]:
            vals = ct.loc[ct.lineage_group == lin, drug].dropna()
            points_and_iqr(ax, vals, i + off, col, mark, seed=i + 15, size=15)
            ctrows.append(pd.DataFrame({"drug": drug, "lineage": "Melanoma" if lin == "Melanoma" else "Molecular_GBM_Group1", "AUC": vals.to_numpy()}))
        qv = float(f1c_st.loc[drug, "BH_q_4_drugs"])
        ax.text(i, 17.6, fmtp_math(qv, "q"), ha="center", fontsize=7.6, fontweight="bold", color=INK)
    ax.set(xticks=range(3), xticklabels=xt_c, ylabel="CTRPv2 AUC", ylim=(0.5, 19.8), yticks=[4, 8, 12, 16])
    panel(ax, "c", "GPX4-targeting compound response", xoff=-0.22)

    # Panel d: Held-out ML210 prediction
    ax = axs[1, 1]
    loo_map = cv_old[cv_old.scheme == "original_LOO_reproduced"].set_index("model")["R2_global_mean"].to_dict()
    loo_map["state_plus_BRAF"] = float(v6_sum["LOO_fixed_R2_state_plus_BRAF"])
    lodo_map = cv_v6[cv_v6.scheme == "strict_nested_leave_one_donor_out_full_gene_construction"].set_index("model")["R2_global_mean"].to_dict()

    keys = ["BRAF_allele", "state", "state_plus_BRAF", "state_and_defense", "state_and_disjoint_defense"]
    ylabs = [
        r"$\it{BRAF}$ allele",
        r"$\it{AXL}-\it{MITF}$",
        r"State + $\it{BRAF}$",
        "State+allele\n+defense",
        "State+allele\n+disjoint def.",
    ]
    fig1d_rows = []
    for i, key in enumerate(keys):
        a_val = float(loo_map[key])
        b_val = float(lodo_map[key])
        ax.plot([a_val, b_val], [i, i], color=NEUT, lw=1.9, zorder=1)
        ax.scatter(a_val, i, edgecolors=GREY, facecolors="white", s=36, linewidths=1.35, zorder=3)
        ax.scatter(b_val, i, color=GLI, marker="s", s=34, edgecolors=INK, linewidths=0.7, zorder=4)
        ha = "left" if b_val >= 0 else "right"
        x_txt = (max(a_val, b_val) + 0.03) if b_val >= 0 else (min(a_val, b_val) - 0.03)
        ax.text(x_txt, i, f"{b_val:+.3f}".replace("-", "−"), va="center", ha=ha, fontsize=7.5,
                fontweight="bold", color=GLI if b_val > 0 else GREY)
        fig1d_rows.append({"model": key, "LOO_fixed_ref_R2": a_val, "strict_nested_donor_CV_R2": b_val, "n_models": 42, "n_donors": 39})
    ax.axvline(0, color=INK, lw=1.1, ls="--", zorder=0)
    ax.set(yticks=range(len(keys)), yticklabels=ylabs, xlim=(-0.29, 0.62), xticks=[-0.2, 0.0, 0.2, 0.4],
           ylim=(len(keys) - 0.42, -0.52), xlabel=r"ML210 held-out $\it{R}^2$ (n=42, 39 donors)")
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, labelsize=7.5)
    panel(ax, "d", "Held-out ML210 prediction", xoff=-0.34)

    fig.legend(
        handles=[
            Line2D([], [], color=MEL, marker="o", ms=5.8, ls="", markeredgecolor=INK, markeredgewidth=0.6,
                   label="Melanoma (filled: V600E; open: models without a recorded V600E call)"),
            Line2D([], [], marker="o", ms=5.8, ls="", markerfacecolor="white", markeredgecolor=GREY, markeredgewidth=1.35,
                   label="Fixed-reference LOO"),
            Line2D([], [], color=GLI, marker="s", ms=5.8, ls="", markeredgecolor=INK, markeredgewidth=0.6,
                   label="Molecular GBM (filled: V600E; open: models without a recorded V600E call)"),
            Line2D([], [], color=GLI, marker="s", ms=5.8, ls="", markeredgecolor=INK, markeredgewidth=0.6,
                   label="Fold-fitted donor CV"),
        ],
        loc="lower center", bbox_to_anchor=(0.495, 0.006), ncol=2,
        columnspacing=0.65, handletextpad=0.25, handlelength=1.1, fontsize=7.5
    )

    srcs = [
        save_csv(pd.concat(gdata, ignore_index=True), "Fig1a_GPX4_by_BRAF.csv"),
        save_csv(pd.DataFrame(summary), "Fig1b_lineage_quantiles.csv"),
        save_csv(pd.concat(ctrows, ignore_index=True), "Fig1c_CTRP_AUC.csv"),
        save_csv(pd.DataFrame(fig1d_rows), "Fig1d_CV_metrics.csv"),
    ]
    save_fig(fig, "Fig1", "Fig1_Basal_GPX4_and_State", True, srcs)


# ==============================================================================
# FIG. 5 (Panel c updated to WHO 2021 Group 1 Molecular GBM n=50)
# ==============================================================================
def build_fig5():
    nc = pd.read_csv(DEP_VER / "basal_actual_NC_SCP_vs_GPX4_additional.csv")
    nc = nc[(nc.lineage == "Melanoma") & (nc.subset == "all")].set_index("signature")
    cor_mel = pd.read_csv(DEP_VER / "basal_state_correlations_recalculation.csv")
    cor_g1 = pd.read_csv(AN_V8 / "04_Fig5c_basal_state_correlations_recomputed.csv").query("cohort == 'Group1_MolecularGBM' and lineage == 'Glioma'")
    models = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
    ex = pd.read_csv(OLD / "official_expression_program_scores.csv", index_col=0)
    plot = ex.join(models[["GPX4"]], how="inner")
    plot = plot[(plot.lineage_group == "Melanoma") & plot.GPX4.notna()].copy()
    co = pd.read_csv(DEP_VER / "selenoprotein_coessentiality_recalculation.csv").sort_values("lineage_centered_r", ascending=False).reset_index(drop=True)

    fig, axs = plt.subplots(2, 2, figsize=(PHYS_W, 6.45))
    fig.subplots_adjust(left=0.165, right=0.96, bottom=0.095, top=0.93, wspace=0.45, hspace=0.46)

    # Panel a
    ax = axs[0, 0]
    features = [
        ("Dev_NC_SCP_Core_Human", "NC/SCP core"),
        ("Dev_NC_SCP_Hub_Kastriti_GSE201257_Ortho", "NC/SCP hub"),
        ("Disjoint_NC_SCP_Progenitor", "Restricted NC"),
        ("Master_NC_Progenitor_TFs_Receptors", "NC TF/rec."),
        ("Dev_NC_FetalMel_Belote_GSE151091", "Fetal mel."),
        ("Dev_Mature_Melanocyte_Human", "Mature mel."),
    ]
    forest = []
    for label, row in [(lbl, nc.loc[key]) for key, lbl in features] + [(r"$\it{AXL}-\it{MITF}$", cor_mel[(cor_mel.lineage == "Melanoma") & (cor_mel.feature == "dediff")].iloc[0])]:
        i = len(forest)
        sig = i >= 5
        col = MEL if sig else GREY
        ax.errorbar(row.rho, i, xerr=[[row.rho - row.CI_low], [row.CI_high - row.rho]],
                    fmt="o", color=col, ecolor=col, elinewidth=1.6, capsize=3.5, capthick=1.3,
                    markersize=5.5, markeredgecolor=INK if sig else GREY, markeredgewidth=0.7, zorder=4)
        forest.append({"label": label, "rho": row.rho, "CI_low": row.CI_low, "CI_high": row.CI_high, "p": row.p, "n": 65})
    ax.axvline(0, color=NEUT, lw=1.1, ls="--", zorder=0)
    ax.set(yticks=range(7), yticklabels=[x["label"] for x in forest], xlim=(-0.92, 0.92),
           xticks=[-0.8, -0.4, 0.0, 0.4, 0.8], xlabel=r"Spearman $\it{\rho}$ with $\it{GPX4}$ (95% CI)")
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel(ax, "a", "Basal NC/SCP specificity", xoff=-0.38)

    # Panel b
    ax = axs[0, 1]
    for status, open_f, lbl in [
        ("V600E", False, "V600E (44)"),
        ("without_recorded_V600E", True, "Without rec. V600E call (21)"),
    ]:
        z = plot[(plot.BRAF_status == "V600E") == (status == "V600E")]
        ax.scatter(z.dediff, z.GPX4, facecolors="white" if open_f else MEL, edgecolors=MEL,
                   s=22, linewidths=0.95, alpha=0.88, label=lbl, zorder=3)
    x = plot.dediff.to_numpy()
    y = plot.GPX4.to_numpy()
    b, a = np.polyfit(x, y, 1)
    xx = np.linspace(x.min(), x.max(), 120)
    yhat = a + b * x
    sd = np.sqrt(np.sum((y - yhat) ** 2) / (len(x) - 2))
    se = sd * np.sqrt(1 / len(x) + (xx - x.mean()) ** 2 / np.sum((x - x.mean()) ** 2))
    ci = stats.t.ppf(0.975, len(x) - 2) * se
    ax.plot(xx, a + b * xx, color=INK, lw=1.6, zorder=4)
    ax.fill_between(xx, a + b * xx - ci, a + b * xx + ci, color=NEUT, alpha=0.55, zorder=1)
    ax.set(xlabel=r"$\it{AXL}-\it{MITF}$ score", ylabel=r"$\it{GPX4}$ Chronos",
           ylim=(-1.54, 0.38), yticks=[-1.4, -1.0, -0.6, -0.2, 0.2])
    ax.text(0.03, 0.04, r"n=65; $\it{\rho}$=−0.598" + "\n" + r"BH $\it{q}$=1.5×$10^{-6}$",
            transform=ax.transAxes, fontsize=7.6, fontweight="bold", va="bottom", color=INK,
            bbox=dict(facecolor="white", edgecolor="none", alpha=0.92, pad=1.8), zorder=6)
    ax.legend(loc="upper right", bbox_to_anchor=(1.02, 1.03), fontsize=7.5,
              handletextpad=0.28, borderpad=0.15, frameon=False)
    panel(ax, "b", "Melanoma state association", xoff=-0.24)

    # Panel c: Molecular GBM state proxies (n=50)
    ax = axs[1, 0]
    gli = cor_g1[cor_g1.feature.isin(["Glioma_MES", "Glioma_NPC", "Glioma_OPC", "Glioma_AC"])].copy()
    gli = gli.set_index("feature").loc[["Glioma_MES", "Glioma_NPC", "Glioma_OPC", "Glioma_AC"]].reset_index()
    for i, r in gli.iterrows():
        ax.errorbar(r.rho, i, xerr=[[r.rho - r.CI_low], [r.CI_high - r.rho]], fmt="s",
                    color=GLI, ecolor=GLI, elinewidth=1.6, capsize=3.5, capthick=1.3,
                    markersize=5.8, markeredgecolor=INK, markeredgewidth=0.7, zorder=4)
        ax.text(r.CI_high + 0.035, i, rf"$\it{{\rho}}$={r.rho:+.2f}".replace("-", "−"), va="center", fontsize=7.6, color=INK)
    ax.axvline(0, color=NEUT, lw=1.1, ls="--", zorder=0)
    ax.set(yticks=range(4), yticklabels=["MES-like", "NPC-like", "OPC-like", "AC-like"],
           xlim=(-0.55, 0.56), xticks=[-0.4, -0.2, 0.0, 0.2, 0.4],
           xlabel=r"Spearman $\it{\rho}$ (95% CI, n=50)")
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel(ax, "c", "Molecular GBM state proxies", xoff=-0.38)

    # Panel d
    ax = axs[1, 1]
    yco = np.arange(len(co))
    ax.barh(yco, co.lineage_centered_r, height=0.58, color=GLI, edgecolor=INK, linewidth=1.0, hatch="///", alpha=0.92, zorder=3)
    for i, r in co.iterrows():
        ax.text(r.lineage_centered_r + 0.02, i, f"{r.lineage_centered_r:.3f}", va="center", fontsize=7.8, fontweight="bold", color=INK)
    ax.set(yticks=yco, yticklabels=[rf"$\it{{{g}}}$" for g in co.gene],
           xlim=(0, 0.72), xticks=[0.0, 0.2, 0.4, 0.6],
           xlabel=r"Oncotree-centered $\it{r}$ (n=1,178)")
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel(ax, "d", "Selenoprotein co-essentiality", xoff=-0.28)

    srcs = [
        save_csv(pd.DataFrame(forest), "Fig5a_NC_specificity.csv"),
        save_csv(plot.rename_axis("ModelID").reset_index(), "Fig5b_state_scatter.csv"),
        save_csv(gli, "Fig5c_glioma_proxy_CI.csv"),
        save_csv(co, "Fig5d_Sec_coessentiality.csv"),
    ]
    save_fig(fig, "Fig5", "Fig5_Basal_State_and_NC_Specificity", True, srcs)


# ==============================================================================
# FIG. 6 (Panel d updated to WHO 2021 Group 1 Molecular GBM n=50 / n=36)
# ==============================================================================
def build_fig6():
    gw = pd.read_csv(MECH / "11_melanoma_genomewide_GPX4_correlations.csv.gz").sort_values("rank_pos_resistance").reset_index(drop=True)
    part_gpx = pd.read_csv(MECH / "04_melanoma_partial_spearman.csv")
    part_ctrp = pd.read_csv(MECH / "25_full_CTRP_melanoma_partial_spearman.csv")
    cv_df = pd.read_csv(MECH / "07_melanoma_strict_nested_CV.csv")
    cv_extra = pd.read_csv(SUPP_V2 / "literal_pigment_deletion_and_AIFM2_CV.csv")
    mz_raw = pd.read_csv(MECH / "master_depmap_scores_rawLog2TPM.csv", index_col=0)
    ctrp_full = pd.read_csv(OLD / "CTRP_corrected_model_join.csv").set_index("ModelID")

    expr_small = pd.read_csv(
        DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in ["TYR", "TYRP1", "DCT", "PMEL", "MLANA"],
        index_col=0,
    )
    expr_small.columns = [c.split(" (")[0] for c in expr_small.columns]
    ctrp_full = ctrp_full.join(
        expr_small[["TYR", "TYRP1", "DCT", "PMEL", "MLANA"]].mean(axis=1).rename("Pigmentation_Core5"),
        how="inner",
    )

    fig = plt.figure(figsize=(PHYS_W, 7.80))
    gs_top = fig.add_gridspec(1, 2, width_ratios=[1.02, 1.0], left=0.105, right=0.975, bottom=0.555, top=0.935, wspace=0.38)
    gs_bot = fig.add_gridspec(1, 2, width_ratios=[0.90, 1.10], left=0.210, right=0.925, bottom=0.075, top=0.455, wspace=0.38)

    # Panel a
    ax = fig.add_subplot(gs_top[0, 0])
    idx_curve = np.unique(np.concatenate([
        np.arange(0, 200),
        np.linspace(200, len(gw) - 201, 450, dtype=int),
        np.arange(len(gw) - 200, len(gw)),
    ]))
    curve = gw.iloc[idx_curve]
    ax.axvspan(1, 66, color=PALETTE["red_pale"], alpha=1.0, zorder=0)
    ax.axhline(0, color=NEUT, lw=1.1, ls="--", zorder=1)
    ax.plot(curve["rank_pos_resistance"], curve["rho_GPX4"], color=PALETTE["dark_grey"], lw=1.6, zorder=2)

    pig_genes = ["PMEL", "MLANA", "SLC45A2", "TYRP1", "TRPM1", "GPR143", "DCT", "TYR"]
    lyso_genes = ["CTNS", "LAMP1", "LAMP2"]
    gw_idx = gw.set_index("gene")
    ax.scatter(gw_idx.loc[pig_genes, "rank_pos_resistance"], gw_idx.loc[pig_genes, "rho_GPX4"],
               color=MEL, marker="o", s=26, edgecolors=INK, linewidths=0.55, zorder=5)
    ax.scatter(gw_idx.loc[lyso_genes, "rank_pos_resistance"], gw_idx.loc[lyso_genes, "rho_GPX4"],
               color=GLI, marker="s", s=34, edgecolors=INK, linewidths=0.6, zorder=5)
    ax.scatter([gw_idx.loc["SLC7A11", "rank_pos_resistance"]], [gw_idx.loc["SLC7A11", "rho_GPX4"]],
               color=TEAL, marker="^", s=40, edgecolors=INK, linewidths=0.6, zorder=5)
    axl_r = gw_idx.loc["AXL"]
    ax.scatter([axl_r["rank_pos_resistance"]], [axl_r["rho_GPX4"]],
               color=GREY, marker="D", s=28, edgecolors=INK, linewidths=0.6, zorder=5)

    ax.annotate(
        "Top 0.35% (8 pigment genes)\n"
        r"$\it{PMEL}$ #8, $\it{MLANA}$ #9, $\it{SLC45A2}$ #12," + "\n"
        r"$\it{TYRP1}$ #18, $\it{TRPM1}$ #20, $\it{GPR143}$ #22," + "\n"
        r"$\it{DCT}$ #26, $\it{TYR}$ #65",
        xy=(45, 0.53), xytext=(2200, 0.62),
        fontsize=7.5, color=MEL, fontweight="bold", va="top", ha="left", linespacing=1.22,
        arrowprops=dict(arrowstyle="->", color=MEL, lw=1.1, shrinkA=2, shrinkB=3),
        bbox=dict(boxstyle="round,pad=0.25", facecolor=PALETTE["red_pale"], edgecolor=MEL, lw=0.8), zorder=6,
    )
    ax.annotate(r"$\it{CTNS}$ #859", xy=(gw_idx.loc["CTNS", "rank_pos_resistance"], gw_idx.loc["CTNS", "rho_GPX4"]),
                xytext=(2400, 0.25), fontsize=7.5, color=GLI, fontweight="bold", va="center",
                arrowprops=dict(arrowstyle="->", color=GLI, lw=0.95, shrinkA=1, shrinkB=3), zorder=6)
    ax.annotate(r"$\it{LAMP1}$ #3,969", xy=(gw_idx.loc["LAMP1", "rank_pos_resistance"], gw_idx.loc["LAMP1", "rho_GPX4"]),
                xytext=(5200, 0.14), fontsize=7.5, color=GLI, fontweight="bold", va="center",
                arrowprops=dict(arrowstyle="->", color=GLI, lw=0.95, shrinkA=1, shrinkB=3), zorder=6)
    ax.annotate(r"$\it{LAMP2}$ #8,708", xy=(gw_idx.loc["LAMP2", "rank_pos_resistance"], gw_idx.loc["LAMP2", "rho_GPX4"]),
                xytext=(5800, -0.27), fontsize=7.5, color=GLI, va="top",
                arrowprops=dict(arrowstyle="->", color=GLI, lw=0.95, shrinkA=1, shrinkB=3), zorder=6)
    ax.annotate(r"$\it{SLC7A11}$ #11,408", xy=(gw_idx.loc["SLC7A11", "rank_pos_resistance"], gw_idx.loc["SLC7A11", "rho_GPX4"]),
                xytext=(10800, 0.08), fontsize=7.5, color=TEAL, fontweight="bold", va="bottom",
                arrowprops=dict(arrowstyle="->", color=TEAL, lw=0.95, shrinkA=1, shrinkB=3), zorder=6)
    ax.annotate(r"$\it{AXL}$ #18,792", xy=(axl_r["rank_pos_resistance"], axl_r["rho_GPX4"]),
                xytext=(12400, -0.52), fontsize=7.5, color=PALETTE["dark_grey"], va="center",
                arrowprops=dict(arrowstyle="->", color=GREY, lw=0.95, shrinkA=1, shrinkB=3), zorder=6)
    ax.set(xlim=(-600, 19500), ylim=(-0.66, 0.68), xticks=[1, 5000, 10000, 15000, 18888],
           xticklabels=["1", "5k", "10k", "15k", "18.9k"], yticks=[-0.6, -0.3, 0.0, 0.3, 0.6],
           xlabel="Melanoma gene rank (18,888 genes)", ylabel=r"Spearman $\it{\rho}$ with $\it{GPX4}$ KO")
    ax.set_title("Genome-wide rank in melanoma", loc="left", pad=8, fontweight="bold", fontsize=9.0, color=INK)
    fig.text(0.018, 0.955, "a", fontweight="bold", fontsize=12.5, va="bottom", ha="left", color=INK)

    fig6a_df = gw_idx.loc[
        pig_genes + ["MITF", "SLC3A2", "CTNS", "LAMP1", "GCLC", "TFEB", "CTSB", "LAMP2", "GSS", "SLC7A11", "TFE3", "AXL"]
    ][["rho_GPX4", "rank_pos_resistance"]].reset_index()

    # Panel b
    ax = fig.add_subplot(gs_top[0, 1])
    axes_specs = [
        ("Melanin_Core5", "Pigment.\ncore", "Lysosome_Core4+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10", "Lysosome_KEGG_Full+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10"),
        ("Melanin_Enzymes3", "Mel.\nenz.", "Lysosome_Core4+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10", "Lysosome_KEGG_Full+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10"),
        ("Lysosome_Core4", "Lyso.\ncore", "Melanin_Core5+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10", "Melanin_Core5+Cys_GSH_Core+MITF_Single+AXL_Program_Orig10"),
        ("Cys_GSH_Core", "Cys/\nGSH", "Melanin_Core5+Lysosome_Core4+MITF_Single+AXL_Program_Orig10", "Melanin_Core5+Lysosome_KEGG_Full+MITF_Single+AXL_Program_Orig10"),
        ("MITF_Single", r"$\it{MITF}$" + "\n(adj.)", "Melanin_Core5", "Melanin_Core5"),
        ("AXL_Program_Orig10", r"$\it{AXL}$" + "\n(adj.)", "Melanin_Core5", "Melanin_Core5"),
    ]
    gpx_sub = part_gpx[(part_gpx["scale"] == "pan_z") & (part_gpx["unit"] == "model") & (part_gpx["endpoint"] == "GPX4_Chronos")]
    eps = [
        ("GPX4_Chronos", GLI, "", r"$\it{GPX4}$ (65)"),
        ("ML210", MEL, "///", "ML210 (43)"),
        ("RSL3", GRN, "\\\\\\", "RSL3 (45)"),
        ("ML162", TEAL, "..", "ML162 (44)"),
    ]
    xa = np.arange(len(axes_specs))
    w = 0.20
    fig6b_rows = []
    for ei, (ep, col, htc, lab) in enumerate(eps):
        vals, pvals = [], []
        for pred, lbl, adj_g, adj_c in axes_specs:
            r = gpx_sub[(gpx_sub["predictor"] == pred) & (gpx_sub["adjusted_for"] == adj_g)].iloc[0] if ep == "GPX4_Chronos" else part_ctrp[(part_ctrp["drug"] == ep) & (part_ctrp["predictor"] == pred) & (part_ctrp["adjusted_for"] == adj_c)].iloc[0]
            vals.append(r["partial_rho"])
            pvals.append(r["partial_p"])
            fig6b_rows.append({
                "endpoint": ep,
                "axis": "Pigmentation_Core5" if pred == "Melanin_Core5" else pred,
                "adjusted_for": (adj_g if ep == "GPX4_Chronos" else adj_c).replace("Melanin_Core5", "Pigmentation_Core5"),
                "partial_rho": r["partial_rho"], "nominal_partial_p": r["partial_p"], "n": r["n"]
            })
        ax.bar(xa + (ei - 1.5) * w, vals, width=w, color=col, edgecolor=INK, linewidth=0.85, hatch=htc, label=lab, zorder=3)
        for bi, (v, pv) in enumerate(zip(vals, pvals)):
            star = "***" if pv < 0.001 else ("**" if pv < 0.01 else ("*" if pv < 0.05 else ""))
            if star:
                ax.text(xa[bi] + (ei - 1.5) * w, v + (0.015 if v >= 0 else -0.02), star,
                        ha="center", va="bottom" if v >= 0 else "top", fontsize=7.6, fontweight="bold", color=INK)
    ax.axhline(0, color=INK, lw=1.1)
    ax.set_xticks(xa)
    ax.set_xticklabels([s[1] for s in axes_specs], fontsize=7.5)
    ax.set_ylim(-0.28, 0.88)
    ax.set_yticks([-0.2, 0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_ylabel(r"Partial $\it{\rho}$ (resistance > 0)")
    ax.legend(ncol=2, loc="upper right", fontsize=7.5, columnspacing=0.6, handletextpad=0.35, handlelength=1.4)
    ax.text(0.98, 0.76, "3-axis LMG (Pigment. core):\n85.8–94.5% of " + r"$\it{R}^2$",
            transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color=INK,
            bbox=dict(boxstyle="round,pad=0.22", facecolor="#F8F8F8", edgecolor=NEUT, lw=0.8))
    ax.set_title("Three-axis partial rank (nom. P)", loc="left", pad=8, fontweight="bold", fontsize=9.0, color=INK)
    fig.text(0.515, 0.955, "b", fontweight="bold", fontsize=12.5, va="bottom", ha="left", color=INK)

    # Panel c
    ax = fig.add_subplot(gs_bot[0, 0])
    cv_rows_spec = [
        ("Melanin_Core5_only", "Pigmentation core (5)"),
        ("Melanin_Enzymes3_only", "Melanin enz. (3)"),
        ("Benchmark_AXL_minus_MITF_Orig", r"$\it{AXL}-\it{MITF}$ (19)"),
        ("AXL_minus_MITF_SOX10_literal_del", r"$\it{AXL}-[\it{MITF},\it{SOX10}]$"),
        ("AXL_minus_MITF_Single", r"$\it{AXL}-\it{MITF}$ (1)"),
        ("Melanocyte_NonPigment_only", "Non-pigment ID (9)"),
        ("Lysosome_CLEAR_Broad_only", "Lyso. CLEAR (28)"),
        ("Lysosome_Core4_only", "Lyso. core (4)"),
        ("CTNS_only", r"$\it{CTNS}$ alone"),
        ("Cys_GSH_Core_only", "Cys/GSH (6)"),
    ]
    yb = np.arange(len(cv_rows_spec))
    hb = 0.205
    cv_eps = [
        ("GPX4_Chronos", "GPX4_Chronos", GLI, "", r"$\it{GPX4}$ (65)"),
        ("ML210", "ML210_all_n43", MEL, "///", "ML210 (43)"),
        ("RSL3", "RSL3", GRN, "\\\\\\", "RSL3 (45)"),
        ("ML162", "ML162", TEAL, "..", "ML162 (44)"),
    ]
    fig6c_rows = []
    for ei, (ep_orig, ep_ext, col, htc, lab) in enumerate(cv_eps):
        sub_o = cv_df[cv_df["endpoint"] == ep_orig].set_index("model")
        sub_e = cv_extra[cv_extra["endpoint"] == ep_ext].set_index("model")
        vals = []
        for m, _ in cv_rows_spec:
            v = float(sub_e.loc[m, "R2_global"]) if m in sub_e.index else float(sub_o.loc[m, "R2_global"])
            vals.append(v)
            fig6c_rows.append({"endpoint": ep_ext, "model": "Pigmentation_Core5_only" if m == "Melanin_Core5_only" else m, "R2_global": v})
        ax.barh(yb + (1.5 - ei) * hb, vals, height=hb, color=col, edgecolor=INK, linewidth=0.7, hatch=htc, label=lab, zorder=3)
    ax.axvline(0, color=INK, lw=1.1)
    ax.set_yticks(yb)
    ax.set_yticklabels([lbl for _, lbl in cv_rows_spec], fontsize=7.5)
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.36, 0.50)
    ax.set_xticks([-0.3, 0.0, 0.2, 0.4])
    ax.set_xlabel(r"Fold-fitted donor CV $\it{R}^2$")
    ax.legend(loc="lower right", fontsize=7.5, handletextpad=0.35, handlelength=1.35)
    ax.set_title("Nested donor CV (ML210 n=43)", loc="left", pad=8, fontweight="bold", fontsize=9.0, color=INK)
    fig.text(0.018, 0.475, "c", fontweight="bold", fontsize=12.5, va="bottom", ha="left", color=INK)

    # Panel d: Pigmentation-core RNA-score strata vs WHO 2021 Group 1 Molecular GBM (n=50 / n=36)
    ax = fig.add_subplot(gs_bot[0, 1])
    gli_gpx = mz_raw[(mz_raw["lineage_group"] == "Glioma") & mz_raw.index.isin(G1_IDS)]["GPX4_Chronos"].dropna().to_numpy()
    mel_m = mz_raw[mz_raw["lineage_group"] == "Melanoma"].dropna(subset=["GPX4_Chronos", "Melanin_Core5"])
    mel_lo_gpx = mel_m[mel_m["Melanin_Core5"] < 5.0]["GPX4_Chronos"].to_numpy()
    mel_hi_gpx = mel_m[mel_m["Melanin_Core5"] >= 5.0]["GPX4_Chronos"].to_numpy()

    gli_rsl = ctrp_full[(ctrp_full["lineage_group"] == "Glioma") & ctrp_full.index.isin(G1_IDS)]["RSL3"].dropna().to_numpy()
    mel_c = ctrp_full[ctrp_full["lineage_group"] == "Melanoma"].dropna(subset=["RSL3", "Pigmentation_Core5"])
    mel_lo_rsl = mel_c[mel_c["Pigmentation_Core5"] < 5.0]["RSL3"].to_numpy()
    mel_hi_rsl = mel_c[mel_c["Pigmentation_Core5"] >= 5.0]["RSL3"].to_numpy()

    points_and_iqr(ax, gli_gpx, 0, GLI, marker="s", seed=1, size=14)
    points_and_iqr(ax, mel_lo_gpx, 1, MEL, marker="o", open_face=True, seed=2, size=14)
    points_and_iqr(ax, mel_hi_gpx, 2, MEL, marker="o", open_face=False, seed=3, size=14)
    ax.set_ylabel(r"$\it{GPX4}$ Chronos", color=GLI)
    ax.tick_params(axis="y", colors=GLI)
    ax.set_ylim(-3.82, 0.72)
    ax.set_yticks([-3.0, -2.0, -1.0, 0.0])

    ax2 = ax.twinx()
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(True)
    ax2.spines["right"].set_linewidth(1.35)
    ax2.spines["right"].set_color(MEL)
    points_and_iqr(ax2, gli_rsl, 3.5, GLI, marker="s", seed=4, size=14)
    points_and_iqr(ax2, mel_lo_rsl, 4.5, MEL, marker="o", open_face=True, seed=5, size=14)
    points_and_iqr(ax2, mel_hi_rsl, 5.5, MEL, marker="o", open_face=False, seed=6, size=14)
    ax2.set_ylabel("RSL3 AUC", color=MEL, labelpad=3)
    ax2.set_ylim(-0.6, 19.6)
    ax2.set_yticks([2, 6, 10, 14, 18])
    ax2.tick_params(axis="y", colors=MEL, labelsize=7.8, width=1.35, length=3.8)

    ax.axvline(2.75, color=NEUT, ls="--", lw=1.2)
    ax.set_xticks([0, 1, 2, 3.5, 4.5, 5.5])
    ax.set_xticklabels([
        f"GBM\n({len(gli_gpx)})", f"Low\n<5 ({len(mel_lo_gpx)})", f"High\n≥5 ({len(mel_hi_gpx)})",
        f"GBM\n({len(gli_rsl)})", f"Low\n<5 ({len(mel_lo_rsl)})", f"High\n≥5 ({len(mel_hi_rsl)})",
    ], fontsize=7.5)
    ax.text(1.0, 0.36, r"$\it{GPX4}$ KO", ha="center", fontsize=8.0, fontweight="bold", color=GLI)
    ax.text(4.5, 0.36, "RSL3 AUC", ha="center", fontsize=8.0, fontweight="bold", color=MEL)
    ax.set_xlim(-0.55, 6.08)
    ax.text(0.62, -3.62, r"$\it{P}$=.0070", ha="center", fontsize=7.5, color=INK, fontweight="bold")
    ax.text(1.95, -3.62, r"1.8×$10^{-12}$", ha="center", fontsize=7.5, color=MEL, fontweight="bold")
    ax.text(4.18, -3.62, r"$\it{P}$=.70", ha="center", fontsize=7.5, color=INK, fontweight="bold")
    ax.text(5.38, -3.62, r"7.8×$10^{-9}$", ha="center", fontsize=7.5, color=MEL, fontweight="bold")
    ax.set_title("Pigmentation-core strata vs GBM", loc="left", pad=8, fontweight="bold", fontsize=9.0, color=INK)
    fig.text(0.498, 0.475, "d", fontweight="bold", fontsize=12.5, va="bottom", ha="left", color=INK)

    srcs = [
        save_csv(fig6a_df, "Fig6a_genomewide_candidate_ranks.csv"),
        save_csv(pd.DataFrame(fig6b_rows), "Fig6b_partial_spearman.csv"),
        save_csv(pd.DataFrame(fig6c_rows), "Fig6c_nested_CV_full_n43.csv"),
        save_csv(
            pd.DataFrame(
                [{"endpoint": "GPX4_Chronos", "group": g, "value": v}
                 for g, arr in [("Molecular_GBM_Group1", gli_gpx), ("Mel_LowPigmentCore_lt5", mel_lo_gpx), ("Mel_HighPigmentCore_ge5", mel_hi_gpx)]
                 for v in arr]
                + [{"endpoint": "RSL3_AUC", "group": g, "value": v}
                   for g, arr in [("Molecular_GBM_Group1", gli_rsl), ("Mel_LowPigmentCore_lt5", mel_lo_rsl), ("Mel_HighPigmentCore_ge5", mel_hi_rsl)]
                   for v in arr]
            ),
            "Fig6d_score_strata.csv"
        ),
    ]
    save_fig(fig, "Fig6", "Fig6_Three_Axis_Pigmentation_Dissection", True, srcs)


# ==============================================================================
# FIG. 7 (Updated treatment header 'High-grade astrocytic glioma' & basal 'Molecular GBM')
# ==============================================================================
def build_fig7():
    fig = plt.figure(figsize=(PHYS_W, 6.45))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    ax.set(xlim=(0, 1), ylim=(0, 1))

    def rbox(x, y, w, h, fc="white", ec=INK, lw=1.35, ls="-", r=0.012, z=2):
        ax.add_patch(FancyBboxPatch(
            (x, y), w, h, boxstyle=f"round,pad=0.004,rounding_size={r}",
            facecolor=fc, edgecolor=ec, linewidth=lw, linestyle=ls, zorder=z
        ))

    def arrow(x1, y1, x2, y2, col=INK, lw=1.45, rad=0.0, z=4):
        ax.add_patch(FancyArrowPatch(
            (x1, y1), (x2, y2), arrowstyle="-|>,head_length=5.5,head_width=3.5",
            connectionstyle=f"arc3,rad={rad}", color=col, linewidth=lw, zorder=z
        ))

    ax.text(0.022, 0.968, "a", fontsize=12.5, fontweight="bold", va="center", color=INK)
    ax.text(0.052, 0.968, "Lineage-divergent transcriptional adaptation under MAPK inhibition (treatment cohorts)",
            fontsize=8.9, fontweight="bold", va="center", color=INK)

    rbox(0.20, 0.878, 0.60, 0.062, fc="#F4F6F9", ec=INK, lw=1.45, r=0.010, z=2)
    ax.text(0.50, 0.920, r"Shared oncogenic context: $\it{BRAF}$ V600E in neuroectodermal lineages",
            ha="center", va="center", fontsize=8.3, fontweight="bold", color=INK, zorder=3)
    ax.text(0.50, 0.892, "MAPK pathway inhibition (BRAFi / BRAFi + MEKi)  ·  Shared cell-cycle arrest (6/6 mel., 3/3 gli.)",
            ha="center", va="center", fontsize=7.5, color=PALETTE["dark_grey"], zorder=3)

    arrow(0.34, 0.876, 0.250, 0.835, col=MEL, lw=1.7)
    arrow(0.66, 0.876, 0.750, 0.835, col=GLI, lw=1.7)

    # Left container: Melanoma treatment adaptation
    rbox(0.022, 0.490, 0.456, 0.340, fc="white", ec=MEL, lw=1.5, r=0.012, z=2)
    rbox(0.026, 0.778, 0.448, 0.048, fc=PALETTE["red_pale"], ec="none", lw=0, r=0.008, z=3)
    ax.text(0.250, 0.802, r"Melanoma · Neural crest (6 human $\it{BRAF}$ V600E lines)",
            ha="center", va="center", fontsize=7.9, fontweight="bold", color=MEL, zorder=4)

    rbox(0.040, 0.662, 0.420, 0.102, fc="#FFF9F9", ec=PALETTE["red_2"], lw=1.0, r=0.008, z=3)
    ax.text(0.250, 0.744, r"Curated NC TF/receptor ↑ (+1.28) & $\it{MITF}$ ↓ (−1.98)",
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK, zorder=4)
    ax.text(0.250, 0.696, r"Consistent $\it{FOXD3}$, $\it{NGFR}$, $\it{SOX10}$ rise in bulk DTP" + "\n"
            r"across scoring scales; 5-gene GSH panel ↓ (−0.42 mRNA).",
            ha="center", va="center", fontsize=7.5, color=PALETTE["dark_grey"], linespacing=1.28, zorder=4)
    arrow(0.250, 0.659, 0.250, 0.628, col=MEL, lw=1.35)

    rbox(0.040, 0.506, 0.420, 0.118, fc="#FAFAFA", ec=NEUT, lw=1.0, ls="--", r=0.008, z=3)
    ax.text(0.250, 0.604, "Stage-dependent kinetics & clinical boundary",
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK, zorder=4)
    ax.text(0.250, 0.551, "Mean bulk melanin-enzyme RNA rises at 48 h (+0.97)\n"
            r"& DTP (+0.73; 5/6 > 0), dropping in $\it{n}$=2 SDR (−2.49);" + "\n"
            "paired bulk biopsies (3 cohorts) do not validate NC rise.",
            ha="center", va="center", fontsize=7.5, color=PALETTE["dark_grey"], linespacing=1.25, zorder=4)

    # Right container: BRAF V600E high-grade astrocytic glioma models
    rbox(0.522, 0.490, 0.456, 0.340, fc="white", ec=GLI, lw=1.5, r=0.012, z=2)
    rbox(0.526, 0.778, 0.448, 0.048, fc=PALETTE["blue_pale"], ec="none", lw=0, r=0.008, z=3)
    ax.text(0.750, 0.802, r"High-grade astrocytic glioma · CNS (3 $\it{BRAF}$ V600E models)",
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=GLI, zorder=4)

    rbox(0.540, 0.662, 0.420, 0.102, fc="#F7FAFE", ec="#98B7D8", lw=1.0, r=0.008, z=3)
    ax.text(0.750, 0.744, "Smaller NC TF shift (−0.13) & variable glial markers",
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK, zorder=4)
    ax.text(0.750, 0.696, r"Exploratory $\it{P}$=0.012 vs melanoma across all scales;" + "\n"
            r"$\it{PDGFRA}$/$\it{MBP}$ rise in BT-40, $\it{GFAP}$ in SU-aGBM5.",
            ha="center", va="center", fontsize=7.5, color=PALETTE["dark_grey"], linespacing=1.28, zorder=4)
    arrow(0.750, 0.659, 0.750, 0.628, col=GLI, lw=1.35)

    rbox(0.540, 0.506, 0.420, 0.118, fc="#FAFAFA", ec=NEUT, lw=1.0, ls="--", r=0.008, z=3)
    ax.text(0.750, 0.604, "Heterogeneous redox/xCT shifts & study scope",
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=INK, zorder=4)
    ax.text(0.750, 0.551, r"GSH +0.17 (rank-sensitive); $\it{SLC7A11}$/$\it{SLC3A2}$ diverge by" + "\n"
            r"model, $\it{ACSL4}$ ↓, baseline $\it{TYR}$ undetected; 47-feature" + "\n"
            r"contrasts exploratory (BH $\it{q}$≥0.08) across studies/regimens.",
            ha="center", va="center", fontsize=7.5, color=PALETTE["dark_grey"], linespacing=1.25, zorder=4)

    rbox(0.483, 0.784, 0.034, 0.036, fc="white", ec=GREY, lw=0.95, r=0.006, z=5)
    ax.text(0.500, 0.802, "vs", ha="center", va="center", fontsize=7.6, fontweight="bold", color=PALETTE["dark_grey"], zorder=6)

    ax.plot([0.022, 0.30], [0.452, 0.452], color=GREY, ls="--", lw=1.2, zorder=2)
    ax.plot([0.70, 0.978], [0.452, 0.452], color=GREY, ls="--", lw=1.2, zorder=2)
    rbox(0.305, 0.434, 0.390, 0.036, fc="#F5F5F5", ec=GREY, lw=1.0, r=0.008, z=3)
    ax.text(0.500, 0.452, "Separate cohorts  ·  No cross-cohort pooling",
            ha="center", va="center", fontsize=7.6, fontweight="bold", color=PALETTE["dark_grey"], zorder=4)

    # Section b: Independent Basal Functional Vulnerability
    ax.text(0.022, 0.402, "b", fontsize=12.5, fontweight="bold", va="center", color=INK)
    ax.text(0.052, 0.402, r"Independent basal functional vulnerability (DepMap 24Q4 CRISPR & CTRPv2; no detected $\it{BRAF}$ allelic shift)",
            fontsize=8.6, fontweight="bold", va="center", color=INK)

    # Left basal box: Melanoma
    rbox(0.022, 0.148, 0.456, 0.228, fc="white", ec=MEL, lw=1.45, r=0.012, z=2)
    rbox(0.026, 0.326, 0.448, 0.046, fc=PALETTE["red_pale"], ec="none", lw=0, r=0.008, z=3)
    ax.text(0.250, 0.349, "Melanoma · Skin #22 (66 KO; 65 RNA; CTRP 43–45)",
            ha="center", va="center", fontsize=7.7, fontweight="bold", color=MEL, zorder=4)

    gx, gy, gw_bar, gh_bar = 0.044, 0.276, 0.412, 0.030
    grad = np.linspace(0, 1, 128).reshape(1, -1)
    cmap_st = LinearSegmentedColormap.from_list("mel_grad", [PALETTE["red_1"], MEL, GLI2])
    ax.imshow(grad, extent=[gx, gx + gw_bar, gy, gy + gh_bar], aspect="auto", cmap=cmap_st, zorder=3)
    ax.add_patch(Rectangle((gx, gy), gw_bar, gh_bar, facecolor="none", edgecolor=INK, lw=0.8, zorder=4))
    ax.text(gx + 0.008, gy + gh_bar / 2, r"Resistant: $\it{MITF}$ / Score ≥5", ha="left", va="center",
            fontsize=7.5, fontweight="bold", color=INK, zorder=5)
    ax.text(gx + gw_bar - 0.008, gy + gh_bar / 2, r"Sensitive: $\it{AXL}$ / Score <5", ha="right", va="center",
            fontsize=7.5, fontweight="bold", color="white", zorder=5)
    ax.text(
        0.040, 0.258,
        r"• State-stratified $\it{GPX4}$ dependency ($\it{\rho}$=−0.60), decoupled from" + "\n"
        "  developmental NC/SCP panels (" + r"$\it{\rho}$" + "=−0.06 to +0.14).\n"
        r"• Pigmentation-core & collinear $\it{MITF}$–$\it{AXL}$ state RNA (not" + "\n"
        "  general lysosome or Cys/GSH RNA) share top-#3 GPX4i specificity.",
        ha="left", va="top", fontsize=7.5, color=INK, linespacing=1.30, zorder=4
    )

    # Right basal box: Molecular glioblastoma (WHO 2021 Group 1)
    rbox(0.522, 0.148, 0.456, 0.228, fc="white", ec=GLI, lw=1.45, r=0.012, z=2)
    rbox(0.526, 0.326, 0.448, 0.046, fc=PALETTE["blue_pale"], ec="none", lw=0, r=0.008, z=3)
    ax.text(0.750, 0.349, "Molecular GBM · CNS/Brain #3 (55 KO; 50 RNA; CTRP 35–36)",
            ha="center", va="center", fontsize=7.5, fontweight="bold", color=GLI, zorder=4)

    rbox(0.542, 0.275, 0.416, 0.031, fc=GLI, ec=INK, lw=0.8, r=0.005, z=3)
    ax.text(0.750, 0.2905, r"Broad $\it{GPX4}$ KO (−1.06 vs −0.47; 55 vs 66; $\it{P}$=9.3×$10^{-11}$)",
            ha="center", va="center", fontsize=7.5, fontweight="bold", color="white", zorder=4)
    ax.text(
        0.540, 0.258,
        r"• Restricted to $\it{GPX4}$ among 5 defense genes (no $\it{AIFM2}$ KO <−0.5);" + "\n"
        "  concordant in Group 1+2 (n=69) & broad n=72 sensitivities.\n"
        "• Low-pigmentation-score melanoma shifts toward GBM.\n"
        "• Broad KEGG lysosome tracks pan-drug AUC, not " + r"$\it{GPX4}$ KO.",
        ha="left", va="top", fontsize=7.5, color=INK, linespacing=1.30, zorder=4
    )

    rbox(0.022, 0.018, 0.956, 0.104, fc="#F8F8F8", ec=GREY, lw=1.25, ls="--", r=0.010, z=2)
    ax.text(0.50, 0.095, "Observational scope and untested causal boundaries",
            ha="center", va="center", fontsize=7.9, fontweight="bold", color=INK, zorder=3)
    ax.text(
        0.50, 0.048,
        r"Acquired persister $\it{GPX4}$ lethality, direct melanin or lysosomal-cysteine perturbation, causal mediation," + "\n"
        r"normal CNS toxicity, and $\it{in\ vivo}$ FSP1 ($\it{AIFM2}$) compensation remain untested in these public cohorts.",
        ha="center", va="center", fontsize=7.5, linespacing=1.32, color=PALETTE["dark_grey"], zorder=3
    )

    save_fig(fig, "Fig7", "Fig7_Lineage_Adaptation_Model", True, [])


# ==============================================================================
# SUPP FIG. 1 (Panel c updated to WHO 2021 Group 1 Molecular GBM n=35)
# ==============================================================================
def build_supp1():
    pan = pd.read_csv(DEP_VER / "pan_cancer_Oncotree_rank_recalculation.csv").sort_values("rank").reset_index(drop=True)
    ct = pd.read_csv(OLD / "CTRP_corrected_model_join.csv")
    ct = ct[(ct.lineage_group == "Melanoma") | ((ct.lineage_group == "Glioma") & ct["ModelID"].isin(G1_IDS))].copy()

    fig = plt.figure(figsize=(PHYS_W, 7.65))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.25, 1.0], left=0.28, right=0.97, bottom=0.075, top=0.94, wspace=0.40, hspace=0.40)

    ax = fig.add_subplot(gs[:, 0])
    for yi, (_, r) in enumerate(pan.iterrows()):
        is_cns = r.OncotreeLineage == "CNS/Brain"
        is_skin = r.OncotreeLineage == "Skin"
        col = GLI if is_cns else (MEL if is_skin else NEUT)
        htc = "" if is_cns else ("///" if is_skin else "")
        ax.barh(yi, r["median"], height=0.68, color=col, edgecolor=INK if (is_cns or is_skin) else GREY,
                linewidth=0.95 if (is_cns or is_skin) else 0.55, hatch=htc, zorder=3)
    ax.axvline(-1.0, color=GREY, ls="--", lw=1.0, zorder=1)
    ax.axvline(0.0, color=INK, lw=1.2, zorder=2)
    ax.set(
        yticks=range(len(pan)),
        yticklabels=[f"{r.OncotreeLineage} ({int(r['count'])})" for _, r in pan.iterrows()],
        xlabel=r"Median $\it{GPX4}$ Chronos", xlim=(-1.32, 0.02), xticks=[-1.2, -0.9, -0.6, -0.3, 0.0]
    )
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, labelsize=7.6)
    panel(ax, "a", "Pan-cancer context (n=1,164)", xoff=-0.62, yoff=1.02)

    strata = []
    for j, (lin, let, title_lbl) in enumerate([("Melanoma", "b", "Melanoma"), ("Glioma", "c", "Molecular GBM")]):
        ax = fig.add_subplot(gs[j, 1])
        labs = []
        for i, status in enumerate(["V600E", "Other BRAF", "No BRAF call", "Unknown"]):
            z = ct[(ct.lineage_group == lin) & (ct.BRAF_status == status)].dropna(subset=["ML210"])
            labs.append(f"{['V600E', 'Other', 'No-call', 'Unk.'][i]}\n({len(z)})")
            if len(z):
                points_and_iqr(ax, z.ML210, i, MEL if lin == "Melanoma" else GLI,
                               marker="o" if lin == "Melanoma" else "s", open_face=(status != "V600E"), seed=i + 25, size=20)
            else:
                ax.text(i, 9.5, "No models", rotation=90, ha="center", va="center", fontsize=7.6, color=GREY)
            strata.append(z[["ModelID", "cell_line_name", "lineage_group", "BRAF_status", "ML210"]].assign(
                cohort_label="Melanoma" if lin == "Melanoma" else "Molecular_GBM_Group1"
            ))
        ax.set(xticks=range(4), xticklabels=labs, ylabel="ML210 AUC", ylim=(1.0, 18.5), xlim=(-0.55, 3.55))
        ax.tick_params(axis="x", labelsize=7.6)
        panel(ax, let, f"{title_lbl} ML210 (" + r"$\it{BRAF}$" + ")", xoff=-0.26, yoff=1.04)

    srcs = [
        save_csv(pan, "SuppFig1a_pan_cancer_rank.csv"),
        save_csv(pd.concat(strata, ignore_index=True), "SuppFig1bc_ML210_allele.csv"),
    ]
    save_fig(fig, "SuppFig1", "SuppFig1_PanCancer_and_Allele_Strata", False, srcs)


# ==============================================================================
# SUPP FIG. 4 (Panel b1 updated to WHO 2021 Group 1 Molecular GBM n=50)
# ==============================================================================
def build_supp4():
    p15 = pd.read_csv(MECH / "15_melanoma_persister_stage_summary.csv")
    sc_means = pd.read_csv(AUDIT / "annotation/scRNA_group_means_recomputed.csv")
    s4b_g1 = pd.read_csv(AN_V8 / "08_SuppFig4b_DepMap_medians_recomputed.csv").query("cohort == 'Group1_MolecularGBM'").set_index("feature")

    fig = plt.figure(figsize=(PHYS_W, 4.15))
    gs = fig.add_gridspec(1, 2, width_ratios=[0.95, 1.18], left=0.095, right=0.975, bottom=0.145, top=0.775, wspace=0.35)

    # Panel a
    ax = fig.add_subplot(gs[0, 0])
    stages = ["Parental", "BRAFi2D", "DTP", "DTPP", "SDR"]
    sx = np.arange(len(stages))
    trajs = [
        ("Melanin_Enzymes3", "Mel. enz. (3)", MEL, "-", "o"),
        ("Melanin_Core5", "Pigment. core (5)", PALETTE["red_2"], "--", "s"),
        ("MITF_Single", r"$\it{MITF}$ (1)", GLI, "-", "^"),
        ("Lysosome_Core4", "Lyso. core (4)", GRN, "-", "D"),
        ("AIFM2_Single", r"$\it{AIFM2}$ (1)", VIO, ":", "v"),
        ("AXL_Program_Orig10", r"$\it{AXL}$ prog.", GREY, "-.", "P"),
    ]
    s4a_rows = []
    for pname, lab, col, ls, mk in trajs:
        sub = p15[p15["panel"] == pname].set_index("condition")
        ys = [0.0] + [sub.loc[st, "delta_mean"] for st in stages[1:]]
        ax.plot(sx[:4], ys[:4], color=col, ls=ls, marker=mk, ms=4.8,
                markeredgecolor=INK, markeredgewidth=0.5, lw=1.6, label=lab, zorder=3)
        ax.plot(sx[3:], ys[3:], color=col, ls=":", lw=1.1, alpha=0.75, zorder=2)
        ax.scatter([sx[4]], [ys[4]], color=col, marker=mk, s=26, edgecolors=INK, linewidths=0.6, zorder=4)
        for st, val in zip(stages, ys):
            s4a_rows.append({
                "panel": "Pigmentation_Core5" if pname == "Melanin_Core5" else pname,
                "stage": st, "n_models": 2 if st == "SDR" else 6, "available_model_mean_delta": val
            })
    ax.axvline(3.5, color=NEUT, ls="--", lw=1.2, zorder=0)
    ax.axhline(0, color=INK, lw=1.0, ls="--", zorder=0)
    ax.set_xticks(sx)
    ax.set_xticklabels(["Par.\n(6)", "48h\n(6)", "DTP\n(6)", "DTPP\n(6)", "SDR\n(2)"], fontsize=7.6)
    ax.set_ylim(-4.2, 2.75)
    ax.set_yticks([-3, -2, -1, 0, 1, 2])
    ax.set_ylabel(r"Avail.-model mean $\Delta\ \log_2(\mathrm{FPKM}+1)$")
    ax.legend(loc="lower left", fontsize=7.5, ncol=2, columnspacing=0.55, handlelength=1.45, handletextpad=0.30)
    ax.text(0.03, 0.96, r"48h/DTP: $\Delta\it{MITF}$ < $\Delta$Mel. enz. (6/6)" + "\n" + r"nom. $\it{P}$=.031 (BH48 $\it{q}$=.115)",
            transform=ax.transAxes, fontsize=7.5, va="top", color=INK)
    ax.set_title("Melanoma bulk stage means", loc="left", pad=8, fontweight="bold", fontsize=9.0, color=INK)
    fig.text(0.018, 0.915, "a", fontweight="bold", fontsize=12.5, va="bottom", ha="left", color=INK)

    # Panel b
    sub_gs = gs[0, 1].subgridspec(1, 3, width_ratios=[0.98, 0.95, 1.56], wspace=0.52)
    ax_b1 = fig.add_subplot(sub_gs[0, 0])
    ax_b2 = fig.add_subplot(sub_gs[0, 1])
    ax_b3 = fig.add_subplot(sub_gs[0, 2])

    ti_m = sc_means[(sc_means.study == "Tirosh_Melanoma") & (sc_means.group == "MITF-high")].iloc[0]
    ti_a = sc_means[(sc_means.study == "Tirosh_Melanoma") & (sc_means.group == "AXL-high")].iloc[0]
    rb_o = sc_means[(sc_means.study == "Rambow_PDX") & (sc_means.group == "remainder")].iloc[0]
    rb_n = sc_means[(sc_means.study == "Rambow_PDX") & (sc_means.group == "NGFR_logexpr_gt1")].iloc[0]
    rb_h = sc_means[(sc_means.study == "Rambow_PDX") & (sc_means.group == "enzyme_score_gt3")].iloc[0]

    wb = 0.27
    s4b_rows = []
    x1 = np.arange(2)
    d_mel = [float(s4b_g1.loc["Pigmentation_Core5", "med_mel"]), float(s4b_g1.loc["Pigmentation_Core5", "med_gli"])]
    d_lys = [float(s4b_g1.loc["Lysosome_Core4", "med_mel"]), float(s4b_g1.loc["Lysosome_Core4", "med_gli"])]
    d_ctn = [float(s4b_g1.loc["CTNS_Single", "med_mel"]), float(s4b_g1.loc["CTNS_Single", "med_gli"])]
    ax_b1.bar(x1 - wb, d_mel, width=wb, color=MEL, edgecolor=INK, lw=0.8, label="Pigment*")
    ax_b1.bar(x1, d_lys, width=wb, color=GLI, edgecolor=INK, lw=0.8, hatch="///", label="Lyso. (4)")
    ax_b1.bar(x1 + wb, d_ctn, width=wb, color=GRN, edgecolor=INK, lw=0.8, hatch="\\\\\\", label=r"$\it{CTNS}$")
    ax_b1.set(xticks=x1, xticklabels=["Mel\n(65)", "GBM\n(50)"], ylim=(0, 8.6), yticks=[0, 2, 4, 6, 8],
              ylabel=r"$\log_2(\mathrm{TPM}+1)$ med.")
    ax_b1.set_title("DepMap\n(Pigment. 5)", fontsize=7.7, fontweight="bold", pad=3)
    for grp, mv, lv, cv in zip(["Melanoma_n65", "Molecular_GBM_n50"], d_mel, d_lys, d_ctn):
        s4b_rows.append({"dataset": "DepMap_24Q4", "group": grp, "pigment_panel": "Pigmentation_Core5",
                         "scale": "log2(TPM+1)_median", "pigment_val": mv, "Lysosome_Core4": lv, "CTNS": cv})

    x2 = np.arange(2)
    t_mel = [float(ti_m.Melanin_Enzymes3), float(ti_a.Melanin_Enzymes3)]
    t_lys = [float(ti_m.Lysosome_Core4), float(ti_a.Lysosome_Core4)]
    t_ctn = [float(ti_m.CTNS_Single), float(ti_a.CTNS_Single)]
    ax_b2.bar(x2 - wb, t_mel, width=wb, color=MEL, edgecolor=INK, lw=0.8)
    ax_b2.bar(x2, t_lys, width=wb, color=GLI, edgecolor=INK, lw=0.8, hatch="///")
    ax_b2.bar(x2 + wb, t_ctn, width=wb, color=GRN, edgecolor=INK, lw=0.8, hatch="\\\\\\")
    ax_b2.set(xticks=x2, xticklabels=[r"$\it{MITF}$+" + "\n(419)", r"$\it{AXL}$+" + "\n(419)"], ylim=(0, 6.8), yticks=[0, 2, 4, 6],
              ylabel=r"$\log_2(\mathrm{TPM}/10+1)$")
    ax_b2.set_title("Tirosh (15 tum.)\n(Enz3)", fontsize=7.7, fontweight="bold", pad=3)
    for grp, mv, lv, cv in zip(["MITF_high_tertile_419", "AXL_high_tertile_419"], t_mel, t_lys, t_ctn):
        s4b_rows.append({"dataset": "Tirosh_GSE72056_15tumors", "group": grp, "pigment_panel": "Melanin_Enzymes3",
                         "scale": "log2(TPM/10+1)_mean", "pigment_val": mv, "Lysosome_Core4": lv, "CTNS": cv})

    x3 = np.arange(3)
    r_mel = [float(rb_h.Melanin_Enzymes3), float(rb_o.Melanin_Enzymes3), float(rb_n.Melanin_Enzymes3)]
    r_lys = [float(rb_h.Lysosome_Core4), float(rb_o.Lysosome_Core4), float(rb_n.Lysosome_Core4)]
    r_ctn = [float(rb_h.CTNS_Single), float(rb_o.CTNS_Single), float(rb_n.CTNS_Single)]
    ax_b3.bar(x3 - wb, r_mel, width=wb, color=MEL, edgecolor=INK, lw=0.8)
    ax_b3.bar(x3, r_lys, width=wb, color=GLI, edgecolor=INK, lw=0.8, hatch="///")
    ax_b3.bar(x3 + wb, r_ctn, width=wb, color=GRN, edgecolor=INK, lw=0.8, hatch="\\\\\\")
    ax_b3.set(xticks=x3, xticklabels=["Enz>3†\n(7)", "Rest\n(160)", r"$\it{NGFR}$+" + "\n(32)"], ylim=(0, 4.2), yticks=[0, 1, 2, 3, 4],
              ylabel="ln(1+norm) mean")
    ax_b3.set_title("Rambow T28\n(Enz3, 1 PDX)", fontsize=7.7, fontweight="bold", pad=3)
    for grp, mv, lv, cv in zip(["enzyme_score_gt3_n7", "remainder_n160", "NGFR_logexpr_gt1_n32"], r_mel, r_lys, r_ctn):
        s4b_rows.append({"dataset": "Rambow_GSE116237_MEL006_T28", "group": grp, "pigment_panel": "Melanin_Enzymes3",
                         "scale": "ln(1+norm_counts)_mean", "pigment_val": mv, "Lysosome_Core4": lv, "CTNS": cv})

    ax_b1.legend(loc="lower left", bbox_to_anchor=(0.05, 1.20), ncol=3, fontsize=7.6, columnspacing=0.95, handletextpad=0.35)
    fig.text(0.495, 0.915, "b", fontweight="bold", fontsize=12.5, va="bottom", ha="left", color=INK)

    srcs = [
        save_csv(pd.DataFrame(s4a_rows), "SuppFig4a_persister_kinetics.csv"),
        save_csv(pd.DataFrame(s4b_rows), "SuppFig4b_separated_study_scales.csv"),
    ]
    save_fig(fig, "SuppFig4", "SuppFig4_Persister_Kinetics_and_ScRNA_Scales", False, srcs)


# ==============================================================================
# SUPP FIG. 5 (Panels a-d updated to WHO 2021 Group 1 Molecular GBM)
# ==============================================================================
def build_supp5():
    att_df = pd.read_csv(AN_V8 / "06_SuppFig5a_attenuation_recomputed.csv").query("cohort == 'Group1_MolecularGBM'")
    s5b_df = pd.read_csv(AN_V8 / "07_SuppFig5b_five_defense_genes_recomputed.csv").query("cohort == 'Group1_MolecularGBM'").set_index("gene")
    s5c_gli = pd.read_csv(AN_V8 / "09_SuppFig5c_glioma_correlations_recomputed.csv").query("scale == 'pan_Z' and cohort == 'Group1_MolecularGBM'")
    scale_cor = pd.read_csv(AUDIT / "dependency/recomputed_scale_specific_correlations.csv")
    models = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
    mz_z = pd.read_csv(MECH / "master_depmap_scores_panZ.csv", index_col=0)
    ctrp_uni = pd.read_csv(MECH / "24_full_CTRP_univariate_Melanoma_and_Glioma.csv")
    g440 = pd.read_csv(AN_V8 / "11_SuppFig5d_KEGG80_panZ_all_drugs_Group1_MolecularGBM.csv")
    m475_mel = pd.read_csv(AN_V3 / "melanoma_CTRPv2_Mel5_panZ_all_drugs_n20.csv")
    m475_am_raw = pd.read_csv(AN_V5 / "melanoma_CTRPv2_AXL_minus_MITF_panZ_all_entries_n20.csv")

    m475_ma = m475_am_raw.copy()
    m475_ma["rho"] = -m475_ma["rho"]
    m475_ma["partial_rho_adj_globalAUC"] = -m475_ma["partial_rho_adj_globalAUC"]
    m475_ma["rank_pos"] = m475_ma["rank_in_expected_tail"]

    genes_c = ["GPX4", "AIFM2", "SLC7A11", "GCH1", "DHODH"]
    cr_raw = pd.read_csv(
        DEP24 / "CRISPRGeneEffect.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in genes_c,
        index_col=0,
    )
    cr_raw.columns = [c.split(" (")[0] for c in cr_raw.columns]
    cr_df = models[(models["lineage_group"] == "Melanoma") | ((models["lineage_group"] == "Glioma") & models.index.isin(G1_IDS))][["lineage_group"]].join(cr_raw, how="left")

    fig = plt.figure(figsize=(PHYS_W, 8.05))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.04, 1.08], width_ratios=[1.04, 1.06],
                          left=0.155, right=0.980, bottom=0.075, top=0.935, wspace=0.38, hspace=0.46)

    # Panel a: Descriptive GBM-coefficient attenuation (Group 1)
    sub_gs = gs[0, 0].subgridspec(1, 2, wspace=0.14)
    ax_a1 = fig.add_subplot(sub_gs[0, 0])
    ax_a2 = fig.add_subplot(sub_gs[0, 1], sharey=ax_a1)

    cov_order = [
        ("Unadjusted", "Unadjusted"),
        ("Pigmentation_Core5", "+Pigment. core (5)"),
        ("Melanin_Enzymes3", "+Mel. enz. (3)"),
        ("MITF_Single", r"+$\it{MITF}$ (1)"),
        ("FSP1_AIFM2_Single", r"+$\it{AIFM2}$ (1)"),
        ("Lysosome_Core4", "+Lyso. core (4)"),
        ("Lysosome_KEGG_Full", "+Lyso. KEGG (80)"),
        ("Cys_GSH_Core", "+Cys/GSH (6)"),
    ]
    yd = np.arange(len(cov_order))

    sub_cr = att_df[(att_df.endpoint == "GPX4_Chronos") & (att_df.subset == "all_lib_adj")].set_index("adjustment")
    for i, (key, _) in enumerate(cov_order):
        r = sub_cr.loc[key]
        is_pig = key in ("Pigmentation_Core5", "Melanin_Enzymes3")
        col = MEL if is_pig else (INK if key == "Unadjusted" else GLI)
        mk = "D" if is_pig else ("s" if key == "Unadjusted" else "o")
        ax_a1.errorbar(r.beta, i, xerr=[[r.beta - r.ci_low], [r.ci_high - r.beta]], fmt=mk,
                       color=col, ecolor=col, elinewidth=1.4, capsize=2.8, capthick=1.1,
                       markersize=4.8, markeredgecolor=INK, markeredgewidth=0.6, zorder=4)
    ax_a1.axvline(0, color=INK, lw=1.1, ls="--", zorder=0)
    ax_a1.axvline(sub_cr.loc["Unadjusted", "beta"], color=NEUT, lw=1.0, ls=":", zorder=0)
    ax_a1.set(yticks=yd, yticklabels=[lbl for _, lbl in cov_order], xlim=(-0.72, 0.16),
              xticks=[-0.6, -0.3, 0.0], ylim=(8.65, -0.55), xlabel=r"$\it{GPX4}$ $\it{\beta}$ (115)")
    ax_a1.spines["left"].set_visible(False)
    ax_a1.tick_params(axis="y", length=0, labelsize=7.5)

    sub_rs = att_df[(att_df.endpoint == "RSL3") & (att_df.subset == "full_CTRP")].set_index("adjustment")
    sub_m6 = att_df[(att_df.endpoint == "ML162") & (att_df.subset == "full_CTRP")].set_index("adjustment")
    for i, (key, _) in enumerate(cov_order):
        for sub_t, off, col, mk, lbl in [(sub_rs, -0.15, GRN, "s", "RSL3 (81)"), (sub_m6, 0.15, TEAL, "^", "ML162 (80)")]:
            r = sub_t.loc[key]
            ax_a2.errorbar(r.beta, i + off, xerr=[[r.beta - r.ci_low], [r.ci_high - r.beta]], fmt=mk,
                           color=col, ecolor=col, elinewidth=1.3, capsize=2.4, capthick=1.0,
                           markersize=4.5, markeredgecolor=INK, markeredgewidth=0.6,
                           label=lbl if i == 0 else None, zorder=4)
    ax_a2.axvline(0, color=INK, lw=1.1, ls="--", zorder=0)
    ax_a2.set(xlim=(-4.0, 2.7), xticks=[-3, 0, 2], xlabel=r"AUC $\it{\beta}$ (95% CI)")
    ax_a2.spines["left"].set_visible(False)
    ax_a2.tick_params(axis="y", left=False, labelleft=False)
    ax_a2.legend(loc="lower right", bbox_to_anchor=(1.0, 0.0), fontsize=7.5, handletextpad=0.25, borderpad=0.15,
                 frameon=True, facecolor="white", edgecolor="none", framealpha=0.95)
    panel(ax_a1, "a", "GBM coefficient attenuation (95% CI)", xoff=-0.92)

    # Panel b: Five tested ferroptosis-defense genes in CRISPR (Molecular GBM n=55 vs Melanoma n=66)
    ax = fig.add_subplot(gs[0, 1])
    g_labs = [r"$\it{GPX4}$", r"$\it{AIFM2}$" + "\n(FSP1)", r"$\it{SLC7A11}$", r"$\it{GCH1}$", r"$\it{DHODH}$"]
    xc = np.arange(len(genes_c))
    s5b_rows = []
    for i, g in enumerate(genes_c):
        pv = float(s5b_df.loc[g, "MW_p"])
        for lin, off, col, mk in [("Glioma", -0.16, GLI, "s"), ("Melanoma", 0.16, MEL, "o")]:
            vals = cr_df.loc[cr_df["lineage_group"] == lin, g].dropna()
            q = np.quantile(vals, [0.25, 0.50, 0.75])
            ax.errorbar(i + off, q[1], yerr=[[q[1] - q[0]], [q[2] - q[1]]], fmt=mk, color=col,
                        ecolor=col, elinewidth=1.6, capsize=3.5, capthick=1.3, markersize=5.6,
                        markeredgecolor=INK, markeredgewidth=0.65, zorder=4)
            s5b_rows.append({"gene": g, "lineage": "Molecular_GBM_Group1" if lin == "Glioma" else "Melanoma",
                             "n": len(vals), "q25": q[0], "median": q[1], "q75": q[2], "MW_p": pv})
        yt = 0.12 if g == "GPX4" else 0.28
        ax.text(i, yt, fmtp_math(pv, "P"), ha="center", va="bottom", fontsize=7.3 if pv < 1e-3 and g != "GPX4" else 7.5, fontweight="bold" if g == "GPX4" else "normal")
    ax.axhline(0, color=NEUT, lw=1.1)
    ax.axhline(-0.5, color=GREY, ls="--", lw=1.1, alpha=0.8)
    ax.text(4.48, -0.54, "−0.5", ha="right", va="top", fontsize=7.5, color=GREY)
    ax.set_xticks(xc)
    ax.set_xticklabels(g_labs, fontsize=7.5)
    ax.set_xlim(-0.68, 4.58)
    ax.set_ylim(-1.62, 0.58)
    ax.set_ylabel("Chronos (median, IQR)")
    ax.legend(handles=[
        Line2D([], [], color=GLI, marker="s", ms=5.5, ls="", markeredgecolor=INK, label="Mol. GBM (55)"),
        Line2D([], [], color=MEL, marker="o", ms=5.5, ls="", markeredgecolor=INK, label="Melanoma (66)"),
    ], loc="lower right", fontsize=7.5)
    panel(ax, "b", "Five tested ferroptosis-defense genes", xoff=-0.22)

    # Panel c: Unadjusted pan-Z AIFM2 & lysosome correlations (GBM n=50 / 36 vs Melanoma n=65 / 44)
    ax = fig.add_subplot(gs[1, 0])
    items_c = [
        (r"$\it{AIFM2}$ (1)", "FSP1_AIFM2_Single"),
        ("Pigment. core (5)", "Pigmentation_Core5"),
        ("Lyso. core (4)", "Lysosome_Core4"),
        (r"$\it{CTNS}$ (1)", "CTNS_Single"),
        ("Lyso. KEGG (80)", "Lysosome_KEGG_Full"),
    ]
    yc = np.arange(len(items_c))
    series_c = [
        ("Glioma", "GPX4_Chronos", GLI, "s", -0.22, r"GBM · $\it{GPX4}$ (50)"),
        ("Glioma", "ML162", GLI2, "^", -0.075, "GBM · ML162 (36)"),
        ("Melanoma", "GPX4_Chronos", MEL, "o", +0.075, r"Mel · $\it{GPX4}$ (65)"),
        ("Melanoma", "ML162", TEAL, "D", +0.22, "Mel · ML162 (44)"),
    ]
    sc_z = scale_cor[scale_cor["scale"] == "pan_Z"]
    s5c_rows = []
    for lin, ep, col, mk, off, lab in series_c:
        xs_c = []
        for lbl, fkey in items_c:
            if lin == "Glioma":
                row = s5c_gli[(s5c_gli["endpoint"] == ep) & (s5c_gli["feature"] == fkey)].iloc[0]
                r, pv, n = float(row["rho"]), float(row["p"]), int(row["n"])
            else:
                fkey_old = "Melanin_Core5" if fkey == "Pigmentation_Core5" else fkey
                hit = sc_z[(sc_z["lineage"] == lin) & (sc_z["endpoint"] == ep) & (sc_z["feature"] == fkey_old)]
                if len(hit):
                    r, pv, n = float(hit.iloc[0]["rho"]), float(hit.iloc[0]["p"]), int(hit.iloc[0]["n"])
                elif ep == "GPX4_Chronos":
                    sub = mz_z[mz_z["lineage_group"] == lin][[fkey_old, "GPX4_Chronos"]].dropna()
                    r, pv = stats.spearmanr(sub[fkey_old], sub["GPX4_Chronos"])
                    n = len(sub)
                else:
                    row = ctrp_uni[(ctrp_uni["lineage"] == lin) & (ctrp_uni["drug"] == ep) & (ctrp_uni["feature"] == fkey_old)].iloc[0]
                    r, pv, n = float(row["rho"]), float(row["p"]), int(row["n"])
            xs_c.append(r)
            s5c_rows.append({
                "scale": "pan_Z", "lineage": "Molecular_GBM_Group1" if lin == "Glioma" else "Melanoma",
                "endpoint": ep, "feature": fkey, "n": n, "rho": r, "p": pv
            })
        ax.scatter(xs_c, yc + off, color=col, marker=mk, s=30, edgecolors=INK, linewidths=0.6, label=lab, zorder=4)
        for y_i, x_i in zip(yc + off, xs_c):
            ax.plot([0, x_i], [y_i, y_i], color=col, lw=1.1, alpha=0.55, zorder=2)
    ax.axvline(0, color=INK, lw=1.1)
    ax.set_yticks(yc)
    ax.set_yticklabels([it[0] for it in items_c], fontsize=7.5)
    ax.set_ylim(6.05, -0.55)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(-0.32, 0.90)
    ax.set_xticks([-0.2, 0.0, 0.2, 0.4, 0.6, 0.8])
    ax.set_xlabel(r"Unadjusted Spearman $\it{\rho}$ (pan-$\it{Z}$)")
    leg5c = ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.0), ncol=2, fontsize=7.5, columnspacing=0.55, handletextpad=0.22,
                      frameon=True, facecolor="white", edgecolor="none", framealpha=0.96)
    leg5c.set_zorder(10)
    panel(ax, "c", r"$\it{AIFM2}$ & GBM lysosome (pan-$\it{Z}$)", xoff=-0.42)

    # Panel d: 3-column CTRPv2 pan-drug specificity (Molecular GBM 440 entries vs Melanoma 475 entries)
    ax = fig.add_subplot(gs[1, 1])
    rng = np.random.default_rng(42)
    ferro_map = {
        "ML162": ("ML162", "D", TEAL),
        "(1S,3R)-Rsl3": ("RSL3", "s", GRN),
        "ML210": ("ML210", "o", MEL),
        "erastin": ("Erastin", "^", VIO),
    }

    s5d_rows = []
    col_specs = [
        (g440, "MolecularGBM_Group1_KEGG80_panZ", GLI),
        (m475_mel, "Melanoma_PigmentationCore5_panZ", MEL),
        (m475_ma, "Melanoma_MITF_minus_AXL_panZ", SVIO),
    ]
    for xi, (df_src, cohort_key, base_col) in enumerate(col_specs):
        nonf = df_src[~df_src["is_ferro_4"]].copy()
        nonf_ns = nonf[nonf["p"] >= 0.05]
        nonf_pos = nonf[(nonf["p"] < 0.05) & (nonf["rho"] > 0)]
        nonf_neg = nonf[(nonf["p"] < 0.05) & (nonf["rho"] < 0)]

        ax.scatter(xi + rng.uniform(-0.22, 0.22, len(nonf_ns)), nonf_ns["rho"], s=6.5, color=NEUT, alpha=0.55, edgecolors="none", zorder=2)
        ax.scatter(xi + rng.uniform(-0.17, 0.17, len(nonf_pos)), nonf_pos["rho"], s=13, color=base_col, alpha=0.45,
                   edgecolors=base_col, linewidths=0.4, zorder=3)
        if len(nonf_neg):
            ax.scatter(xi + rng.uniform(-0.17, 0.17, len(nonf_neg)), nonf_neg["rho"], s=10, color=GREY, alpha=0.45, edgecolors="none", zorder=2)

        q25, med, q75 = np.quantile(df_src["rho"], [0.25, 0.50, 0.75])
        ax.plot([xi - 0.25, xi + 0.25], [med, med], color=INK, lw=2.0, zorder=5)
        ax.plot([xi, xi], [q25, q75], color=INK, lw=1.45, zorder=4)

        ferro_sub = df_src[df_src["is_ferro_4"]].set_index("drug_name")
        x_offs = {"ML162": -0.09, "(1S,3R)-Rsl3": 0.06, "ML210": -0.04, "erastin": 0.10}
        for dkey, (dlbl, mk, dcol) in ferro_map.items():
            rr = ferro_sub.loc[dkey]
            ax.scatter(xi + x_offs[dkey], rr["rho"], s=34, marker=mk, color=dcol,
                       edgecolors=INK, linewidths=0.72, zorder=6, label=dlbl if xi == 0 else None)
            s5d_rows.append({
                "cohort": cohort_key, "n_entries_total": len(df_src), "drug_name": dkey,
                "rank_pos": int(rr["rank_pos"]), "rho_resistance_oriented": float(rr["rho"]),
                "p": float(rr["p"]), "BH_q": float(rr["BH_q"]),
                "partial_rho_adj_globalAUC": float(rr["partial_rho_adj_globalAUC"]),
                "partial_p_adj_globalAUC": float(rr["partial_p_adj_globalAUC"]),
            })

    ax.axhline(0, color=INK, lw=1.05, ls="--", zorder=1)
    ax.text(0.0, 0.92, "Med. +.090\n0/440 " + r"$\it{q}$<.05",
            ha="center", va="top", fontsize=7.5, color=GLI, fontweight="bold", linespacing=1.18)
    ax.text(1.0, 0.92, "Med. −.005\n#1–3 (" + r"$\it{q}$≤.006)",
            ha="center", va="top", fontsize=7.5, color=MEL, fontweight="bold", linespacing=1.18)
    ax.text(2.0, 0.92, "Med. −.012\n#1–3 (" + r"$\it{q}$≤.009)",
            ha="center", va="top", fontsize=7.5, color=SVIO, fontweight="bold", linespacing=1.18)

    ax.set(
        xlim=(-0.54, 2.54), ylim=(-0.78, 0.98), xticks=[0, 1, 2],
        xticklabels=["GBM KEGG\n(440 entries)", "Pigment. core\n(475 entries)", r"Mel. $\it{MITF}-\it{AXL}$" + "\n(475 entries)"],
        yticks=[-0.4, -0.2, 0.0, 0.2, 0.4, 0.6], ylabel=r"CTRPv2 entry Spearman $\it{\rho}$",
    )
    ax.tick_params(axis="x", labelsize=7.5)
    ax.legend(loc="lower center", bbox_to_anchor=(0.50, 0.01), ncol=2, fontsize=7.5,
              columnspacing=0.75, handletextpad=0.28, frameon=True, facecolor="white", edgecolor=NEUT, framealpha=0.95)
    panel(ax, "d", "CTRPv2 pan-drug specificity", xoff=-0.22)

    srcs = [
        save_csv(att_df, "SuppFig5a_glioma_coefficient_attenuation_95CI.csv"),
        save_csv(pd.DataFrame(s5b_rows), "SuppFig5b_CRISPR_5genes.csv"),
        save_csv(pd.DataFrame(s5c_rows), "SuppFig5c_AIFM2_glioma_panZ.csv"),
        save_csv(pd.DataFrame(s5d_rows), "SuppFig5d_CTRPv2_pan_drug_specificity_ferro_summary.csv"),
    ]
    shutil.copy2(AN_V8 / "11_SuppFig5d_KEGG80_panZ_all_drugs_Group1_MolecularGBM.csv", SRC_DIR / "SuppFig5d_MolecularGBM_KEGG80_all_440_CTRPv2_entries.csv")
    shutil.copy2(AN_V3 / "melanoma_CTRPv2_Mel5_panZ_all_drugs_n20.csv", SRC_DIR / "SuppFig5d_Melanoma_PigmentationCore5_all_475_CTRPv2_entries.csv")
    shutil.copy2(AN_V5 / "melanoma_CTRPv2_AXL_minus_MITF_panZ_all_entries_n20.csv", SRC_DIR / "SuppFig5d_Melanoma_AXL_minus_MITF_all_475_CTRPv2_entries.csv")
    srcs.extend([
        "source_data/SuppFig5d_MolecularGBM_KEGG80_all_440_CTRPv2_entries.csv",
        "source_data/SuppFig5d_Melanoma_PigmentationCore5_all_475_CTRPv2_entries.csv",
        "source_data/SuppFig5d_Melanoma_AXL_minus_MITF_all_475_CTRPv2_entries.csv",
    ])
    save_fig(fig, "SuppFig5", "SuppFig5_Attenuation_AIFM2_and_Glioma_CTRP_Specificity", False, srcs)


def main():
    apply_f4p_physical_style()
    print("Building v8 WHO 2021 figures (PNG 600dpi + LZW TIF + SVG + PDF) and S0-S9 supplements...")
    build_supplement_manifests()
    copy_unchanged_treatment_figures()
    build_fig1()
    build_fig5()
    build_fig6()
    build_fig7()
    build_supp1()
    build_supp4()
    build_supp5()

    order = [
        "Fig1", "Fig2", "Fig3", "Fig4", "Fig5", "Fig6", "Fig7",
        "SuppFig1", "SuppFig2", "SuppFig3", "SuppFig4", "SuppFig5", "SuppFig6",
    ]
    by_id = {e["id"]: e for e in MANIFEST}
    ordered = [by_id[k] for k in order]
    (BASE / "manifest.json").write_text(json.dumps(ordered, indent=2), encoding="utf-8")
    print(f"Done! Exported all {len(ordered)} v8 figures (PNG/TIF/SVG/PDF) to {BASE}")


if __name__ == "__main__":
    main()
