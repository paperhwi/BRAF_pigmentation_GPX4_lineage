"""
Step 3 (v9, 2026-12-01):
Generate updated v9 figures (regenerating Fig5, Fig7, SuppFig1 with global LN-464 exclusion
and copying the 10 unchanged figures from v8), bundle synchronized S0-S9 supplements,
and package BRAF_Pigmentation_GPX4_Figures_v9_20261201.zip.
"""
from pathlib import Path
import json
import shutil
import sys
import warnings
import zipfile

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
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageOps

V8 = ROOT / "manuscript_update_20261130"
V9 = ROOT / "manuscript_update_20261201"

BASE = V9 / "figures"
MAIN_DIR = BASE / "main"
SUPP_DIR = BASE / "supplementary"
QA_DIR = BASE / "qa"
SRC_DIR = BASE / "source_data"
SUPP_OUT = V9 / "supplement"

AN_V9 = V9 / "analysis"
OLD = ROOT / "reanalysis_20261110/tables"
DEP_VER = ROOT / "verification_20261118/dependency"

for d in (MAIN_DIR, SUPP_DIR, QA_DIR, SRC_DIR, SUPP_OUT):
    d.mkdir(parents=True, exist_ok=True)

WHO_DF = pd.read_csv(V8 / "WHO2021_78_Glioma_Master_Table.csv").set_index("DepMap_ModelID")
LN464_ID = "ACH-000676"
G1_IDS = set(WHO_DF[WHO_DF["WHO2021_Group"] == "Group 1: Molecular GBM"].index)
G12_IDS = set(WHO_DF[WHO_DF["WHO2021_Group"].isin(["Group 1: Molecular GBM", "Group 2: IDH-wt/H3-wt Unconfirmed"])].index)
PROB8_IDS = set(WHO_DF[WHO_DF["CellLineName"].isin({"U-87 MG", "SF268", "SF-172", "U-118 MG", "SK-MG-1", "LN-319", "LN-443", "GOS-3"})].index)
AM_DB_IDS = {"ACH-000269", "ACH-000863"}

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
    print(f"  [OK] Regenerated {fig_id} -> {target_dir.name}/{basename}.{{png,tif,svg,pdf}}")


def copy_unchanged_v8_figures():
    """Copy the 10 unchanged figures and their source_data from v8."""
    v8_manifest = json.loads((V8 / "figures/manifest.json").read_text(encoding="utf-8"))
    regen_ids = {"Fig5", "Fig7", "SuppFig1"}
    for entry in v8_manifest:
        if entry["id"] in regen_ids:
            continue
        target_dir = MAIN_DIR if entry["section"] == "main" else SUPP_DIR
        bname = entry["basename"]
        for ext in ("png", "tif", "svg", "pdf"):
            shutil.copy2(V8 / "figures" / entry["section"] / f"{bname}.{ext}", target_dir / f"{bname}.{ext}")
        qa_src = V8 / "figures/qa" / f"{bname}_grayscale.png"
        if qa_src.exists():
            shutil.copy2(qa_src, QA_DIR / f"{bname}_grayscale.png")
        for srel in entry["source_data"]:
            shutil.copy2(V8 / "figures" / srel, BASE / srel)
        MANIFEST.append(entry)
    print("  [OK] Copied 10 unchanged figures (Fig1-4, Fig6, SuppFig2-6) from v8")


def build_fig5():
    nc = pd.read_csv(DEP_VER / "basal_actual_NC_SCP_vs_GPX4_additional.csv")
    nc = nc[(nc.lineage == "Melanoma") & (nc.subset == "all")].set_index("signature")
    cor_mel = pd.read_csv(DEP_VER / "basal_state_correlations_recalculation.csv")
    cor_g1 = pd.read_csv(AN_V9 / "04_Fig5c_basal_state_correlations_recomputed.csv").query("cohort == 'Group1_MolecularGBM' and lineage == 'Glioma'")
    models = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
    ex = pd.read_csv(OLD / "official_expression_program_scores.csv", index_col=0)
    plot = ex.join(models[["GPX4"]], how="inner")
    plot = plot[(plot.lineage_group == "Melanoma") & plot.GPX4.notna()].copy()
    co = pd.read_csv(AN_V9 / "10b_selenoprotein_coessentiality_excl_LN464.csv").sort_values("lineage_centered_r", ascending=False).reset_index(drop=True)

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

    # Panel d (n=1,177 excluding LN-464)
    ax = axs[1, 1]
    yco = np.arange(len(co))
    ax.barh(yco, co.lineage_centered_r, height=0.58, color=GLI, edgecolor=INK, linewidth=1.0, hatch="///", alpha=0.92, zorder=3)
    for i, r in co.iterrows():
        ax.text(r.lineage_centered_r + 0.02, i, f"{r.lineage_centered_r:.3f}", va="center", fontsize=7.8, fontweight="bold", color=INK)
    ax.set(yticks=yco, yticklabels=[rf"$\it{{{g}}}$" for g in co.gene],
           xlim=(0, 0.72), xticks=[0.0, 0.2, 0.4, 0.6],
           xlabel=r"Oncotree-centered $\it{r}$ (n=1,177)")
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
        "  concordant in Group 1+2 (n=69) & broad n=71 (excl. LN-464).\n"
        "• Low-pigmentation-score melanoma shifts toward GBM.\n"
        "• Broad KEGG lysosome tracks pan-drug AUC, not " + r"$\it{GPX4}$ KO.",
        ha="left", va="top", fontsize=7.4, color=INK, linespacing=1.30, zorder=4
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


def build_supp1():
    pan = pd.read_csv(AN_V9 / "10a_pancancer_Oncotree_rank_excl_LN464.csv").sort_values("rank").reset_index(drop=True)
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
    panel(ax, "a", "Pan-cancer context (n=1,163)", xoff=-0.62, yoff=1.02)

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


def sync_v9_supplements():
    """Synchronize S0-S9 manifests in manuscript_update_20261201/supplement."""
    for name in (
        "S1_developmental_and_treatment_26_gene_sets.csv",
        "S2_mechanistic_and_basal_gene_sets_complete.csv",
        "S3_Rambow_T28_MRD_operational_threshold_cells.csv",
        "S4_treatment_47_feature_catalog.csv",
        "S6_clinical_12_feature_paired_family.csv",
        "literal_pigment_deletion_and_AIFM2_CV.csv",
    ):
        shutil.copy2(V8 / "supplement" / name, SUPP_OUT / name)

    assert (SUPP_OUT / "S8_Reproducibility_Models_GEO_and_CTRPv2_Workbook.xlsx").exists()
    assert (SUPP_OUT / "S9_WHO2021_Glioma_Classification_and_Lineage_Reanalysis.xlsx").exists()

    # S5: Primary Group 1 Molecular GBM (n=50) + Melanoma (n=65)
    f5_all = pd.read_csv(AN_V9 / "04_Fig5c_basal_state_correlations_recomputed.csv")
    s5_g1 = f5_all[f5_all["cohort"] == "Group1_MolecularGBM"].copy()
    s5_g1["excludes_rho_below_minus_0_3"] = s5_g1["CI_high"] < -0.3
    s5_g1["excludes_rho_above_plus_0_3"] = s5_g1["CI_low"] > 0.3
    cols_s5 = ["cohort", "lineage", "feature", "n", "n_donors", "rho", "p", "CI_low", "CI_high",
               "excludes_rho_below_minus_0_3", "excludes_rho_above_plus_0_3", "BH_q_10_tests"]
    s5_g1[cols_s5].to_csv(SUPP_OUT / "S5_basal_10_test_state_defense_family.csv", index=False)

    # cross_lineage_attenuation_with_95CI.csv (v9 cohorts only, zero LN-464)
    cl = pd.read_csv(AN_V9 / "06_SuppFig5a_attenuation_recomputed.csv")
    cl_keep = cl[cl["cohort"].isin([
        "Group1_MolecularGBM", "Group12_IDHwt_H3wt", "Sens_BroadGlioma_Excl_LN464_n71",
        "Sens_Group1_CleanNoProblematic", "Sens_Group1_Excl_AM38_DBTRG",
    ])].copy()
    cl_keep.to_csv(SUPP_OUT / "cross_lineage_attenuation_with_95CI.csv", index=False)

    # S7: Rename Sensitivity_Original_Diffuse_Glioma_44 -> Sensitivity_Broad_Diffuse_Glioma_Excl_LN464_44
    s7 = pd.read_csv(V8 / "supplement/S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv")
    s7["cohort"] = s7["cohort"].replace({
        "Sensitivity_Original_Diffuse_Glioma_44": "Sensitivity_Broad_Diffuse_Glioma_Excl_LN464_44"
    })
    s7.to_csv(SUPP_OUT / "S7_CTRPv2_pan_drug_specificity_glioma_and_melanoma.csv", index=False)

    # S0 Master Reproducibility Manifest JSON
    s0 = json.loads((V8 / "supplement/S0_Master_Reproducibility_Manifest.json").read_text(encoding="utf-8"))
    with open(AN_V9 / "10_pancancer_excl_LN464_summary.json", "r", encoding="utf-8") as f:
        pan_sum = json.load(f)

    broad_cr_71 = sorted(x for x in s0.get("DepMap_24Q4_CRISPR_Glioma_n72", []) if x != LN464_ID)
    broad_rna_63 = sorted(x for x in s0.get("DepMap_24Q4_RNA_CRISPR_Glioma_n64", []) if x != LN464_ID)
    assert len(broad_cr_71) == 71 and len(broad_rna_63) == 63

    s0.pop("DepMap_24Q4_CRISPR_Glioma_n72", None)
    s0.pop("DepMap_24Q4_RNA_CRISPR_Glioma_n64", None)
    s0["DepMap_24Q4_CRISPR_Glioma_Group1_MolecularGBM_n55"] = sorted(set(broad_cr_71) & G1_IDS)
    s0["DepMap_24Q4_RNA_CRISPR_Glioma_Group1_MolecularGBM_n50"] = sorted(set(broad_rna_63) & G1_IDS)
    s0["DepMap_24Q4_CRISPR_Glioma_Group12_IDHwt_H3wt_n69"] = sorted(set(broad_cr_71) & G12_IDS)
    s0["DepMap_24Q4_RNA_CRISPR_Glioma_Group12_IDHwt_H3wt_n61"] = sorted(set(broad_rna_63) & G12_IDS)
    s0["DepMap_24Q4_CRISPR_Glioma_BroadExclLN464_n71"] = broad_cr_71
    s0["DepMap_24Q4_RNA_CRISPR_Glioma_BroadExclLN464_n63"] = broad_rna_63

    s0["WHO2021_CNS5_Glioma_Classification_Summary"] = {
        "Version": "v9 (2026-12-01) - Global LN-464 Exclusion",
        "Total_Catalogued_Glioma_Records_Audited": 78,
        "Global_Permanent_Exclusion": "ACH-000676 (LN-464 = Cellosaurus-confirmed ACN melanoma cross-contaminant) excluded from EVERY analysis",
        "Group1_Primary_Molecular_GBM": {
            "Union_n": 60,
            "CRISPR_n": len(set(broad_cr_71) & G1_IDS),
            "RNA_CRISPR_n": len(set(broad_rna_63) & G1_IDS),
            "ModelIDs_CRISPR": sorted(set(broad_cr_71) & G1_IDS),
        },
        "Group12_Secondary_IDHwt_H3wt": {
            "Union_n": 74,
            "CRISPR_n": len(set(broad_cr_71) & G12_IDS),
            "RNA_CRISPR_n": len(set(broad_rna_63) & G12_IDS),
            "ModelIDs_CRISPR": sorted(set(broad_cr_71) & G12_IDS),
        },
        "Legacy_Broad_Excl_LN464_Sensitivity": {
            "Union_n": 77,
            "CRISPR_n": 71,
            "RNA_CRISPR_n": 63,
            "CTRPv2_unique_n": 44,
        },
        "Cellosaurus_Clean_Sensitivity_Excl_8_IntraGlioma_Problematic": {
            "Excluded_8_Lines": ["U-87 MG", "SF268", "SF-172", "U-118 MG", "SK-MG-1", "LN-319", "LN-443", "GOS-3"],
            "Group1_Clean_CRISPR_n": len((set(broad_cr_71) & G1_IDS) - PROB8_IDS),
            "Group12_Clean_CRISPR_n": len((set(broad_cr_71) & G12_IDS) - PROB8_IDS),
            "Broad71_Clean_CRISPR_n": len(set(broad_cr_71) - PROB8_IDS),
        },
        "PXA_Overlap_Sensitivity_Excl_AM38_DBTRG": {
            "Excluded_Lines": ["AM-38 (ACH-000269)", "DBTRG-05MG (ACH-000863)", "optional NMC-G1 in Group 1+2"],
            "Group1_Excl_AM38_DBTRG_CRISPR_n": len((set(broad_cr_71) & G1_IDS) - AM_DB_IDS),
            "Group12_Excl_AM38_DBTRG_CRISPR_n": len((set(broad_cr_71) & G12_IDS) - AM_DB_IDS),
            "Group12_Excl_AM38_DBTRG_NMCG1_CRISPR_n": 66,
        },
        "PanCancer_Excl_LN464_Summary": pan_sum,
    }
    s0["Supplement_files_S0_to_S9"] = sorted(p.name for p in SUPP_OUT.glob("S[0-9]_*"))
    (SUPP_OUT / "S0_Master_Reproducibility_Manifest.json").write_text(json.dumps(s0, indent=2), encoding="utf-8")
    print(f"  [OK] Synchronized v9 S0-S9 manifests in {SUPP_OUT}")


def package_figures_zip():
    zip_path = ROOT / "BRAF_Pigmentation_GPX4_Figures_v9_20261201.zip"
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in sorted(BASE.rglob("*")):
            if p.is_file() and "qa" not in p.parts:
                zf.write(p, p.relative_to(BASE).as_posix())
    print(f"  [OK] Packaged {zip_path.name} ({zip_path.stat().st_size / (1024 * 1024):.1f} MB)")


def main():
    apply_f4p_physical_style()
    print("Building v9 figures (regenerating Fig5, Fig7, SuppFig1; copying 10 unchanged) + S0-S9 + zip...")
    sync_v9_supplements()
    copy_unchanged_v8_figures()
    build_fig5()
    build_fig7()
    build_supp1()

    order = [
        "Fig1", "Fig2", "Fig3", "Fig4", "Fig5", "Fig6", "Fig7",
        "SuppFig1", "SuppFig2", "SuppFig3", "SuppFig4", "SuppFig5", "SuppFig6",
    ]
    by_id = {e["id"]: e for e in MANIFEST}
    ordered = [by_id[k] for k in order]
    (BASE / "manifest.json").write_text(json.dumps(ordered, indent=2), encoding="utf-8")
    package_figures_zip()
    print(f"Done! Exported all {len(ordered)} v9 figures to {BASE}")


if __name__ == "__main__":
    main()
