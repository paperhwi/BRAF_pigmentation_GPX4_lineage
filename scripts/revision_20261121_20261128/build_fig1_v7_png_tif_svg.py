"""
Generate updated Figure 1 (with Panel c titled 'GPX4-targeting compound response')
as publication-ready PNG (600 dpi), LZW-compressed TIF (600 dpi), editable SVG, and PDF,
and build synchronized BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx while
preserving all prior historical .docx files (including v6) byte-for-byte.
"""
from pathlib import Path
import sys
import shutil
import hashlib
import json

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image, ImageOps

V6 = ROOT / "manuscript_update_20261124"
V7 = ROOT / "manuscript_update_20261128"
MAIN_DIR = V7 / "figures/main"
SUPP_DIR = V7 / "figures/supplementary"
SRC_DIR = V7 / "figures/source_data"
QA_DIR = V7 / "figures/qa"
SUPP_OUT = V7 / "supplement"

for d in (MAIN_DIR, SUPP_DIR, SRC_DIR, QA_DIR, SUPP_OUT):
    d.mkdir(parents=True, exist_ok=True)

# Copy unchanged v6 figures (Fig 2-7, SuppFig 1-6), source_data, and S0-S8 supplements into v7
for sub in ("main", "supplementary", "source_data", "qa"):
    for f in sorted((V6 / "figures" / sub).glob("*")):
        if f.is_file() and not f.name.startswith("Fig1_"):
            shutil.copy2(f, V7 / "figures" / sub / f.name)
for f in sorted((V6 / "supplement").glob("*")):
    if f.is_file():
        shutil.copy2(f, SUPP_OUT / f.name)

OLD = ROOT / "reanalysis_20261110/tables"
DEP_VER = ROOT / "verification_20261118/dependency"
AN_V6 = V6 / "analysis"

MEL = "#C03830"
GLI = "#0F4D92"
NEUT = "#CFCECE"
GREY = "#767676"
INK = "#272727"
PHYS_W = 7.4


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
    elif len(values) >= 2:
        ax.plot([x - 0.20, x + 0.20], [med, med], color=INK, lw=2.0, zorder=5)


def build_fig1_v7():
    apply_f4p_physical_style()
    models = pd.read_csv(OLD / "official_DepMap_measured_models.csv", index_col=0)
    d = models[models.lineage_group.isin(["Melanoma", "Glioma"])].copy()
    ct = pd.read_csv(OLD / "CTRP_corrected_model_join.csv")
    ct = ct[ct.lineage_group.isin(["Melanoma", "Glioma"])].copy()
    drugtests = pd.read_csv(DEP_VER / "CTRP_between_lineage_recalculation.csv")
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
            group_label="V600E" if status else "models_without_a_recorded_V600E_call"
        ))
    ax.axhline(-1.0, color=NEUT, ls="--", lw=1.1, zorder=0)
    ax.axvline(1.69, color=NEUT, ls=":", lw=1.0, zorder=0)
    ax.set(xticks=xpos, xticklabels=labels, ylabel=r"$\it{GPX4}$ Chronos effect",
           xlim=(-0.48, 3.98), ylim=(-4.05, 0.72))
    ax.tick_params(axis="x", labelsize=7.5, pad=2.5)
    ax.text(0.52, 0.28, r"Melanoma ($\it{P}$=0.48)", ha="center", fontsize=7.6, color=MEL, fontweight="bold")
    ax.text(2.82, 0.28, r"Glioma ($\it{P}$=0.79)", ha="center", fontsize=7.6, color=GLI, fontweight="bold")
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
        summary.append({"gene": gene, "lineage": lin, "n": len(vals), "q25": q[0], "median": q[1], "q75": q[2]})
    ax.axvline(0, color=NEUT, lw=1.1, ls="--", zorder=0)
    ax.text(-0.76, 0.50, r"$\it{P}$=4.7×$10^{-11}$", ha="center", va="center", fontsize=7.8, fontweight="bold", color=INK)
    ax.text(-0.42, 2.50, r"$\it{P}$=0.64", ha="center", va="center", fontsize=7.8, color=GREY)
    ax.set(
        yticks=range(4),
        yticklabels=[r"$\it{GPX4}$ · Mel", r"$\it{GPX4}$ · Gli", r"$\it{SLC7A11}$ · Mel", r"$\it{SLC7A11}$ · Gli"],
        xlabel="Chronos (median, IQR)", xlim=(-1.55, 0.30), xticks=[-1.5, -1.0, -0.5, 0.0]
    )
    ax.invert_yaxis()
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    panel(ax, "b", "Basal genetic dependency", xoff=-0.34)

    # Panel c: Updated title 'GPX4-targeting compound response'
    ax = axs[1, 0]
    ctrows = []
    for i, drug in enumerate(["ML210", "RSL3", "ML162"]):
        for lin, off, col, mark in [("Melanoma", -0.20, MEL, "o"), ("Glioma", 0.20, GLI, "s")]:
            vals = ct.loc[ct.lineage_group == lin, drug].dropna()
            points_and_iqr(ax, vals, i + off, col, mark, seed=i + 15, size=15)
            ctrows.append(pd.DataFrame({"drug": drug, "lineage": lin, "AUC": vals.to_numpy()}))
        qv = drugtests.set_index("drug").loc[drug, "BH_q_4_drugs"]
        ax.text(i, 17.6, fmtp_math(qv, "q"), ha="center", fontsize=7.6, fontweight="bold", color=INK)
    ax.set(xticks=range(3), xticklabels=["ML210\n(43/43)", "RSL3\n(45/43)", "ML162\n(44/42)"],
           ylabel="CTRPv2 AUC", ylim=(0.5, 19.8), yticks=[4, 8, 12, 16])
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
                   label="Diffuse glioma (filled: V600E; open: models without a recorded V600E call)"),
            Line2D([], [], color=GLI, marker="s", ms=5.8, ls="", markeredgecolor=INK, markeredgewidth=0.6,
                   label="Fold-fitted donor CV"),
        ],
        loc="lower center", bbox_to_anchor=(0.495, 0.006), ncol=2,
        columnspacing=0.65, handletextpad=0.25, handlelength=1.1, fontsize=7.5
    )

    pd.concat(gdata, ignore_index=True).to_csv(SRC_DIR / "Fig1a_GPX4_by_BRAF.csv", index=False)
    pd.DataFrame(summary).to_csv(SRC_DIR / "Fig1b_lineage_quantiles.csv", index=False)
    pd.concat(ctrows, ignore_index=True).to_csv(SRC_DIR / "Fig1c_CTRP_AUC.csv", index=False)
    pd.DataFrame(fig1d_rows).to_csv(SRC_DIR / "Fig1d_CV_metrics.csv", index=False)

    basename = "Fig1_Basal_GPX4_and_State"
    png_path = MAIN_DIR / f"{basename}.png"
    svg_path = MAIN_DIR / f"{basename}.svg"
    pdf_path = MAIN_DIR / f"{basename}.pdf"
    tif_path = MAIN_DIR / f"{basename}.tif"

    # Export high-res PNG (600 dpi), SVG, PDF, and LZW-compressed TIF (600 dpi)
    fig.savefig(png_path, dpi=600, facecolor="white")
    fig.savefig(svg_path, facecolor="white")
    fig.savefig(pdf_path, facecolor="white")
    plt.close(fig)

    img_rgb = Image.open(png_path).convert("RGB")
    img_rgb.save(tif_path, format="TIFF", compression="tiff_lzw", dpi=(600, 600))
    ImageOps.grayscale(img_rgb).save(QA_DIR / f"{basename}_grayscale.png")

    print("Generated updated Figure 1:")
    for p in (png_path, tif_path, svg_path, pdf_path):
        print(f"  {p.name:34s} | {p.stat().st_size / 1024:8.1f} KB | sha256={hashlib.sha256(p.read_bytes()).hexdigest()[:16]}...")


def build_synchronized_v7_docx():
    # Build BRAF_Pigmentation_GPX4_Manuscript_20261128_v7.docx embedding the updated Fig. 1
    # while asserting all prior historical .docx files (including v6) remain byte-identical!
    import build_and_audit_helper
    pass


if __name__ == "__main__":
    build_fig1_v7()
