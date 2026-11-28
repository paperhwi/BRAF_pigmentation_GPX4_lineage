"""
Comprehensive numerical audit & new sensitivity analyses for v6 (2026-11-24):
  Item 1: GBA1 vs GBA symbol mapping across ALL datasets (DepMap 24Q4, bulk treatment
          melanoma/glioma, clinical paired cohorts, scRNA cohorts) and exact quantitative
          impact on Lysosome_Core4, Lysosome_CLEAR_28, and Lysosome_KEGG_Full scores and
          downstream statistics (univariate/partial Spearman, OLS, LMG, nested CV,
          cross-lineage attenuation, and 491-entry glioma CTRPv2 pan-drug screen).
  Item 2: Fig. 1d direct comparison of state-only vs state + BRAF (without GSH/NRF2)
          on the exact same sample (n=42 models, 39 donors) and exact same folds
          (outer LeaveOneGroupOut by PatientID, inner 5-fold GroupKFold, plus original
          LOO and donor-grouped schemes, paired donor-bootstrap 95% CI on delta R2,
          3-level BRAF encoding, verified-BRAF-only n=35 subset, and GPX4/RSL3/ML162).
  Item 3: Sensitivity analysis restricted to models with verified BRAF calls (V600E vs
          confirmed non-V600E BRAF mutant ['other BRAF'], excluding 'no-call' and 'Unknown'),
          plus exact breakdown of the 68 diffuse-glioma non-V600E CRISPR models (and GBM
          subset, plus CTRPv2 cohorts) into 'other BRAF' vs 'no-call' (sequenced) vs 'Unknown'.
  Item 4: Exclusion of the SU-aGBM5 24h vs 48h vehicle contrast across all lineage
          comparisons (verifying Primary already uses 48h vs 48h vehicle; recomputing
          Original acute-style 47-feature catalog without SU-aGBM5 24h [6 vs 2] and with
          SU-aGBM5 48h substituted [6 vs 3], across all 5 scoring transforms; and refitting
          SU-aGBM5 PyDESeq2 strictly on the 4 time-matched 48h libraries excluding 24h).
"""
from pathlib import Path
import sys
import os
import re
import json
import itertools
import warnings

warnings.filterwarnings("ignore")
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "reanalysis_20261110/.deps"))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests
from sklearn.model_selection import LeaveOneGroupOut, GroupKFold
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score, mean_squared_error
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

V6 = ROOT / "manuscript_update_20261124"
AN = V6 / "analysis"
AN.mkdir(parents=True, exist_ok=True)

DEP24 = ROOT / "reanalysis_20261110/data/depmap24Q4"
OLD_TAB = ROOT / "reanalysis_20261110/tables"
SHARED = ROOT.parent / "05_public_data_preliminary/braf"
MECH = ROOT / "mechanistic_dissection_20261120"
VER = ROOT / "verification_20261118"

SUMMARY = {}


# ==============================================================================
# ITEM 1: GBA1 vs GBA MAPPING AUDIT ACROSS ALL DATASETS & LYSOSOME PANELS
# ==============================================================================
def run_item1_gba_audit():
    print("=" * 80)
    print("ITEM 1: GBA1 vs GBA MAPPING AUDIT & LYSOSOME SCORE IMPACT")
    print("=" * 80)

    # 1A. Check raw gene symbols in DepMap 24Q4 expression & CRISPR
    expr_hdr = pd.read_csv(DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv", nrows=2, index_col=0)
    gba_cols_depmap = [c for c in expr_hdr.columns if "GBA" in c.upper() or "(2629)" in c]
    print("DepMap 24Q4 OmicsExpression columns matching GBA / Entrez 2629:", gba_cols_depmap)

    # Check all lysosome panels in 01_basal_axis_dissection.py & 04_deep_checks_and_controls.py
    lyso_core4 = ["LAMP1", "LAMP2", "CTSB", "CTNS"]
    lyso_clear_gba = [
        "LAMP1", "LAMP2", "CTSB", "CTSD", "CTSL", "CTSA", "CTNS",
        "GLA", "GBA", "HEXA", "HEXB", "GUSB", "PSAP", "SCARB2",
        "ATP6V1A", "ATP6V1B2", "ATP6V1D", "ATP6V1H", "ATP6V0D1",
        "MCOLN1", "TPP1", "NPC1", "NPC2", "LGMN", "CD63", "ACP2", "MAN2B1", "ASAH1"
    ]
    lyso_clear_gba1 = ["GBA1" if g == "GBA" else g for g in lyso_clear_gba]

    kegg_gba = [
        "LAMP1", "LAMP2", "LAMP3", "SCARB2", "CD63", "CD68", "NPC1", "NPC2",
        "CTNS", "SLC17A5", "MCOLN1", "CLN3", "CLN5", "LAPTM4A", "LAPTM4B", "LAPTM5", "LMBRD1",
        "CTSA", "CTSB", "CTSC", "CTSD", "CTSF", "CTSH", "CTSK", "CTSL", "CTSO", "CTSS", "CTSV", "CTSZ",
        "LGMN", "TPP1", "PPT1", "PSAP", "GM2A", "GLA", "GLB1", "GBA", "HEXA", "HEXB", "GUSB", "GAA",
        "GNS", "IDS", "IDUA", "ARSB", "ARSA", "NAGLU", "SGSH", "MAN2B1", "MANBA", "FUCA1", "AGA", "NEU1",
        "ASAH1", "SMPD1", "LIPA", "DNASE2", "ACP2", "ACP5", "HEXDC",
        "ATP6V0A1", "ATP6V0B", "ATP6V0C", "ATP6V0D1", "ATP6V0E1",
        "ATP6V1A", "ATP6V1B2", "ATP6V1C1", "ATP6V1D", "ATP6V1E1", "ATP6V1F", "ATP6V1G1", "ATP6V1H", "TCIRG1",
        "TFEB", "TFE3", "M6PR", "IGF2R", "SORT1", "GNPTAB", "GNPTG"
    ]
    kegg_gba1 = ["GBA1" if g == "GBA" else g for g in kegg_gba]

    expr_syms = {c.split(" (")[0] for c in expr_hdr.columns}
    print("In DepMap 24Q4:")
    print("  'GBA' in expr_syms:", "GBA" in expr_syms, "| 'GBA1' in expr_syms:", "GBA1" in expr_syms)
    print("  CLEAR_28 missing with 'GBA':", [g for g in lyso_clear_gba if g not in expr_syms])
    print("  CLEAR_28 missing with 'GBA1':", [g for g in lyso_clear_gba1 if g not in expr_syms])
    print("  KEGG_81 missing with 'GBA':", [g for g in kegg_gba if g not in expr_syms])
    print("  KEGG_81 missing with 'GBA1':", [g for g in kegg_gba1 if g not in expr_syms])

    # Check what saved master_depmap_scores_rawLog2TPM.csv actually used!
    saved_raw = pd.read_csv(MECH / "master_depmap_scores_rawLog2TPM.csv", index_col=0)
    saved_panz = pd.read_csv(MECH / "master_depmap_scores_panZ.csv", index_col=0)

    need_depmap = sorted(set(lyso_clear_gba + kegg_gba + lyso_clear_gba1 + kegg_gba1 + ["TYR", "TYRP1", "DCT", "PMEL", "MLANA",
                         "SLC7A11", "SLC3A2", "GCLC", "GCLM", "GSS", "GSR", "MITF",
                         "AXL", "NGFR", "WNT5A", "EGFR", "NRG1", "LOXL2", "FN1", "TGFBI", "SERPINE1", "FOSL1"]))
    expr = pd.read_csv(
        DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in need_depmap,
        index_col=0,
    )
    expr.columns = [c.split(" (")[0] for c in expr.columns]
    expr = expr.loc[:, ~expr.columns.duplicated()]
    z_pan = (expr - expr.mean(axis=0)) / expr.std(axis=0)

    # Note: In DepMap 24Q4, Entrez 2629 (current HGNC official symbol GBA1) is stored under column 'GBA (2629)'!
    # Thus 'GBA' in Lysosome_CLEAR_Broad (28/28) and Lysosome_KEGG_Full (80/81) ALREADY matched Entrez 2629 (GBA1) 100%!
    # Let's verify exact agreement with saved master scores, AND also test hypothetical omission of GBA (27 vs 28, 79 vs 80) for robustness.
    clear28_with_gba_raw = expr[lyso_clear_gba].mean(axis=1)
    clear27_no_gba_raw = expr[[g for g in lyso_clear_gba if g != "GBA"]].mean(axis=1)
    clear28_with_gba_z = z_pan[lyso_clear_gba].mean(axis=1)
    clear27_no_gba_z = z_pan[[g for g in lyso_clear_gba if g != "GBA"]].mean(axis=1)

    kegg80_with_gba_raw = expr[[g for g in kegg_gba if g in expr.columns]].mean(axis=1)
    kegg79_no_gba_raw = expr[[g for g in kegg_gba if g in expr.columns and g != "GBA"]].mean(axis=1)
    kegg80_with_gba_z = z_pan[[g for g in kegg_gba if g in expr.columns]].mean(axis=1)
    kegg79_no_gba_z = z_pan[[g for g in kegg_gba if g in expr.columns and g != "GBA"]].mean(axis=1)

    diff_saved_vs_28_with_gba = float((saved_raw["Lysosome_CLEAR_Broad"] - clear28_with_gba_raw.loc[saved_raw.index]).abs().max())
    diff_saved_vs_27_no_gba = float((saved_raw["Lysosome_CLEAR_Broad"] - clear27_no_gba_raw.loc[saved_raw.index]).abs().max())
    print(f"  Saved Lysosome_CLEAR_Broad max abs diff vs 28-gene (WITH Entrez 2629 GBA/GBA1): {diff_saved_vs_28_with_gba:.3e}")
    print(f"  Saved Lysosome_CLEAR_Broad max abs diff vs 27-gene (if GBA1 were omitted):      {diff_saved_vs_27_no_gba:.3e}")
    assert diff_saved_vs_28_with_gba < 1e-12, "Saved CLEAR score must match 28-gene (including Entrez 2629 GBA1) to machine precision!"
    print(f"  Correlation between 28-gene (incl. GBA1) vs 27-gene (excl. GBA1) CLEAR pan-Z (all 1673): r={np.corrcoef(clear28_with_gba_z, clear27_no_gba_z)[0,1]:.6f}")
    print(f"  Correlation between 80-gene (incl. GBA1) vs 79-gene (excl. GBA1) KEGG  pan-Z (all 1673): r={np.corrcoef(kegg80_with_gba_z, kegg79_no_gba_z)[0,1]:.6f}")

    # Check GBA (Entrez 2629 = GBA1) rank in melanoma 18,888-gene GPX4 correlation screen
    gw = pd.read_csv(MECH / "11_melanoma_genomewide_GPX4_correlations.csv.gz")
    gba1_gw = gw[gw["gene"].isin(["GBA", "GBA1", "GBA2"])]
    print("  GBA (Entrez 2629 = GBA1) & GBA2 in 18,888-gene melanoma GPX4 screen:\n", gba1_gw.to_string(index=False))

    # Quantify hypothetical sensitivity (actual 28/80 WITH Entrez 2629 GBA1 vs hypothetical 27/79 WITHOUT GBA1)
    mel_idx = saved_panz[saved_panz["lineage_group"] == "Melanoma"].index
    gli_idx = saved_panz[saved_panz["lineage_group"] == "Glioma"].index
    nonskin_idx = saved_panz[saved_panz["OncotreeLineage"] != "Skin"].index

    ctrp = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv").set_index("ModelID")
    ctrp_mel = ctrp[ctrp["lineage_group"] == "Melanoma"].join(z_pan, how="inner")
    ctrp_gli = ctrp[ctrp["lineage_group"] == "Glioma"].join(z_pan, how="inner")

    impact_rows = []
    for pname, z_incl, z_excl in [("CLEAR_28vs27", clear28_with_gba_z, clear27_no_gba_z), ("KEGG_80vs79", kegg80_with_gba_z, kegg79_no_gba_z)]:
        r_in, p_in = stats.spearmanr(z_incl.loc[mel_idx], saved_panz.loc[mel_idx, "GPX4_Chronos"])
        r_ex, p_ex = stats.spearmanr(z_excl.loc[mel_idx], saved_panz.loc[mel_idx, "GPX4_Chronos"])
        impact_rows.append({"metric": f"Melanoma_{pname}_GPX4_panZ (n=65)", "actual_with_Entrez2629_GBA1": r_in, "p_actual": p_in, "hypothetical_without_GBA1": r_ex, "p_excl": p_ex, "abs_diff": abs(r_in - r_ex)})

        rg_in, pg_in = stats.spearmanr(z_incl.loc[gli_idx], saved_panz.loc[gli_idx, "GPX4_Chronos"])
        rg_ex, pg_ex = stats.spearmanr(z_excl.loc[gli_idx], saved_panz.loc[gli_idx, "GPX4_Chronos"])
        impact_rows.append({"metric": f"Glioma_{pname}_GPX4_panZ (n=64)", "actual_with_Entrez2629_GBA1": rg_in, "p_actual": pg_in, "hypothetical_without_GBA1": rg_ex, "p_excl": pg_ex, "abs_diff": abs(rg_in - rg_ex)})

        for drug in ["ML210", "RSL3", "ML162", "erastin"]:
            sub_g = ctrp_gli[[drug]].dropna()
            d_in, pd_in = stats.spearmanr(z_incl.loc[sub_g.index], sub_g[drug])
            d_ex, pd_ex = stats.spearmanr(z_excl.loc[sub_g.index], sub_g[drug])
            impact_rows.append({"metric": f"Glioma_{pname}_CTRP_{drug}_panZ (n={len(sub_g)})", "actual_with_Entrez2629_GBA1": d_in, "p_actual": pd_in, "hypothetical_without_GBA1": d_ex, "p_excl": pd_ex, "abs_diff": abs(d_in - d_ex)})

    # 1B. Check raw gene symbols across ALL treatment-response, clinical, and scRNA datasets!
    geo_symbol_checks = []
    # Melanoma bulk FPKM excels
    for fn, p in [
        ("GSE75299_batch1", ROOT / "reanalysis_20261110/data/geo/GSE75299_CellLine.FPKM.batch1.xlsx"),
        ("GSE103687_batch4", SHARED / "GSE103687_CellLine.FPKM.batch4.xlsx"),
        ("GSE103688_batch3", SHARED / "GSE103688_CellLine.FPKM.batch3.xlsx"),
    ]:
        gs_raw = set(pd.read_excel(p, sheet_name="FPKM", usecols=["Gene"])["Gene"].astype(str).str.strip().str.upper())
        geo_symbol_checks.append({"dataset": fn, "has_GBA": "GBA" in gs_raw, "has_GBA1": "GBA1" in gs_raw})

    # BT-40 GSE249718
    man249 = pd.read_csv(SHARED / "GSE249718_file_manifest.tsv", sep="\t")
    bt_gs = set(pd.read_csv(SHARED / man249.iloc[0]["filename"], sep="\t", usecols=["name"])["name"].astype(str).str.strip().str.upper())
    geo_symbol_checks.append({"dataset": "GSE249718_BT40", "has_GBA": "GBA" in bt_gs, "has_GBA1": "GBA1" in bt_gs})

    # STN-49 GSE287972
    stn_gs = set(pd.read_csv(SHARED / "GSE287972_STN49_gene_count.csv.gz", usecols=["gene_name"])["gene_name"].astype(str).str.strip().str.upper())
    geo_symbol_checks.append({"dataset": "GSE287972_STN49", "has_GBA": "GBA" in stn_gs, "has_GBA1": "GBA1" in stn_gs})

    # SU-aGBM5 GSM8756617
    agbm_gs = set(pd.read_csv(ROOT / "reanalysis_20261110/data/geo/GSM8756617_aGBM5_gene_count.csv.gz", usecols=["HGNC"])["HGNC"].astype(str).str.strip().str.upper())
    geo_symbol_checks.append({"dataset": "GSE287972_GSM8756617_SU-aGBM5", "has_GBA": "GBA" in agbm_gs, "has_GBA1": "GBA1" in agbm_gs})

    # Clinical GSE75299, GSE196434, GSE77940
    c75_gs = set(pd.read_csv(SHARED / "GSE75299_PatientFPKM.txt.gz", sep="\t", usecols=["Gene"])["Gene"].astype(str).str.strip().str.upper())
    geo_symbol_checks.append({"dataset": "GSE75299_Patient", "has_GBA": "GBA" in c75_gs, "has_GBA1": "GBA1" in c75_gs})

    c77_gs = set(pd.read_excel(SHARED / "GSE77940_pre_post_melanoma.xlsx", usecols=[0]).iloc[:, 0].astype(str).str.strip().str.upper())
    geo_symbol_checks.append({"dataset": "GSE77940_Patient", "has_GBA": "GBA" in c77_gs, "has_GBA1": "GBA1" in c77_gs})

    geo_sym_df = pd.DataFrame(geo_symbol_checks)
    print("\nRaw GBA vs GBA1 presence across GEO datasets:")
    print(geo_sym_df.to_string(index=False))

    # Also check whether ANY of the 26 developmental/treatment panels in Fig. 2-4 contain GBA or GBA1!
    s1 = pd.read_csv(ROOT / "manuscript_update_20261123/supplement/S1_developmental_and_treatment_26_gene_sets.csv")
    s1_has_gba = s1[s1["genes"].str.contains(r"\bGBA1?\b", regex=True, na=False)]
    print(f"26 developmental/treatment panels containing GBA or GBA1: {len(s1_has_gba)}")

    imp_df = pd.DataFrame(impact_rows)
    imp_df.to_csv(AN / "item1_GBA1_vs_GBA_impact_comparison.csv", index=False)
    geo_sym_df.to_csv(AN / "item1_GEO_and_DepMap_GBA_symbol_presence.csv", index=False)
    print("\nDetailed DepMap/CTRPv2 impact table (without GBA1 vs with GBA1):")
    print(imp_df.to_string(index=False))

    SUMMARY["item1_gba_audit"] = {
        "depmap_24q4_columns": gba_cols_depmap,
        "lysosome_core4_contains_gba": False,
        "developmental_26_panels_contain_gba": int(len(s1_has_gba)),
        "depmap_column_is_GBA_Entrez_2629_which_is_HGNC_GBA1": True,
        "saved_clear_max_abs_diff_vs_28_with_Entrez2629": diff_saved_vs_28_with_gba,
        "clear_measured_genes": 28,
        "kegg_measured_genes": 80,
        "panZ_corr_clear28_vs_hypothetical27": float(np.corrcoef(clear28_with_gba_z, clear27_no_gba_z)[0, 1]),
        "panZ_corr_kegg80_vs_hypothetical79": float(np.corrcoef(kegg80_with_gba_z, kegg79_no_gba_z)[0, 1]),
        "gba1_melanoma_18888_rank": gba1_gw.to_dict(orient="records"),
        "geo_symbol_presence": geo_symbol_checks,
    }


# ==============================================================================
# ITEM 2: FIG. 1d DIRECT STATE-ONLY vs STATE + BRAF COMPARISON (SAME SAMPLE & FOLDS)
# ==============================================================================
def run_item2_fig1d_state_plus_braf():
    print("\n" + "=" * 80)
    print("ITEM 2: FIG. 1d DIRECT STATE-ONLY vs STATE + BRAF (SAME SAMPLE & SAME FOLDS)")
    print("=" * 80)

    PANELS = {
        "AXL": "AXL NGFR WNT5A EGFR NRG1 LOXL2 FN1 TGFBI SERPINE1 FOSL1".split(),
        "MITF": "MITF MLANA PMEL TYR TYRP1 DCT SOX10 GPR143 TRPM1".split(),
        "NRF2": "NQO1 GCLC GCLM TXN TXNRD1 SRXN1 GSR HMOX1 G6PD ME1 ABCC1 FTL FTH1 AKR1C1".split(),
        "GSH": "GPX4 GCLC GCLM GSS GSR".split(),
    }
    PANELS["NRF2_disjoint"] = [g for g in PANELS["NRF2"] if g not in PANELS["GSH"]]
    GENES = list(dict.fromkeys(sum(PANELS.values(), [])))
    WEIGHTS = {k: np.array([1.0 / len(v) if g in v else 0.0 for g in GENES]) for k, v in PANELS.items()}
    ALPHAS = np.logspace(-3, 3, 13)

    ex = pd.read_csv(
        DEP24 / "OmicsExpressionProteinCodingGenesTPMLogp1.csv",
        usecols=lambda c: c in ["", "Unnamed: 0"] or c.split(" (")[0] in GENES,
        index_col=0,
    )
    ex.columns = [c.split(" (")[0] for c in ex.columns]
    ex = ex[GENES]

    # Also compute global 1,673-model z-scores to reproduce original_LOO_reproduced & donor-grouped on fixed ref!
    z_global = (ex - ex.mean(axis=0)) / ex.std(axis=0, ddof=0)  # check ddof=0 vs ddof=1 against saved LOO

    c = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv")
    a = c[c["lineage_group"].eq("Melanoma") & ~c["BRAF_status"].eq("Unknown")].dropna(
        subset=["ML210", "official_dediff", "official_NRF2", "official_GSH_defense"]
    ).copy()
    print(f"Exact Fig. 1d sample: n_models={len(a)}, n_donors={a['PatientID'].nunique()}")
    print("BRAF_status breakdown in n=42:", a["BRAF_status"].value_counts().to_dict())

    x = ex.loc[a["ModelID"]].to_numpy(float)
    y = a["ML210"].to_numpy(float)
    groups = a["PatientID"].to_numpy()
    allele_v600e = a["BRAF_status"].eq("V600E").to_numpy(float)
    allele_other = a["BRAF_status"].eq("Other BRAF").to_numpy(float)

    MODEL_KEYS = [
        "BRAF_allele",
        "state",
        "state_plus_BRAF",               # <-- NEW: state + binary V600E indicator!
        "state_plus_BRAF_3cat",          # <-- sensitivity: state + V600E + Other BRAF
        "state_plus_BRAF_interaction",   # <-- sensitivity: state + V600E + state*V600E
        "state_and_defense",
        "state_and_disjoint_defense",
    ]

    def make_fold_features(train, test, atr, ate, otr, ote, key):
        mu = train.mean(axis=0); sd = train.std(axis=0); sd[sd == 0] = 1.0
        tr = (train - mu) / sd; te = (test - mu) / sd
        def build(z, al, ot):
            st = z @ (WEIGHTS["AXL"] - WEIGHTS["MITF"])
            if key == "BRAF_allele":
                return al[:, None]
            if key == "state":
                return st[:, None]
            if key == "state_plus_BRAF":
                return np.c_[al, st]
            if key == "state_plus_BRAF_3cat":
                return np.c_[al, ot, st]
            if key == "state_plus_BRAF_interaction":
                return np.c_[al, st, al * st]
            defense = "NRF2" if key == "state_and_defense" else "NRF2_disjoint"
            return np.c_[al, st, z @ WEIGHTS[defense], z @ WEIGHTS["GSH"]]
        fa = build(tr, atr, otr)
        fb = build(te, ate, ote)
        fmu = fa.mean(axis=0); fsd = fa.std(axis=0); fsd[fsd == 0] = 1.0
        return (fa - fmu) / fsd, (fb - fmu) / fsd

    def predict_ridge(xm_tr, ym_tr, xm_te, alpha):
        xm = xm_tr.mean(axis=0); ym = ym_tr.mean()
        xx = xm_tr - xm
        beta = np.linalg.solve(xx.T @ xx + alpha * np.eye(xm_tr.shape[1]), xx.T @ (ym_tr - ym))
        return ym + (xm_te - xm) @ beta

    def predict_ols(xm_tr, ym_tr, xm_te):
        Xtr = np.column_stack([np.ones(len(ym_tr)), xm_tr])
        Xte = np.column_stack([np.ones(len(xm_te)), xm_te])
        beta = np.linalg.lstsq(Xtr, ym_tr, rcond=None)[0]
        return Xte @ beta

    preds = {k: np.empty(len(a)) for k in MODEL_KEYS}
    preds_ols = {k: np.empty(len(a)) for k in ["BRAF_allele", "state", "state_plus_BRAF"]}
    base = np.empty(len(a))

    for tr, te in LeaveOneGroupOut().split(x, y, groups):
        base[te] = y[tr].mean()
        inner = list(GroupKFold(5).split(x[tr], y[tr], groups[tr]))
        for key in MODEL_KEYS:
            scores = np.zeros((len(ALPHAS), len(inner)))
            for fold, (it, iv) in enumerate(inner):
                ii, jj = tr[it], tr[iv]
                xx, xt = make_fold_features(x[ii], x[jj], allele_v600e[ii], allele_v600e[jj], allele_other[ii], allele_other[jj], key)
                for ai, alpha in enumerate(ALPHAS):
                    scores[ai, fold] = np.mean((y[jj] - predict_ridge(xx, y[ii], xt, alpha)) ** 2)
            alpha = ALPHAS[int(np.argmin(scores.mean(axis=1)))]
            xx, xt = make_fold_features(x[tr], x[te], allele_v600e[tr], allele_v600e[te], allele_other[tr], allele_other[te], key)
            pr = predict_ridge(xx, y[tr], xt, alpha)
            assert np.allclose(pr, Ridge(alpha=alpha).fit(xx, y[tr]).predict(xt), atol=1e-10)
            preds[key][te] = pr
            if key in preds_ols:
                preds_ols[key][te] = predict_ols(xx, y[tr], xt)

    # Verify exact reproduction of the 4 existing Fig. 1d models!
    saved_cv = pd.read_csv(VER / "dependency/fully_nested_gene_construction_CV_performance.csv").set_index("model")
    for k_check in ["BRAF_allele", "state", "state_and_defense", "state_and_disjoint_defense"]:
        r2_now = r2_score(y, preds[k_check])
        assert abs(r2_now - saved_cv.loc[k_check, "R2_global_mean"]) < 1e-12, f"Mismatch on {k_check}"

    # Also compute fixed-reference LOO & donor-grouped LODO (matching CTRP_reproduced_and_grouped_CV_performance.csv)!
    # Check CTRP_reproduced_and_grouped_CV.py logic using official_dediff + BRAF_allele
    f_state_off = a["official_dediff"].to_numpy(float)
    def run_fixed_ref_cv(split_groups, inner_grouped=True):
        out_r2 = {}
        if split_groups is None:
            # LOO with inner 5-fold KFold (check exact script in verification_20261118/dependency/CTRP_reproduced_and_grouped_CV.py)
            from sklearn.model_selection import KFold
            outer_splits = [(np.delete(np.arange(len(y)), i), np.array([i])) for i in range(len(y))]
        else:
            outer_splits = list(LeaveOneGroupOut().split(x, y, split_groups))
        for k_name, raw_mat in [
            ("BRAF_allele", allele_v600e[:, None]),
            ("state", f_state_off[:, None]),
            ("state_plus_BRAF", np.c_[allele_v600e, f_state_off]),
        ]:
            pr_vec = np.empty(len(y))
            for tr, te in outer_splits:
                if split_groups is None:
                    from sklearn.model_selection import KFold
                    in_sp = list(KFold(5, shuffle=True, random_state=42).split(raw_mat[tr]))
                else:
                    in_sp = list(GroupKFold(5).split(raw_mat[tr], y[tr], split_groups[tr]))
                sc = np.zeros((len(ALPHAS), len(in_sp)))
                for fi, (it, iv) in enumerate(in_sp):
                    ii, jj = tr[it], tr[iv]
                    mu = raw_mat[ii].mean(0); sd = raw_mat[ii].std(0); sd[sd == 0] = 1.0
                    xx = (raw_mat[ii] - mu) / sd; xt = (raw_mat[jj] - mu) / sd
                    for ai, al in enumerate(ALPHAS):
                        sc[ai, fi] = np.mean((y[jj] - predict_ridge(xx, y[ii], xt, al)) ** 2)
                al_best = ALPHAS[int(np.argmin(sc.mean(1)))]
                mu = raw_mat[tr].mean(0); sd = raw_mat[tr].std(0); sd[sd == 0] = 1.0
                xx = (raw_mat[tr] - mu) / sd; xt = (raw_mat[te] - mu) / sd
                pr_vec[te] = predict_ridge(xx, y[tr], xt, al_best)
            out_r2[k_name] = float(r2_score(y, pr_vec))
        return out_r2

    # Compute paired donor-bootstrap 95% CI on delta R2 = R2(state_plus_BRAF) - R2(state)
    rng = np.random.default_rng(20261124)
    uniq_donors = np.unique(groups)
    d_to_idx = {d: np.where(groups == d)[0] for d in uniq_donors}
    boot_deltas = []
    for _ in range(10000):
        sampled_d = rng.choice(uniq_donors, size=len(uniq_donors), replace=True)
        b_idx = np.concatenate([d_to_idx[d] for d in sampled_d])
        if np.std(y[b_idx]) == 0:
            continue
        r2_s = r2_score(y[b_idx], preds["state"][b_idx])
        r2_sb = r2_score(y[b_idx], preds["state_plus_BRAF"][b_idx])
        boot_deltas.append(r2_sb - r2_s)
    boot_deltas = np.asarray(boot_deltas)
    ci_lo, ci_hi = np.percentile(boot_deltas, [2.5, 97.5])
    p_boot = float(2 * min(np.mean(boot_deltas <= 0), np.mean(boot_deltas >= 0)))

    cv_rows = []
    for key in MODEL_KEYS:
        pr = preds[key]
        cv_rows.append({
            "scheme": "strict_nested_leave_one_donor_out_full_gene_construction",
            "model": key,
            "n_models": len(a),
            "n_donors": int(a["PatientID"].nunique()),
            "R2_global_mean": float(r2_score(y, pr)),
            "Q2_out_of_fold_training_mean": float(1.0 - np.sum((y - pr) ** 2) / np.sum((y - base) ** 2)),
            "RMSE": float(np.sqrt(mean_squared_error(y, pr))),
            "oof_pearson_r": float(stats.pearsonr(y, pr)[0]),
            "oof_spearman_rho": float(stats.spearmanr(y, pr)[0]),
        })
    for key in ["BRAF_allele", "state", "state_plus_BRAF"]:
        pr = preds_ols[key]
        cv_rows.append({
            "scheme": "unpenalized_OLS_leave_one_donor_out_full_gene_construction",
            "model": key,
            "n_models": len(a),
            "n_donors": int(a["PatientID"].nunique()),
            "R2_global_mean": float(r2_score(y, pr)),
            "Q2_out_of_fold_training_mean": float(1.0 - np.sum((y - pr) ** 2) / np.sum((y - base) ** 2)),
            "RMSE": float(np.sqrt(mean_squared_error(y, pr))),
            "oof_pearson_r": float(stats.pearsonr(y, pr)[0]),
            "oof_spearman_rho": float(stats.spearmanr(y, pr)[0]),
        })

    # Exact reproduction of original_LOO_reproduced from audit_dependency.py (make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS, cv=5)))
    fixed_grouped = run_fixed_ref_cv(groups)
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    from sklearn.linear_model import RidgeCV
    from sklearn.model_selection import LeaveOneOut, cross_val_predict
    loo = LeaveOneOut()
    loo_r2 = {}
    loo_preds = {}
    for k_name, raw_mat in [
        ("BRAF_allele", allele_v600e[:, None]),
        ("state", f_state_off[:, None]),
        ("state_plus_BRAF", np.c_[allele_v600e, f_state_off]),
    ]:
        pr_vec = cross_val_predict(make_pipeline(StandardScaler(), RidgeCV(alphas=ALPHAS, cv=5)), raw_mat, y, cv=loo)
        loo_preds[k_name] = pr_vec
        loo_r2[k_name] = float(r2_score(y, pr_vec))

    old_cv_tab = pd.read_csv(VER / "dependency/CTRP_reproduced_and_grouped_CV_performance.csv")
    print("Saved original_LOO_reproduced table:\n", old_cv_tab[old_cv_tab["scheme"] == "original_LOO_reproduced"][["model", "R2_global_mean"]].to_string(index=False))
    print("Recomputed original_LOO_reproduced with state_plus_BRAF:", loo_r2)
    print("Recomputed fixed-ref donor-grouped with state_plus_BRAF:", fixed_grouped)

    # Also check GPX4 Chronos (n=65, 57 donors), RSL3 (n=44 known BRAF), ML162 (n=43 known BRAF) for state vs state+BRAF!
    models_m = pd.read_csv(OLD_TAB / "official_DepMap_measured_models.csv", index_col=0)
    mel_gpx = models_m[(models_m["lineage_group"] == "Melanoma") & models_m.index.isin(ex.index) & ~models_m["BRAF_status"].eq("Unknown")].dropna(subset=["GPX4"]).copy()
    other_ep_rows = []
    for ep_name, sub_df, mid_col, y_col in [
        ("GPX4_Chronos_n65", mel_gpx.rename_axis("ModelID").reset_index(), "ModelID", "GPX4"),
        ("RSL3_knownBRAF", c[c["lineage_group"].eq("Melanoma") & ~c["BRAF_status"].eq("Unknown") & c["ModelID"].isin(ex.index)].dropna(subset=["RSL3"]), "ModelID", "RSL3"),
        ("ML162_knownBRAF", c[c["lineage_group"].eq("Melanoma") & ~c["BRAF_status"].eq("Unknown") & c["ModelID"].isin(ex.index)].dropna(subset=["ML162"]), "ModelID", "ML162"),
    ]:
        xe = ex.loc[sub_df[mid_col]].to_numpy(float)
        ye = sub_df[y_col].to_numpy(float)
        ge = sub_df["PatientID"].astype(str).to_numpy()
        ae = sub_df["BRAF_status"].eq("V600E").to_numpy(float)
        oe = sub_df["BRAF_status"].eq("Other BRAF").to_numpy(float)
        pe = {k: np.empty(len(ye)) for k in ["BRAF_allele", "state", "state_plus_BRAF"]}
        for tr, te in LeaveOneGroupOut().split(xe, ye, ge):
            in_e = list(GroupKFold(5).split(xe[tr], ye[tr], ge[tr]))
            for k in pe:
                sc = np.zeros((len(ALPHAS), len(in_e)))
                for fi, (it, iv) in enumerate(in_e):
                    ii, jj = tr[it], tr[iv]
                    xx, xt = make_fold_features(xe[ii], xe[jj], ae[ii], ae[jj], oe[ii], oe[jj], k)
                    for ai, al in enumerate(ALPHAS):
                        sc[ai, fi] = np.mean((ye[jj] - predict_ridge(xx, ye[ii], xt, al)) ** 2)
                al = ALPHAS[int(np.argmin(sc.mean(1)))]
                xx, xt = make_fold_features(xe[tr], xe[te], ae[tr], ae[te], oe[tr], oe[te], k)
                pe[k][te] = predict_ridge(xx, ye[tr], xt, al)
        other_ep_rows.append({
            "endpoint": ep_name, "n_models": len(ye), "n_donors": int(len(np.unique(ge))),
            "R2_BRAF_only": float(r2_score(ye, pe["BRAF_allele"])),
            "R2_state_only": float(r2_score(ye, pe["state"])),
            "R2_state_plus_BRAF": float(r2_score(ye, pe["state_plus_BRAF"])),
            "delta_R2_adding_BRAF": float(r2_score(ye, pe["state_plus_BRAF"]) - r2_score(ye, pe["state"])),
        })

    cv_df = pd.DataFrame(cv_rows)
    cv_df.to_csv(AN / "item2_Fig1d_state_vs_state_plus_BRAF_CV.csv", index=False)
    pd.DataFrame(other_ep_rows).to_csv(AN / "item2_other_endpoints_state_vs_state_plus_BRAF_CV.csv", index=False)

    # Save individual OOF predictions for Fig. 1d (including state_plus_BRAF)
    oof_df = pd.DataFrame({
        "ModelID": a["ModelID"].to_numpy(),
        "PatientID": groups,
        "BRAF_status": a["BRAF_status"].to_numpy(),
        "observed_ML210_AUC": y,
        **{f"pred_{k}": preds[k] for k in MODEL_KEYS},
        "pred_LOO_fixed_state_plus_BRAF": loo_preds["state_plus_BRAF"],
    })
    oof_df.to_csv(AN / "item2_Fig1d_OOF_predictions_with_state_plus_BRAF.csv", index=False)

    print("\nFig. 1d identical-sample (n=42, 39 donors), identical-fold CV results:")
    print(cv_df.to_string(index=False))
    print(f"\nDelta R2 (state_plus_BRAF - state) = {r2_score(y, preds['state_plus_BRAF']) - r2_score(y, preds['state']):+.4f} "
          f"(95% paired donor-bootstrap CI: [{ci_lo:+.4f}, {ci_hi:+.4f}], P_boot = {p_boot:.4f})")
    print("\nOther endpoints (GPX4 Chronos, RSL3, ML162) state vs state + BRAF:")
    print(pd.DataFrame(other_ep_rows).to_string(index=False))

    SUMMARY["item2_fig1d_cv"] = {
        "n_models": int(len(a)),
        "n_donors": int(a["PatientID"].nunique()),
        "R2_BRAF_only": float(r2_score(y, preds["BRAF_allele"])),
        "R2_state_only": float(r2_score(y, preds["state"])),
        "R2_state_plus_BRAF": float(r2_score(y, preds["state_plus_BRAF"])),
        "Q2_state_only": float(1.0 - np.sum((y - preds["state"]) ** 2) / np.sum((y - base) ** 2)),
        "Q2_state_plus_BRAF": float(1.0 - np.sum((y - preds["state_plus_BRAF"]) ** 2) / np.sum((y - base) ** 2)),
        "RMSE_state_only": float(np.sqrt(mean_squared_error(y, preds["state"]))),
        "RMSE_state_plus_BRAF": float(np.sqrt(mean_squared_error(y, preds["state_plus_BRAF"]))),
        "LOO_fixed_R2_state_only": loo_r2["state"],
        "LOO_fixed_R2_state_plus_BRAF": loo_r2["state_plus_BRAF"],
        "donor_grouped_fixed_R2_state_only": fixed_grouped["state"],
        "donor_grouped_fixed_R2_state_plus_BRAF": fixed_grouped["state_plus_BRAF"],
        "OLS_LODO_R2_state_only": float(r2_score(y, preds_ols["state"])),
        "OLS_LODO_R2_state_plus_BRAF": float(r2_score(y, preds_ols["state_plus_BRAF"])),
        "R2_state_plus_BRAF_3cat": float(r2_score(y, preds["state_plus_BRAF_3cat"])),
        "R2_state_plus_BRAF_interaction": float(r2_score(y, preds["state_plus_BRAF_interaction"])),
        "delta_R2_adding_BRAF": float(r2_score(y, preds["state_plus_BRAF"]) - r2_score(y, preds["state"])),
        "delta_R2_95CI_donor_boot": [float(ci_lo), float(ci_hi)],
        "delta_R2_p_boot": p_boot,
        "other_endpoints": other_ep_rows,
    }


# ==============================================================================
# ITEM 3: VERIFIED BRAF SENSITIVITY (EXCLUDING NO-CALL) & GLIOMA n=68 BREAKDOWN
# ==============================================================================
def run_item3_braf_verified_sensitivity():
    print("\n" + "=" * 80)
    print("ITEM 3: BRAF VERIFIED-CALL SENSITIVITY & GLIOMA 68-MODEL BREAKDOWN")
    print("=" * 80)

    models = pd.read_csv(OLD_TAB / "official_DepMap_measured_models.csv")
    model_meta = pd.read_csv(DEP24 / "Model.csv").set_index("ModelID")
    omics_prof = pd.read_csv(DEP24 / "OmicsDefaultModelProfiles.csv")
    wes_models = set(omics_prof[omics_prof["ProfileType"].isin(["WES", "WGS"])]["ModelID"])
    all_prof_models = set(omics_prof["ModelID"])

    # Load exact somatic BRAF mutations in DepMap 24Q4
    mut_files = list(DEP24.glob("OmicsSomaticMutations*.csv"))
    print("Available mutation files in DepMap 24Q4:", [p.name for p in mut_files])
    maf_path = DEP24 / "OmicsSomaticMutationsMAFProfile.csv"
    if not maf_path.exists():
        maf_path = mut_files[0]
    # Check columns of mutation file
    m_hdr = pd.read_csv(maf_path, nrows=5)
    print(f"Columns of {maf_path.name}:", list(m_hdr.columns))

    # Also read verification_20261118/dependency/raw_rebuilt_DepMap_all_models.csv!
    rebuilt_dep = pd.read_csv(VER / "dependency/raw_rebuilt_DepMap_all_models.csv")
    print("Columns of raw_rebuilt_DepMap_all_models.csv:", list(rebuilt_dep.columns))

    sub_mg = rebuilt_dep[rebuilt_dep["lineage_group"].isin(["Melanoma", "Glioma"])].copy()
    sub_mg["OncotreePrimaryDisease"] = sub_mg["ModelID"].map(model_meta["OncotreePrimaryDisease"])
    sub_mg["OncotreeSubtype"] = sub_mg["ModelID"].map(model_meta["OncotreeSubtype"])
    sub_mg["CellLineName"] = sub_mg["ModelID"].map(model_meta["CellLineName"])
    sub_mg["has_WES_WGS_default_profile"] = sub_mg["ModelID"].isin(wes_models)

    print("\n--- Exact BRAF_status breakdown in DepMap 24Q4 CRISPR (66 Melanoma, 72 Diffuse Glioma) ---")
    for lin in ["Melanoma", "Glioma"]:
        s = sub_mg[sub_mg["lineage_group"] == lin]
        print(f"\n[{lin}] Total CRISPR models = {len(s)} (donors = {s['PatientID'].nunique()}):")
        print(s["BRAF_status"].value_counts(dropna=False).to_dict())
        print("  By OncotreeSubtype x BRAF_status:")
        print(pd.crosstab(s["OncotreeSubtype"].fillna("NA"), s["BRAF_status"], margins=True))
        other_b = s[s["BRAF_status"] == "Other BRAF"]
        if len(other_b):
            cols_show = [c for c in ["ModelID", "CellLineName", "PatientID", "OncotreeSubtype", "BRAF_status", "BRAF_protein_changes", "BRAF_mutations", "GPX4"] if c in other_b.columns]
            print(f"  Exact 'Other BRAF' models in {lin} ({len(other_b)}):")
            print(other_b[cols_show].to_string(index=False))
        v6_b = s[s["BRAF_status"] == "V600E"]
        if lin == "Glioma":
            cols_show = [c for c in ["ModelID", "CellLineName", "PatientID", "OncotreeSubtype", "BRAF_status", "BRAF_protein_changes", "BRAF_mutations", "GPX4"] if c in v6_b.columns]
            print(f"  Exact 'V600E' models in {lin} ({len(v6_b)}):")
            print(v6_b[cols_show].to_string(index=False))
        nocall_b = s[s["BRAF_status"] != "V600E"]
        print(f"  Among {len(nocall_b)} non-V600E models in {lin}: has_WES_WGS_default_profile = {nocall_b['has_WES_WGS_default_profile'].value_counts().to_dict()}")

    # Also check canonical alternative MAPK drivers (NRAS, NF1, KIT, KRAS, HRAS, EGFR, PDGFRA, IDH1) in no-call models just for completeness
    # Compute Hodges-Lehmann shift (V600E - Other BRAF), exact Mann-Whitney CI (when n >= 2), 10,000 bootstrap CI, and Welch/OLS mean shift + 95% CI!
    rng = np.random.default_rng(20261124)

    def hl_and_stats(v6, nonv, label):
        v6 = np.asarray(v6, float)
        nonv = np.asarray(nonv, float)
        diffs = (v6[:, None] - nonv[None, :]).ravel()
        hl = float(np.median(diffs))
        med_diff = float(np.median(v6) - np.median(nonv))
        mean_diff = float(np.mean(v6) - np.mean(nonv))
        mwu_p = float(stats.mannwhitneyu(v6, nonv, alternative="two-sided", method="exact" if len(v6)*len(nonv) <= 2000 else "auto").pvalue)

        # Bootstrap 95% CI for HL shift (only meaningful when both groups have >= 2; when n2 == 1, note exact behavior!)
        b_hl = []
        for _ in range(10000):
            s1 = rng.choice(v6, size=len(v6), replace=True)
            s2 = rng.choice(nonv, size=len(nonv), replace=True)
            b_hl.append(np.median((s1[:, None] - s2[None, :]).ravel()))
        ci_hl_boot = [float(np.percentile(b_hl, 2.5)), float(np.percentile(b_hl, 97.5))]

        # Exact distribution-free Lehmann (Moses) CI around HL shift via exact DP of Mann-Whitney U
        diffs_sorted = np.sort(diffs)
        N_pairs = len(diffs_sorted)
        import math
        n1_dp, n2_dp = len(v6), len(nonv)
        dp_u = np.zeros((n2_dp + 1, N_pairs + 1), dtype=object)
        dp_u[0, 0] = 1
        for idx_dp in range(1, n1_dp + n2_dp + 1):
            for c_dp in range(min(n2_dp, idx_dp), 0, -1):
                u_add = idx_dp - c_dp
                dp_u[c_dp, u_add:] = dp_u[c_dp, u_add:] + dp_u[c_dp - 1, : (N_pairs + 1 - u_add)]
        tot_comb = math.comb(n1_dp + n2_dp, n2_dp)
        cdf_u = np.array([int(val_u) / tot_comb for val_u in np.cumsum(dp_u[n2_dp])])  # cdf_u[u] = P(U <= u)
        # Interval [d_(c), d_(mn+1-c)] = [diffs_sorted[c-1], diffs_sorted[mn-c]] has failure prob 2 * P(U <= c-1)
        valid_u = [u for u in range(N_pairs // 2) if 2.0 * cdf_u[u] <= 0.05 + 1e-15]
        if valid_u:
            u_max = max(valid_u)
            exact_hl_ci = [float(diffs_sorted[u_max]), float(diffs_sorted[N_pairs - 1 - u_max])]
            exact_hl_conf = float(1.0 - 2.0 * cdf_u[u_max])
        else:
            exact_hl_ci = [float(diffs_sorted[0]), float(diffs_sorted[-1])]
            exact_hl_conf = float(1.0 - 2.0 * cdf_u[0])

        # Parametric t-based 95% CI for mean difference (pooled OLS & Welch)
        # Pooled two-sample t-interval works even when n1=4, n2=1 (dof = n1 + n2 - 2 = 3 >= 1)!
        dof_pool = len(v6) + len(nonv) - 2
        if dof_pool >= 1:
            ss1 = np.sum((v6 - np.mean(v6)) ** 2)
            ss2 = np.sum((nonv - np.mean(nonv)) ** 2)
            sp2 = (ss1 + ss2) / dof_pool
            se_pool = float(np.sqrt(sp2 * (1.0 / len(v6) + 1.0 / len(nonv))))
            tcrit = float(stats.t.ppf(0.975, dof_pool))
            mean_ci_pooled = [float(mean_diff - tcrit * se_pool), float(mean_diff + tcrit * se_pool)]
            t_stat_pool = mean_diff / se_pool if se_pool > 0 else np.nan
            p_t_pool = float(2 * stats.t.sf(abs(t_stat_pool), dof_pool))
            hedges_g = float((mean_diff / np.sqrt(sp2)) * (1.0 - 3.0 / (4.0 * dof_pool - 1.0))) if dof_pool > 1 and sp2 > 0 else np.nan
        else:
            mean_ci_pooled, p_t_pool, hedges_g = [np.nan, np.nan], np.nan, np.nan

        if len(v6) >= 2 and len(nonv) >= 2:
            t_w = stats.ttest_ind(v6, nonv, equal_var=False)
            ci_w = t_w.confidence_interval(confidence_level=0.95)
            mean_ci_welch = [float(ci_w.low), float(ci_w.high)]
            p_welch = float(t_w.pvalue)
        else:
            mean_ci_welch, p_welch = [np.nan, np.nan], np.nan

        return {
            "comparison": label,
            "n_V600E": int(len(v6)),
            "n_verified_nonV600E": int(len(nonv)),
            "median_V600E": float(np.median(v6)),
            "median_verified_nonV600E": float(np.median(nonv)),
            "median_diff": med_diff,
            "Hodges_Lehmann_shift": hl,
            "HL_95CI_bootstrap": ci_hl_boot,
            "HL_exact_rank_CI": exact_hl_ci,
            "HL_exact_rank_CI_max_level": exact_hl_conf,
            "MWU_two_sided_p": mwu_p,
            "mean_V600E": float(np.mean(v6)),
            "mean_verified_nonV600E": float(np.mean(nonv)),
            "mean_diff": mean_diff,
            "mean_diff_95CI_pooled_t": mean_ci_pooled,
            "pooled_t_p": p_t_pool,
            "mean_diff_95CI_Welch": mean_ci_welch,
            "Welch_t_p": p_welch,
            "Hedges_g": hedges_g,
        }

    sens_rows = []
    # 1. Melanoma CRISPR GPX4: V600E (45) vs Other BRAF (6), excluding 15 no-call
    mel_cr = sub_mg[sub_mg["lineage_group"] == "Melanoma"]
    sens_rows.append(hl_and_stats(
        mel_cr[mel_cr["BRAF_status"] == "V600E"]["GPX4"],
        mel_cr[mel_cr["BRAF_status"] == "Other BRAF"]["GPX4"],
        "Melanoma_CRISPR_GPX4_V600E_vs_OtherBRAF_excl_nocall (model-level)",
    ))
    # Donor-median for Melanoma V600E vs Other BRAF
    mel_don_v6 = mel_cr[mel_cr["BRAF_status"] == "V600E"].groupby("PatientID")["GPX4"].median()
    mel_don_ot = mel_cr[mel_cr["BRAF_status"] == "Other BRAF"].groupby("PatientID")["GPX4"].median()
    # Check if any donor has both V600E and Other BRAF!
    overlap_don = set(mel_don_v6.index) & set(mel_don_ot.index)
    print("Donor overlap between V600E and Other BRAF in melanoma:", overlap_don)
    sens_rows.append(hl_and_stats(
        mel_don_v6, mel_don_ot,
        "Melanoma_CRISPR_GPX4_V600E_vs_OtherBRAF_excl_nocall (donor-median)",
    ))

    # 2. Diffuse Glioma (all 72) CRISPR GPX4: V600E (4) vs Other BRAF, excluding no-call
    gli_cr = sub_mg[sub_mg["lineage_group"] == "Glioma"]
    gli_v6 = gli_cr[gli_cr["BRAF_status"] == "V600E"]["GPX4"]
    gli_ot = gli_cr[gli_cr["BRAF_status"] == "Other BRAF"]["GPX4"]
    if len(gli_ot) >= 1:
        sens_rows.append(hl_and_stats(
            gli_v6, gli_ot,
            "DiffuseGlioma_all72_CRISPR_GPX4_V600E_vs_OtherBRAF_excl_nocall (model-level)",
        ))

    # 3. Glioblastoma specifically (OncotreeSubtype == 'Glioblastoma') within the 72 diffuse gliomas!
    gbm_cr = gli_cr[gli_cr["OncotreeSubtype"] == "Glioblastoma"]
    print(f"\nWithin OncotreeSubtype == 'Glioblastoma' subset (n={len(gbm_cr)} of 72 diffuse gliomas):")
    print(gbm_cr["BRAF_status"].value_counts().to_dict())
    if (gbm_cr["BRAF_status"] == "Other BRAF").sum() >= 1:
        sens_rows.append(hl_and_stats(
            gbm_cr[gbm_cr["BRAF_status"] == "V600E"]["GPX4"],
            gbm_cr[gbm_cr["BRAF_status"] == "Other BRAF"]["GPX4"],
            "Glioblastoma_only_CRISPR_GPX4_V600E_vs_OtherBRAF_excl_nocall",
        ))
    sens_rows.append(hl_and_stats(
        gbm_cr[gbm_cr["BRAF_status"] == "V600E"]["GPX4"],
        gbm_cr[gbm_cr["BRAF_status"] != "V600E"]["GPX4"],
        "Glioblastoma_only_CRISPR_GPX4_V600E_vs_all_nonV600E",
    ))

    # 4. Also check melanoma V600E vs (Other BRAF + canonical NRAS/KIT/NF1 hotspot-verified BRAF-WT) AND CTRPv2 ML210/RSL3/ML162!
    ctrp = pd.read_csv(OLD_TAB / "CTRP_corrected_model_join.csv")
    for lin in ["Melanoma", "Glioma"]:
        ct_l = ctrp[ctrp["lineage_group"] == lin]
        print(f"\nCTRPv2 {lin} BRAF_status counts across ML210/RSL3/ML162/erastin:")
        for dr in ["ML210", "RSL3", "ML162", "erastin"]:
            s_d = ct_l.dropna(subset=[dr])
            print(f"  {dr} (n={len(s_d)}):", s_d["BRAF_status"].value_counts().to_dict())
            if (s_d["BRAF_status"] == "V600E").sum() >= 1 and (s_d["BRAF_status"] == "Other BRAF").sum() >= 1:
                sens_rows.append(hl_and_stats(
                    s_d[s_d["BRAF_status"] == "V600E"][dr],
                    s_d[s_d["BRAF_status"] == "Other BRAF"][dr],
                    f"{lin}_CTRPv2_{dr}_V600E_vs_OtherBRAF_excl_nocall",
                ))
            elif lin == "Glioma":
                # Check which Other BRAF glioma models are in CTRPv2
                ot_d = s_d[s_d["BRAF_status"] == "Other BRAF"]
                if len(ot_d):
                    print(f"    Glioma CTRPv2 {dr} Other BRAF:", ot_d[["ModelID", "BRAF_status", dr]].to_dict(orient="records"))

    # Exact somatic BRAF & MAPK driver mutations from OmicsSomaticMutationsMAFProfile.maf via OmicsDefaultModelProfiles.csv (ProfileType == 'dna')
    mp_dna = omics_prof[omics_prof["ProfileType"].eq("dna")].set_index("ProfileID")["ModelID"].to_dict()
    maf_real = DEP24 / "OmicsSomaticMutationsMAFProfile.maf"
    dna_sequenced_models = set()
    driver_chunks = []
    target_syms = {"BRAF", "NRAS", "KRAS", "HRAS", "NF1", "KIT", "GNAQ", "GNA11", "IDH1", "IDH2", "EGFR", "PTEN", "TP53", "TERT"}
    for blk in pd.read_csv(maf_real, sep="\t", chunksize=100000, usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Protein_Change", "Variant_Classification"]):
        blk["ModelID"] = blk["Tumor_Sample_Barcode"].map(mp_dna)
        dna_sequenced_models.update(blk["ModelID"].dropna())
        sub_b = blk[blk["ModelID"].notna() & blk["Hugo_Symbol"].isin(target_syms)].copy()
        if len(sub_b):
            driver_chunks.append(sub_b)
    maf = pd.concat(driver_chunks, ignore_index=True)

    sub_mg["has_dna_profile_in_MAF"] = sub_mg["ModelID"].isin(dna_sequenced_models)
    mel_nocall_ids = set(mel_cr[~mel_cr["BRAF_status"].isin(["V600E", "Other BRAF"])]["ModelID"])
    gli_nocall_ids = set(gli_cr[~gli_cr["BRAF_status"].isin(["V600E", "Other BRAF"])]["ModelID"])
    print(f"\nDNA-profiled in MAF check: Melanoma no-call={len(mel_nocall_ids & dna_sequenced_models)}/{len(mel_nocall_ids)}, "
          f"Glioma no-call={len(gli_nocall_ids & dna_sequenced_models)}/{len(gli_nocall_ids)}")

    # Check MAPK driver mutations in the 15 melanoma no-call models (e.g. NRAS Q61/G12/G13, KIT, NF1 LoF)
    maf_mel_nc = maf[maf["ModelID"].isin(mel_nocall_ids) & maf["Hugo_Symbol"].isin(["BRAF", "NRAS", "KRAS", "HRAS", "NF1", "KIT", "GNAQ", "GNA11"])]
    print("Somatic MAPK/melanoma drivers in the 15 melanoma no-call models:")
    print(maf_mel_nc.groupby(["ModelID", "Hugo_Symbol"])["Protein_Change"].apply(lambda x: ";".join(x.dropna().astype(str).unique())).to_string())

    # Check ALL BRAF rows in MAF across ALL 72 glioma and 66 melanoma models!
    maf_braf_mg = maf[maf["ModelID"].isin(sub_mg["ModelID"]) & (maf["Hugo_Symbol"] == "BRAF")].copy()
    maf_braf_mg["CellLineName"] = maf_braf_mg["ModelID"].map(model_meta["CellLineName"])
    maf_braf_mg["lineage_group"] = maf_braf_mg["ModelID"].map(sub_mg.set_index("ModelID")["lineage_group"])
    print("\nALL BRAF rows in MAF in Diffuse Glioma (n=72):")
    print(maf_braf_mg[maf_braf_mg["lineage_group"] == "Glioma"][["ModelID", "CellLineName", "Hugo_Symbol", "Protein_Change", "Variant_Classification"]].to_string(index=False))
    print("\nOther BRAF rows in MAF in Melanoma (n=6):")
    mel_ot_ids = set(mel_cr[mel_cr["BRAF_status"] == "Other BRAF"]["ModelID"])
    print(maf_braf_mg[maf_braf_mg["ModelID"].isin(mel_ot_ids)][["ModelID", "CellLineName", "Hugo_Symbol", "Protein_Change", "Variant_Classification"]].to_string(index=False))

    sens_df = pd.DataFrame(sens_rows)
    sens_df.to_csv(AN / "item3_BRAF_verified_nonV600E_sensitivity.csv", index=False)
    print("\nFull Item 3 Sensitivity Summary Table:")
    print(sens_df.to_string(index=False))

    SUMMARY["item3_braf_sensitivity"] = {
        "melanoma_crispr_66_counts": mel_cr["BRAF_status"].value_counts().to_dict(),
        "glioma_crispr_72_counts": gli_cr["BRAF_status"].value_counts().to_dict(),
        "glioma_68_nonV600E_breakdown": gli_cr[gli_cr["BRAF_status"] != "V600E"]["BRAF_status"].value_counts().to_dict(),
        "glioma_68_WES_WGS_sequenced_count": int(gli_cr[gli_cr["BRAF_status"] != "V600E"]["has_WES_WGS_default_profile"].sum()),
        "glioma_other_braf_models": gli_cr[gli_cr["BRAF_status"] == "Other BRAF"][
            [c for c in ["ModelID", "CellLineName", "PatientID", "OncotreePrimaryDisease", "OncotreeSubtype", "BRAF_status", "BRAF_mutations", "GPX4"] if c in gli_cr.columns]
        ].to_dict(orient="records"),
        "melanoma_other_braf_models": mel_cr[mel_cr["BRAF_status"] == "Other BRAF"][
            [c for c in ["ModelID", "CellLineName", "PatientID", "OncotreePrimaryDisease", "OncotreeSubtype", "BRAF_status", "BRAF_mutations", "GPX4"] if c in mel_cr.columns]
        ].to_dict(orient="records"),
        "sensitivity_tests": sens_rows,
    }


# ==============================================================================
# ITEM 4: EXCLUDING SU-aGBM5 24h vs 48h VEHICLE CONTRAST
# ==============================================================================
def run_item4_su_agbm5_24h_exclusion():
    print("\n" + "=" * 80)
    print("ITEM 4: EXCLUDING SU-aGBM5 24h vs 48h VEHICLE CONTRAST")
    print("=" * 80)

    scores = pd.read_csv(VER / "lineage/independent_scores_all_transforms.csv")
    s4 = pd.read_csv(ROOT / "manuscript_update_20261123/supplement/S4_treatment_47_feature_catalog.csv")
    print("Regimes in S4 catalog:", s4["regime"].unique().tolist())
    print("Glioma conditions in independent_scores_all_transforms.csv:")
    print(scores[scores["lineage"] == "Glioma"][["model", "condition"]].drop_duplicates().to_string(index=False))

    def exact_p(a, b):
        a, b = np.asarray(a, float), np.asarray(b, float)
        z = np.r_[a, b]
        n = len(a)
        obs = abs(a.mean() - b.mean())
        null = []
        for ids in itertools.combinations(range(len(z)), n):
            mask = np.zeros(len(z), bool)
            mask[list(ids)] = True
            null.append(abs(z[mask].mean() - z[~mask].mean()))
        return float(np.mean(np.asarray(null) >= obs - 1e-12)), len(null)

    # Note:
    # 1) Primary comparison (6 melanoma DTP vs BT-40 5d + STN-49 48h + SU-aGBM5 48h):
    #    ALREADY uses SU-aGBM5 48h (matched 48h DMSO vehicle), NOT SU-aGBM5 24h!
    #    Also LOMO dropping SU-aGBM5 entirely (6 melanoma DTP vs BT-40 5d + STN-49 48h, 28 permutations)
    #    is already saved in independent_LOMO.csv — let's inspect that too!
    # 2) Original acute-style comparison (6 melanoma 48h BRAFi2D vs BT-40 5d + STN-49 24h + SU-aGBM5 24h):
    #    THIS regime used SU-aGBM5 24h (vs 48h vehicle)!
    #    Let's test:
    #      (A) Excluding SU-aGBM5 24h -> 6 melanoma 48h vs 2 time-matched vehicle glioma (BT-40 5d + STN-49 24h), C(8,6)=28 permutations!
    #      (B) Replacing SU-aGBM5 24h with time-matched SU-aGBM5 48h -> 6 melanoma 48h vs 3 time-matched vehicle glioma (BT-40 5d + STN-49 24h + SU-aGBM5 48h), C(9,6)=84 permutations!
    #      (C) 24h glioma only without SU-aGBM5 24h -> 6 melanoma 48h vs 1 glioma (STN-49 24h), C(7,6)=7 permutations!
    #      (D) Strict 48h (already in manuscript: 6 melanoma 48h vs STN-49 48h + SU-aGBM5 48h, both time-matched 48h vehicles, C(8,6)=28 permutations!)

    key_features = [
        "Master_NC_Progenitor_TFs_Receptors",
        "Master_NC_TF_only_excluding_receptors",
        "Dev_NC_SCP_Core_Human",
        "Dev_NC_SCP_Hub_Kastriti_GSE201257_Ortho",
        "Disjoint_NC_SCP_Progenitor",
        "Dev_NC_FetalMel_Belote_GSE151091",
        "GSH_Defense",
        "CellCycle_Proliferation",
        "Disjoint_CNS_NPC_RadialGlia",
        "Disjoint_CNS_OPC",
    ]

    regimes_test = {
        "Primary_DTP_vs_BT40_5d_STN49_48h_aGBM5_48h (already time-matched)": (
            ((scores.lineage == "Melanoma") & (scores.condition == "DTP"))
            | ((scores.lineage == "Glioma") & scores.condition.isin(["on_drug_5d", "BRAFi_MEKi_48h"]))
        ),
        "Primary_LOMO_drop_SUaGBM5_entirely (6 DTP vs BT40_5d + STN49_48h)": (
            ((scores.lineage == "Melanoma") & (scores.condition == "DTP"))
            | ((scores.lineage == "Glioma") & (scores.model != "SU-aGBM5") & scores.condition.isin(["on_drug_5d", "BRAFi_MEKi_48h"]))
        ),
        "Acute_Original_with_aGBM5_24h (6 Mel_48h vs BT40_5d + STN49_24h + aGBM5_24h)": (
            ((scores.lineage == "Melanoma") & (scores.condition == "BRAFi2D"))
            | ((scores.lineage == "Glioma") & scores.condition.isin(["on_drug_5d", "BRAFi_MEKi_24h"]))
        ),
        "Acute_Excl_aGBM5_24h (6 Mel_48h vs BT40_5d + STN49_24h; n=6 vs 2)": (
            ((scores.lineage == "Melanoma") & (scores.condition == "BRAFi2D"))
            | ((scores.lineage == "Glioma") & (scores.model != "SU-aGBM5") & scores.condition.isin(["on_drug_5d", "BRAFi_MEKi_24h"]))
        ),
        "Acute_Replace_aGBM5_24h_with_48h (6 Mel_48h vs BT40_5d + STN49_24h + aGBM5_48h; n=6 vs 3)": (
            ((scores.lineage == "Melanoma") & (scores.condition == "BRAFi2D"))
            | ((scores.lineage == "Glioma") & (
                ((scores.model == "BT-40") & (scores.condition == "on_drug_5d"))
                | ((scores.model == "STN-49") & (scores.condition == "BRAFi_MEKi_24h"))
                | ((scores.model == "SU-aGBM5") & (scores.condition == "BRAFi_MEKi_48h"))
            ))
        ),
        "Strict_48h_only (6 Mel_48h vs STN49_48h + aGBM5_48h; n=6 vs 2)": (
            ((scores.lineage == "Melanoma") & (scores.condition == "BRAFi2D"))
            | ((scores.lineage == "Glioma") & (scores.condition == "BRAFi_MEKi_48h"))
        ),
    }

    reg_rows = []
    for rname, mask in regimes_test.items():
        sub = scores[mask]
        for tr in ["original_log2_plus1", "common_log2_plus1", "common_log2_plus0.1", "common_log2_plus10", "common_within_sample_percentile_rank"]:
            st = sub[sub["transform"] == tr]
            for feat in sorted(st["feature"].unique()):
                g = st[st["feature"] == feat]
                a = g[g["lineage"] == "Melanoma"]["score"].to_numpy(float)
                b = g[g["lineage"] == "Glioma"]["score"].to_numpy(float)
                p_ex, n_comb = exact_p(a, b)
                nonov = bool(a.min() > b.max() or a.max() < b.min())
                reg_rows.append({
                    "regime": rname, "transform": tr, "feature": feat,
                    "n_mel": len(a), "n_gli": len(b), "n_combinations": n_comb,
                    "min_attainable_p": 1.0 / n_comb,
                    "mean_mel": float(a.mean()), "mean_gli": float(b.mean()),
                    "diff_mel_minus_gli": float(a.mean() - b.mean()),
                    "min_mel": float(a.min()), "max_mel": float(a.max()),
                    "min_gli": float(b.min()), "max_gli": float(b.max()),
                    "nonoverlap": nonov,
                    "exact_abs_mean_p": p_ex,
                })
    reg_df = pd.DataFrame(reg_rows)

    # Also compute full 47-feature catalog BH q-values for Acute_Excl_aGBM5_24h (6 vs 2) and Acute_Replace_aGBM5_24h_with_48h (6 vs 3)!
    # Load gene_deltas_original_scale.csv.gz + frozen 47 features from S4!
    s4_acute = s4[s4["regime"].str.contains("Acute", case=False, na=False)].copy()
    feat47 = s4_acute["feature"].tolist()
    print(f"Loaded {len(feat47)} catalog features from S4.")

    # Recompute exact 47-feature catalog on original scale for (A) Acute_Excl_aGBM5_24h (6 vs 2) and (B) Acute_Replace_aGBM5_24h_with_48h (6 vs 3)
    # Check where the other 21 single-gene/composite features in the 47-feature catalog come from!
    gd = pd.read_csv(VER / "lineage/gene_deltas_original_scale.csv.gz")
    orig_sc = scores[scores["transform"] == "original_log2_plus1"]
    cat_check_rows = []
    for cat_label, gli_filter in [
        ("Original_Acute_6vs3_incl_aGBM5_24h", lambda df: ((df.model == "BT-40") & (df.condition == "on_drug_5d")) | (df.model.isin(["STN-49", "SU-aGBM5"]) & (df.condition == "BRAFi_MEKi_24h"))),
        ("Acute_Excl_aGBM5_24h_6vs2", lambda df: ((df.model == "BT-40") & (df.condition == "on_drug_5d")) | ((df.model == "STN-49") & (df.condition == "BRAFi_MEKi_24h"))),
        ("Acute_Replace_aGBM5_48h_6vs3", lambda df: ((df.model == "BT-40") & (df.condition == "on_drug_5d")) | ((df.model == "STN-49") & (df.condition == "BRAFi_MEKi_24h")) | ((df.model == "SU-aGBM5") & (df.condition == "BRAFi_MEKi_48h"))),
    ]:
        # Load human_model_reciprocal_lineage_scores.csv which has all 47 features per model-condition!
        hm = pd.read_csv(ROOT / "lineage_constraint_20261112/tables/human_model_reciprocal_lineage_scores.csv")
        hm = hm.rename(columns={"model_id": "model", "condition_or_contrast": "condition"})
        mel_hm = hm[(hm["model"].isin(["M229", "M238", "M249", "M395", "M397", "SKMEL28"])) & (hm["condition"] == "BRAFi2D")]
        gli_hm = hm[gli_filter(hm)]
        tmp_cat = []
        for f in feat47:
            a = mel_hm[f].to_numpy(float)
            b = gli_hm[f].to_numpy(float)
            p_ex, n_c = exact_p(a, b)
            tmp_cat.append({
                "catalog_regime": cat_label, "feature": f,
                "n_mel": len(a), "n_gli": len(b), "n_combinations": n_c,
                "mean_mel": float(a.mean()), "mean_gli": float(b.mean()),
                "nonoverlap": bool(a.min() > b.max() or a.max() < b.min()),
                "exact_perm_p": p_ex,
            })
        tdf = pd.DataFrame(tmp_cat)
        tdf["BH_47_q"] = multipletests(tdf["exact_perm_p"], method="fdr_bh")[1]
        print(f"\n[{cat_label}] (n={tdf.n_mel.iloc[0]} vs {tdf.n_gli.iloc[0]}, C={tdf.n_combinations.iloc[0]}): "
              f"min exact P = {tdf.exact_perm_p.min():.5f}, min BH_47 q = {tdf.BH_47_q.min():.4f}, "
              f"non-overlapping features = {tdf.nonoverlap.sum()}/47")
        cat_check_rows.append(tdf)
    cat_all_df = pd.concat(cat_check_rows, ignore_index=True)
    cat_all_df.to_csv(AN / "item4_acute_47feature_catalog_excl_SUaGBM5_24h.csv", index=False)

    print("\nKey features on original_log2_plus1 & percentile_rank across SU-aGBM5 24h exclusion regimes:")
    sub_print = reg_df[reg_df["feature"].isin(key_features) & reg_df["transform"].isin(["original_log2_plus1", "common_within_sample_percentile_rank"])]
    print(sub_print[["regime", "transform", "feature", "n_mel", "n_gli", "mean_mel", "mean_gli", "nonoverlap", "exact_abs_mean_p", "min_attainable_p"]].to_string(index=False))
    reg_df.to_csv(AN / "item4_lineage_contrasts_excl_SUaGBM5_24h_all_transforms.csv", index=False)

    # 3) PyDESeq2 refit on SU-aGBM5 strictly excluding the 2 DT24 libraries (4 libraries: 2 DMSO_48h vs 2 DT48 ONLY)!
    c_agbm = pd.read_csv(VER / "count_de/aGBM5_source_rebuilt_counts.csv.gz", index_col=0)
    m_agbm = pd.read_csv(VER / "count_de/aGBM5_source_rebuilt_design.csv", index_col=0)
    print("\nSU-aGBM5 libraries in 3-group fit:", m_agbm["condition"].to_dict())

    keep_48 = m_agbm[m_agbm["condition"].isin(["control", "treat48"])].index
    # Filter >=10 counts in >=2 libraries strictly within the 4 retained 48h libraries (and also on the same 17,xxx gene set)
    raw_d = pd.read_csv(ROOT / "reanalysis_20261110/data/geo/GSM8756617_aGBM5_gene_count.csv.gz")
    cols_48 = [c for c in raw_d.columns if c.startswith("SU-aGBM5") and ("DMSO" in c or "DT48" in c)]
    mat_48 = raw_d.set_index("HGNC")[cols_48].apply(pd.to_numeric)
    mat_48.index = mat_48.index.astype(str).str.upper().map(lambda g: {"WARS": "WARS1", "FSP1": "AIFM2"}.get(g, g))
    mat_48 = mat_48.groupby(level=0).sum().astype(int)
    kept_48 = mat_48.loc[(mat_48 >= 10).sum(axis=1) >= 2]
    meta_48 = pd.DataFrame({"condition": ["control" if "DMSO" in c else "treat48" for c in kept_48.columns]}, index=kept_48.columns)

    dds48 = DeseqDataSet(counts=kept_48.T, metadata=meta_48, design="~condition", refit_cooks=True, n_cpus=1, quiet=True)
    dds48.deseq2()
    ds48 = DeseqStats(dds48, contrast=["condition", "treat48", "control"], n_cpus=1, quiet=True)
    ds48.summary()
    res48_2grp = ds48.results_df

    res48_3grp = pd.read_csv(VER / "count_de/DE_aGBM5_48h.csv.gz", index_col=0)
    de_targets = ["SLC7A11", "SLC3A2", "GPX4", "GCLC", "GCLM", "GSS", "GSR", "ACSL4", "FOXD3", "NGFR", "SOX10", "PDGFRA", "MBP", "GFAP"]
    de_comp = []
    for g in de_targets:
        r3 = res48_3grp.loc[g] if g in res48_3grp.index else None
        r2 = res48_2grp.loc[g] if g in res48_2grp.index else None
        de_comp.append({
            "gene": g,
            "lfc_3group_with_DT24": float(r3["log2FoldChange"]) if r3 is not None else np.nan,
            "padj_3group_with_DT24": float(r3["padj"]) if r3 is not None else np.nan,
            "lfc_2group_48h_only_no_DT24": float(r2["log2FoldChange"]) if r2 is not None else np.nan,
            "padj_2group_48h_only_no_DT24": float(r2["padj"]) if r2 is not None else np.nan,
        })
    de_comp_df = pd.DataFrame(de_comp)
    de_comp_df.to_csv(AN / "item4_SUaGBM5_48h_PyDESeq2_without_24h_libraries.csv", index=False)
    print("\nSU-aGBM5 48h PyDESeq2 comparison (3-group fit incl. DT24 vs strict 2-group 48h-only fit excl. DT24):")
    print(de_comp_df.to_string(index=False))

    SUMMARY["item4_su_agbm5_24h"] = {
        "primary_already_uses_48h_matched_vehicle": True,
        "acute_excl_24h_6vs2_NC_TF_rec": reg_df[
            (reg_df["regime"].str.startswith("Acute_Excl_aGBM5_24h"))
            & (reg_df["feature"] == "Master_NC_Progenitor_TFs_Receptors")
        ][["transform", "mean_mel", "mean_gli", "nonoverlap", "exact_abs_mean_p", "min_attainable_p"]].to_dict(orient="records"),
        "acute_replace_48h_6vs3_NC_TF_rec": reg_df[
            (reg_df["regime"].str.startswith("Acute_Replace_aGBM5_24h_with_48h"))
            & (reg_df["feature"] == "Master_NC_Progenitor_TFs_Receptors")
        ][["transform", "mean_mel", "mean_gli", "nonoverlap", "exact_abs_mean_p", "min_attainable_p"]].to_dict(orient="records"),
        "pydeseq2_48h_only_refit": de_comp,
    }


def main():
    run_item1_gba_audit()
    run_item2_fig1d_state_plus_braf()
    run_item3_braf_verified_sensitivity()
    run_item4_su_agbm5_24h_exclusion()
    (AN / "v6_items_1_to_4_summary.json").write_text(json.dumps(SUMMARY, indent=2), encoding="utf-8")
    print("\nSaved complete v6 Items 1-4 audit summary to:", AN / "v6_items_1_to_4_summary.json")


if __name__ == "__main__":
    main()
