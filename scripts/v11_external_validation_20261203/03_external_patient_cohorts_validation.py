"""
Step 3: External Patient Tumor Cohort Validation (TCGA, CPTAC-GBM, GLASS)
------------------------------------------------------------------------
Strictly mirrors v10 methodology:
1. Exact WHO 2021 CNS5 3-group classification applied per patient/tumor:
   - Group 3 (Non-GBM Excluded): Age < 18, IDH1/2 hotspot or clinical IDH-mut,
     or H3-3A / H3C2 K27M(K28M) / G34(G35) mutation.
   - Group 1_Mol (Molecularly Confirmed IDH-wt/H3-wt Adult GBM): Adult (or age
     not <18), IDH-wt, H3-wt, with >= 1 molecular GBM hallmark:
       TERT promoter (5'Flank/Promoter), EGFR high-level amplification (GISTIC == 2),
       or combined +7/-10 (chr7p/7q gain AND chr10p/10q loss; for CPTAC without arm-level
       table, median chr7 probe log2CNA > 0.25 & median chr10 log2CNA < -0.25).
   - Group 1_WHO (Adult IDH-wt/H3-wt + Molecular hallmark OR Histologic Grade IV GBM):
     Patient tumor cohorts include histologic necrosis/MVP (unlike cell lines); tracked
     alongside strict Group 1_Mol and Group 1+2 (all adult IDH-wt/H3-wt).
   - Group 2 (IDH-wt/H3-wt Unconfirmed): Adult IDH-wt/H3-wt lacking Grade IV histology
     and lacking documented TERTp / EGFR amp / +7/-10 (e.g., molecularly unupgraded LGG IDHwt).
2. Fixed S2 gene panels from manuscript_update_20261124/supplement/
   S2_mechanistic_and_basal_gene_sets_complete.csv (including GBA1 Entrez 2629).
3. Strict no cross-cohort pooling across different normalization platforms; donor/patient
   deduplication (1 primary/earliest sample per patient); n < 3 non-testing rule.
4. All cBioPortal REST responses cached under
   reanalysis_20261110/data/external_validation_20261203/cbioportal/.
"""

import json
import os
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
COMP_DIR = ROOT / "manuscript_update_20261203_complement"
AN_OUT = COMP_DIR / "analysis"
AN_OUT.mkdir(parents=True, exist_ok=True)
CACHE_DIR = ROOT / "reanalysis_20261110" / "data" / "external_validation_20261203" / "cbioportal"
CACHE_DIR.mkdir(parents=True, exist_ok=True)

S2_PATH = ROOT / "manuscript_update_20261124" / "supplement" / "S2_mechanistic_and_basal_gene_sets_complete.csv"
GENE_CSV = ROOT / "reanalysis_20261110" / "data" / "depmap24Q4" / "Gene.csv"

SEED = 20261203
BASE_URL = "https://www.cbioportal.org/api"
SESSION = requests.Session()
SESSION.headers.update({"Accept": "application/json", "Content-Type": "application/json"})

# Exact gene panels to evaluate across TCGA, CPTAC-GBM (mRNA + Proteomics), and GLASS
PANEL_NAMES = [
    "Pigmentation_Core5",
    "Melanin_Enzymes3",
    "Lysosome_Core4",
    "Lysosome_CLEAR_Broad",
    "Cys_GSH_Core",
    "MITF_Single",
    "MITF_Program_Orig9",
    "AXL_Single",
    "AXL_Program_Orig10",
    "FSP1_AIFM2_Single",
    "GPX4_Expr_Single",
    "CTNS_Single",
    "PUFA_Sensitizer",
    "NRF2_Disjoint",
]

# Representative chr7 / chr10 genes for CPTAC-GBM log2CNA +7/-10 when armlevel table absent
CHR7_GENES = {"EGFR": 1956, "TWIST1": 7291, "RAC1": 5879, "CDK6": 1021, "MET": 4233, "BRAF": 673}
CHR10_GENES = {"GATA3": 2625, "VIM": 7431, "PTEN": 5728, "MGMT": 4255, "FGFR2": 2263, "TCF7L2": 6934}
DRIVER_GENES = {"IDH1": 3417, "IDH2": 3418, "H3-3A": 3020, "H3C2": 8358, "TERT": 7015, "EGFR": 1956, "BRAF": 673, "CDKN2A": 1029}


def load_gene_map():
    gdf = pd.read_csv(GENE_CSV, low_memory=False)
    gdf = gdf[gdf["symbol"].notna() & gdf["entrez_id"].notna()].copy()
    gdf["entrez_id"] = gdf["entrez_id"].astype(int)
    sym2ent = dict(zip(gdf["symbol"], gdf["entrez_id"]))
    # Ensure canonical harmonizations
    sym2ent.setdefault("GBA1", 2629)
    sym2ent.setdefault("AIFM2", 84883)
    ent2sym = {}
    for sym, ent in sym2ent.items():
        if ent not in ent2sym:
            ent2sym[ent] = sym
    ent2sym[2629] = "GBA1"
    ent2sym[84883] = "AIFM2"
    return sym2ent, ent2sym


def load_panels(sym2ent):
    s2 = pd.read_csv(S2_PATH)
    panels = {}
    for pid in PANEL_NAMES:
        row = s2.loc[s2["panel_id"] == pid]
        if row.empty:
            continue
        genes = [g.strip() for g in str(row["genes"].iloc[0]).split(";") if g.strip()]
        panels[pid] = genes
    all_genes = sorted(set(g for gl in panels.values() for g in gl))
    all_entrez = sorted(set(sym2ent[g] for g in all_genes if g in sym2ent))
    return panels, all_genes, all_entrez


def fetch_cached(cache_name, method, url, payload=None, params=None):
    cpath = CACHE_DIR / cache_name
    if cpath.exists():
        with open(cpath, "r", encoding="utf-8") as fh:
            return json.load(fh)
    if method == "GET":
        resp = SESSION.get(url, params=params, timeout=60)
    else:
        resp = SESSION.post(url, json=payload, timeout=90)
    resp.raise_for_status()
    data = resp.json()
    with open(cpath, "w", encoding="utf-8") as fh:
        json.dump(data, fh)
    return data


def chunked_post(cache_prefix, url, sample_ids, extra_body, chunk_size=250):
    cpath = CACHE_DIR / f"{cache_prefix}.json"
    if cpath.exists():
        with open(cpath, "r", encoding="utf-8") as fh:
            return json.load(fh)
    out = []
    for i in range(0, len(sample_ids), chunk_size):
        chunk = sample_ids[i : i + chunk_size]
        body = dict(extra_body)
        body["sampleIds"] = chunk
        resp = SESSION.post(url, json=body, timeout=90)
        resp.raise_for_status()
        out.extend(resp.json())
    with open(cpath, "w", encoding="utf-8") as fh:
        json.dump(out, fh)
    return out


def fetch_study_bundle(study_id, panel_entrez, extra_cna_entrez, profiles):
    samples = fetch_cached(
        f"{study_id}_samples.json",
        "GET",
        f"{BASE_URL}/studies/{study_id}/samples",
        params={"pageSize": 10000},
    )
    sample_ids = [s["sampleId"] for s in samples]
    sample_to_patient = {s["sampleId"]: s["patientId"] for s in samples}

    clin_pat = fetch_cached(
        f"{study_id}_clin_patient.json",
        "GET",
        f"{BASE_URL}/studies/{study_id}/clinical-data",
        params={"clinicalDataType": "PATIENT", "pageSize": 100000},
    )
    clin_smp = fetch_cached(
        f"{study_id}_clin_sample.json",
        "GET",
        f"{BASE_URL}/studies/{study_id}/clinical-data",
        params={"clinicalDataType": "SAMPLE", "pageSize": 100000},
    )

    pat_df = pd.DataFrame(clin_pat)
    if not pat_df.empty:
        pat_wide = pat_df.pivot_table(index="patientId", columns="clinicalAttributeId", values="value", aggfunc="first")
    else:
        pat_wide = pd.DataFrame(index=sorted(set(sample_to_patient.values())))

    smp_df = pd.DataFrame(clin_smp)
    if not smp_df.empty:
        smp_wide = smp_df.pivot_table(index="sampleId", columns="clinicalAttributeId", values="value", aggfunc="first")
    else:
        smp_wide = pd.DataFrame(index=sample_ids)

    meta = pd.DataFrame({"sampleId": sample_ids, "patientId": [sample_to_patient[s] for s in sample_ids]}).set_index("sampleId")
    meta = meta.join(smp_wide, how="left")
    for col in pat_wide.columns:
        if col not in meta.columns:
            meta[col] = meta["patientId"].map(pat_wide[col])
        else:
            meta[col] = meta[col].fillna(meta["patientId"].map(pat_wide[col]))

    # Check sequenced sample list to distinguish true wildtype vs unsequenced
    seq_list_id = profiles.get("seq_list")
    seq_ids = set()
    if seq_list_id:
        try:
            sl_data = fetch_cached(
                f"{study_id}_seq_list.json",
                "GET",
                f"{BASE_URL}/sample-lists/{seq_list_id}",
            )
            seq_ids = set(sl_data.get("sampleIds", []))
        except Exception:
            seq_ids = set()
    meta["is_sequenced_cohort"] = meta.index.isin(seq_ids) if seq_ids else False

    muts = chunked_post(
        f"{study_id}_muts_drivers",
        f"{BASE_URL}/molecular-profiles/{profiles['mut']}/mutations/fetch",
        sample_ids,
        {"entrezGeneIds": sorted(DRIVER_GENES.values())},
    )

    gistic = []
    if profiles.get("gistic"):
        gistic = chunked_post(
            f"{study_id}_gistic_drivers",
            f"{BASE_URL}/molecular-profiles/{profiles['gistic']}/molecular-data/fetch",
            sample_ids,
            {"entrezGeneIds": sorted(set(extra_cna_entrez) | {1956, 1029, 5728})},
        )

    log2cna = []
    if profiles.get("log2cna"):
        log2cna = chunked_post(
            f"{study_id}_log2cna_chr7_10",
            f"{BASE_URL}/molecular-profiles/{profiles['log2cna']}/molecular-data/fetch",
            sample_ids,
            {"entrezGeneIds": sorted(set(extra_cna_entrez))},
        )

    arms = []
    if profiles.get("arm"):
        arms = chunked_post(
            f"{study_id}_armlevel",
            f"{BASE_URL}/generic_assay_data/{profiles['arm']}/fetch",
            sample_ids,
            {},
        )

    mrna = chunked_post(
        f"{study_id}_mrna_panels_v2",
        f"{BASE_URL}/molecular-profiles/{profiles['mrna']}/molecular-data/fetch",
        sample_ids,
        {"entrezGeneIds": panel_entrez},
    )

    prot = []
    if profiles.get("prot"):
        prot = chunked_post(
            f"{study_id}_prot_panels_v2",
            f"{BASE_URL}/molecular-profiles/{profiles['prot']}/molecular-data/fetch",
            sample_ids,
            {"entrezGeneIds": panel_entrez},
        )

    return meta, muts, gistic, log2cna, arms, mrna, prot


def mol_list_to_df(rows, ent2sym, value_col="value"):
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    df["symbol"] = df["entrezGeneId"].map(ent2sym)
    df = df[df["symbol"].notna()].copy()
    df[value_col] = pd.to_numeric(df[value_col], errors="coerce")
    return df.pivot_table(index="sampleId", columns="symbol", values=value_col, aggfunc="mean")


def arm_list_to_df(rows):
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows)
    return df.pivot_table(index="sampleId", columns="stableId", values="value", aggfunc="first")


def score_panels(expr_df, panels, do_log2p1=False):
    if expr_df.empty:
        return pd.DataFrame(index=expr_df.index)
    mat = expr_df.copy()
    if do_log2p1:
        mat = np.log2(mat.clip(lower=0.0) + 1.0)
    sc = pd.DataFrame(index=mat.index)
    for pid, genes in panels.items():
        avail = [g for g in genes if g in mat.columns]
        if not avail:
            sc[pid] = np.nan
        elif len(avail) == 1:
            sc[pid] = mat[avail[0]]
        else:
            sc[pid] = mat[avail].mean(axis=1)
    if "AXL_Program_Orig10" in sc.columns and "MITF_Program_Orig9" in sc.columns:
        sc["AXL_minus_MITF_Orig"] = sc["AXL_Program_Orig10"] - sc["MITF_Program_Orig9"]
    return sc


def classify_glioma_cohort(cohort_name, meta, muts, gistic_df, log2_df, arm_df):
    out = meta.copy()
    out["cohort"] = cohort_name

    # Parse age
    age_col = "AGE_AT_DX" if "AGE_AT_DX" in out.columns else ("AGE" if "AGE" in out.columns else None)
    out["age_years"] = pd.to_numeric(out[age_col], errors="coerce") if age_col else np.nan

    # Parse mutations per sample
    mut_df = pd.DataFrame(muts) if muts else pd.DataFrame(columns=["sampleId", "entrezGeneId", "proteinChange", "mutationType"])
    idh_hot = set()
    h3_hot = set()
    tert_prom = set()
    braf_v600e = set()
    braf_other = set()
    braf_changes = {}

    if not mut_df.empty:
        for _, r in mut_df.iterrows():
            sid = r["sampleId"]
            ent = int(r["entrezGeneId"])
            pch = str(r.get("proteinChange") or "")
            mtype = str(r.get("mutationType") or "")
            if ent == 3417 and pch.startswith("R132"):
                idh_hot.add(sid)
            elif ent == 3418 and (pch.startswith("R140") or pch.startswith("R172")):
                idh_hot.add(sid)
            elif ent in (3020, 8358) and any(pch.startswith(x) for x in ("K27", "K28", "G34", "G35")):
                h3_hot.add(sid)
            elif ent == 7015 and ("Promoter" in pch or "5'Flank" in mtype):
                tert_prom.add(sid)
            elif ent == 673:
                braf_changes.setdefault(sid, []).append(pch or mtype)
                if pch == "V600E":
                    braf_v600e.add(sid)
                else:
                    braf_other.add(sid)

    out["IDH_mut_WES"] = out.index.isin(idh_hot)
    out["H3_mut_WES"] = out.index.isin(h3_hot)
    out["TERTp_mut"] = out.index.isin(tert_prom)
    out["BRAF_V600E"] = out.index.isin(braf_v600e)
    out["BRAF_other"] = out.index.isin(braf_other) & (~out["BRAF_V600E"])
    out["BRAF_changes"] = out.index.to_series().map(lambda s: ";".join(sorted(set(braf_changes.get(s, [])))))

    # Clinical IDH / 1p19q / Histology checks
    clin_idh_mut = pd.Series(False, index=out.index)
    clin_idh_tested = pd.Series(False, index=out.index)
    if "SUBTYPE" in out.columns:
        st_s = out["SUBTYPE"].astype(str)
        clin_idh_mut |= st_s.str.contains("IDHmut", case=False, na=False)
        clin_idh_tested |= out["SUBTYPE"].notna() & st_s.str.contains("IDH", case=False, na=False)
    if "IDH_STATUS" in out.columns:
        ist = out["IDH_STATUS"].astype(str).str.upper()
        clin_idh_mut |= ist.eq("IDHMUT")
        clin_idh_tested |= out["IDH_STATUS"].notna() & ist.isin(["IDHWT", "IDHMUT"])
    if "WHO_CLASSIFICATION" in out.columns:
        wc = out["WHO_CLASSIFICATION"].astype(str)
        clin_idh_mut |= wc.str.contains("IDH-mutant", case=False, na=False)
        clin_idh_tested |= out["WHO_CLASSIFICATION"].notna() & wc.str.contains("IDH-", case=False, na=False)

    clin_codel = pd.Series(False, index=out.index)
    if "1P19Q_STATUS" in out.columns:
        clin_codel |= out["1P19Q_STATUS"].astype(str).str.lower().eq("codel")
    if "SUBTYPE" in out.columns:
        clin_codel |= out["SUBTYPE"].astype(str).str.contains("non-codel", case=False, na=False).eq(False) & out["SUBTYPE"].astype(str).str.contains("codel", case=False, na=False)

    out["IDH_mut_any"] = out["IDH_mut_WES"] | clin_idh_mut
    out["IDH_confirmed_tested"] = out.get("is_sequenced_cohort", pd.Series(False, index=out.index)) | clin_idh_tested | out["IDH_mut_WES"]
    out["codel_1p19q"] = clin_codel

    # Histologic Grade IV / GBM check
    is_hist_gbm = pd.Series(False, index=out.index)
    if "study_tag" in out.columns:
        is_hist_gbm |= out["study_tag"].eq("GBM")
    if "CANCER_TYPE_DETAILED" in out.columns:
        is_hist_gbm |= out["CANCER_TYPE_DETAILED"].astype(str).str.contains("Glioblastoma", case=False, na=False)
    if "HISTOLOGY" in out.columns:
        is_hist_gbm |= out["HISTOLOGY"].astype(str).str.contains("Glioblastoma", case=False, na=False)
    if "GRADE" in out.columns:
        is_hist_gbm |= out["GRADE"].astype(str).isin(["IV", "G4", "4"])
    out["is_hist_GBM"] = is_hist_gbm

    # EGFR amp & CDKN2A homdel (safe index->series mapping)
    if not gistic_df.empty and "EGFR" in gistic_df.columns:
        out["EGFR_amp"] = out.index.to_series().map(gistic_df["EGFR"]).eq(2).fillna(False).astype(bool)
    else:
        out["EGFR_amp"] = False
    if not gistic_df.empty and "CDKN2A" in gistic_df.columns:
        out["CDKN2A_homdel"] = out.index.to_series().map(gistic_df["CDKN2A"]).eq(-2).fillna(False).astype(bool)
    else:
        out["CDKN2A_homdel"] = False

    # +7 / -10
    if not arm_df.empty and {"7p_status", "7q_status", "10p_status", "10q_status"}.issubset(arm_df.columns):
        chr7_gain = (arm_df["7p_status"] == "Gain") & (arm_df["7q_status"] == "Gain")
        chr10_loss = (arm_df["10p_status"] == "Loss") & (arm_df["10q_status"] == "Loss")
        plus7_minus10 = chr7_gain & chr10_loss
        out["plus7_minus10"] = out.index.to_series().map(plus7_minus10).fillna(False).astype(bool)
    elif not log2_df.empty:
        c7_cols = [c for c in CHR7_GENES if c in log2_df.columns]
        c10_cols = [c for c in CHR10_GENES if c in log2_df.columns]
        c7_med = log2_df[c7_cols].median(axis=1) if c7_cols else pd.Series(np.nan, index=log2_df.index)
        c10_med = log2_df[c10_cols].median(axis=1) if c10_cols else pd.Series(np.nan, index=log2_df.index)
        plus7_minus10 = (c7_med > 0.25) & (c10_med < -0.25)
        out["plus7_minus10"] = out.index.to_series().map(plus7_minus10).fillna(False).astype(bool)
    else:
        out["plus7_minus10"] = False

    out["has_mol_GBM_hallmark"] = out["TERTp_mut"] | out["EGFR_amp"] | out["plus7_minus10"]
    out["is_pediatric"] = out["age_years"].notna() & (out["age_years"] < 18.0)

    # Strict 3-group classification
    grp_mol = []
    grp_mol_strict_adult = []
    grp_who = []
    reasons = []
    for _, r in out.iterrows():
        if r["is_pediatric"] or r["IDH_mut_any"] or r["H3_mut_WES"] or r["codel_1p19q"]:
            why = []
            if r["is_pediatric"]:
                why.append(f"Pediatric({r['age_years']:.0f}Y)")
            if r["IDH_mut_any"]:
                why.append("IDH_mut")
            if r["H3_mut_WES"]:
                why.append("H3_mut")
            if r["codel_1p19q"]:
                why.append("1p19q_codel")
            grp_mol.append("Group3_NonGBM")
            grp_mol_strict_adult.append("Group3_NonGBM")
            grp_who.append("Group3_NonGBM")
            reasons.append(";".join(why))
        elif not r["IDH_confirmed_tested"]:
            grp_mol.append("Group2_Unconfirmed")
            grp_mol_strict_adult.append("Group2_Unconfirmed")
            grp_who.append("Group2_Unconfirmed")
            reasons.append("IDH_status_unconfirmed")
        else:
            age_ok = pd.notna(r["age_years"]) and (r["age_years"] >= 18.0)
            if r["has_mol_GBM_hallmark"]:
                grp_mol.append("Group1_MolGBM")
                grp_mol_strict_adult.append("Group1_MolGBM" if age_ok else "Group2_Unconfirmed")
                grp_who.append("Group1_WHO2021_GBM")
                reasons.append("Adult_IDHwt_H3wt_MolHallmark" if age_ok else "AgeUnrec_IDHwt_H3wt_MolHallmark")
            elif r["is_hist_GBM"]:
                grp_mol.append("Group2_Unconfirmed")
                grp_mol_strict_adult.append("Group2_Unconfirmed")
                grp_who.append("Group1_WHO2021_GBM")
                reasons.append("Adult_IDHwt_H3wt_HistGBM_NoDocMolHallmark")
            else:
                grp_mol.append("Group2_Unconfirmed")
                grp_mol_strict_adult.append("Group2_Unconfirmed")
                grp_who.append("Group2_Unconfirmed")
                reasons.append("Adult_IDHwt_H3wt_Unconfirmed")

    out["WHO2021_Mol_Group"] = grp_mol
    out["WHO2021_Mol_Group_StrictAdult"] = grp_mol_strict_adult
    out["WHO2021_Full_Group"] = grp_who
    out["WHO2021_Reason"] = reasons
    return out


def hl_and_boot(a, b, n_boot=3000):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    hl = float(np.median(a[:, None] - b[None, :]))
    rng = np.random.default_rng(SEED)
    boots = np.empty(n_boot, dtype=float)
    for k in range(n_boot):
        ba = a[rng.integers(0, len(a), len(a))]
        bb = b[rng.integers(0, len(b), len(b))]
        boots[k] = np.median(ba[:, None] - bb[None, :])
    return hl, float(np.quantile(boots, 0.025)), float(np.quantile(boots, 0.975))


def compare_two_groups(cohort, analysis, label_a, vals_a, label_b, vals_b, feature):
    a = np.asarray(vals_a, dtype=float)
    b = np.asarray(vals_b, dtype=float)
    a = a[~np.isnan(a)]
    b = b[~np.isnan(b)]
    row = {
        "cohort": cohort,
        "analysis": analysis,
        "feature": feature,
        "group_a": label_a,
        "n_a": len(a),
        "med_a": float(np.median(a)) if len(a) > 0 else np.nan,
        "q25_a": float(np.quantile(a, 0.25)) if len(a) > 0 else np.nan,
        "q75_a": float(np.quantile(a, 0.75)) if len(a) > 0 else np.nan,
        "group_b": label_b,
        "n_b": len(b),
        "med_b": float(np.median(b)) if len(b) > 0 else np.nan,
        "q25_b": float(np.quantile(b, 0.25)) if len(b) > 0 else np.nan,
        "q75_b": float(np.quantile(b, 0.75)) if len(b) > 0 else np.nan,
    }
    if len(a) >= 3 and len(b) >= 3:
        hl, lo, hi = hl_and_boot(a, b)
        row.update({
            "HL_a_minus_b": hl,
            "HL_CI_low": lo,
            "HL_CI_high": hi,
            "MW_p": float(stats.mannwhitneyu(a, b).pvalue),
            "test_status": "tested",
        })
    else:
        row.update({
            "HL_a_minus_b": float(np.median(a) - np.median(b)) if (len(a) > 0 and len(b) > 0) else np.nan,
            "HL_CI_low": np.nan,
            "HL_CI_high": np.nan,
            "MW_p": np.nan,
            "test_status": "n<3 not tested",
        })
    return row


def main():
    sym2ent, ent2sym = load_gene_map()
    panels, all_genes, panel_entrez = load_panels(sym2ent)
    print(f"Loaded {len(panels)} panels ({len(all_genes)} unique genes -> {len(panel_entrez)} Entrez IDs)")

    # 1. Fetch TCGA GBM + LGG (combined TCGA Diffuse Glioma under PanCan Atlas RSEMv2)
    extra_tcga = [1956, 1029, 5728]
    meta_gbm, muts_gbm, gis_gbm, _, arm_gbm, mrna_gbm, _ = fetch_study_bundle(
        "gbm_tcga_pan_can_atlas_2018", panel_entrez, extra_tcga,
        {"mut": "gbm_tcga_pan_can_atlas_2018_mutations",
         "gistic": "gbm_tcga_pan_can_atlas_2018_gistic",
         "arm": "gbm_tcga_pan_can_atlas_2018_armlevel_cna",
         "mrna": "gbm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna",
         "seq_list": "gbm_tcga_pan_can_atlas_2018_cnaseq"},
    )
    meta_gbm["study_tag"] = "GBM"

    meta_lgg, muts_lgg, gis_lgg, _, arm_lgg, mrna_lgg, _ = fetch_study_bundle(
        "lgg_tcga_pan_can_atlas_2018", panel_entrez, extra_tcga,
        {"mut": "lgg_tcga_pan_can_atlas_2018_mutations",
         "gistic": "lgg_tcga_pan_can_atlas_2018_gistic",
         "arm": "lgg_tcga_pan_can_atlas_2018_armlevel_cna",
         "mrna": "lgg_tcga_pan_can_atlas_2018_rna_seq_v2_mrna",
         "seq_list": "lgg_tcga_pan_can_atlas_2018_cnaseq"},
    )
    meta_lgg["study_tag"] = "LGG"

    tcga_meta = pd.concat([meta_gbm, meta_lgg], axis=0)
    tcga_gistic = pd.concat([mol_list_to_df(gis_gbm, ent2sym), mol_list_to_df(gis_lgg, ent2sym)], axis=0)
    tcga_arm = pd.concat([arm_list_to_df(arm_gbm), arm_list_to_df(arm_lgg)], axis=0)
    tcga_expr = pd.concat([mol_list_to_df(mrna_gbm, ent2sym), mol_list_to_df(mrna_lgg, ent2sym)], axis=0)
    tcga_cls = classify_glioma_cohort("TCGA_DiffuseGlioma", tcga_meta, muts_gbm + muts_lgg, tcga_gistic, pd.DataFrame(), tcga_arm)
    tcga_sc = score_panels(tcga_expr, panels, do_log2p1=True)
    tcga_full = tcga_cls.join(tcga_sc, how="left")
    tcga_full["has_RNA"] = tcga_full["Pigmentation_Core5"].notna()
    # Deduplicate 1 sample per patient (prioritize sequenced RNA + Primary)
    tcga_full = tcga_full.sort_values(["has_RNA", "SAMPLE_TYPE"], ascending=[False, True])
    tcga_pat = tcga_full[~tcga_full["patientId"].duplicated(keep="first")].copy()

    # 2. Fetch TCGA SKCM (same PanCan Atlas RSEMv2 normalization -> direct cross-lineage comparator)
    meta_skcm, muts_skcm, _, _, _, mrna_skcm, _ = fetch_study_bundle(
        "skcm_tcga_pan_can_atlas_2018", panel_entrez, [673],
        {"mut": "skcm_tcga_pan_can_atlas_2018_mutations",
         "mrna": "skcm_tcga_pan_can_atlas_2018_rna_seq_v2_mrna"},
    )
    skcm_mut_df = pd.DataFrame(muts_skcm)
    skcm_v600e = set(skcm_mut_df.loc[(skcm_mut_df["entrezGeneId"] == 673) & (skcm_mut_df["proteinChange"] == "V600E"), "sampleId"])
    skcm_other = set(skcm_mut_df.loc[(skcm_mut_df["entrezGeneId"] == 673) & (skcm_mut_df["proteinChange"] != "V600E"), "sampleId"])
    meta_skcm["BRAF_V600E"] = meta_skcm.index.isin(skcm_v600e)
    meta_skcm["BRAF_other"] = meta_skcm.index.isin(skcm_other) & (~meta_skcm["BRAF_V600E"])
    meta_skcm["age_years"] = pd.to_numeric(meta_skcm.get("AGE"), errors="coerce")
    skcm_expr = mol_list_to_df(mrna_skcm, ent2sym)
    skcm_sc = score_panels(skcm_expr, panels, do_log2p1=True)
    skcm_full = meta_skcm.join(skcm_sc, how="left")
    skcm_full["has_RNA"] = skcm_full["Pigmentation_Core5"].notna()
    skcm_full = skcm_full.sort_values(["has_RNA", "SAMPLE_TYPE"], ascending=[False, False])
    skcm_pat = skcm_full[~skcm_full["patientId"].duplicated(keep="first")].copy()
    # Keep adult or age-unrecorded SKCM for strict adult parity (also check if pediatric affects anything)
    skcm_pat_adult = skcm_pat[~(skcm_pat["age_years"].notna() & (skcm_pat["age_years"] < 18.0))].copy()

    # 3. Fetch CPTAC-GBM (RNA + MS Proteomics)
    extra_cptac = sorted(set(CHR7_GENES.values()) | set(CHR10_GENES.values()) | {1956, 1029})
    meta_cp, muts_cp, gis_cp, log2_cp, _, mrna_cp, prot_cp = fetch_study_bundle(
        "gbm_cptac_2021", panel_entrez, extra_cptac,
        {"mut": "gbm_cptac_2021_mutations",
         "gistic": "gbm_cptac_2021_gistic",
         "log2cna": "gbm_cptac_2021_log2CNA",
         "mrna": "gbm_cptac_2021_mrna",
         "prot": "gbm_cptac_2021_protein_quantification",
         "seq_list": "gbm_cptac_2021_cnaseq"},
    )
    meta_cp["study_tag"] = "GBM"
    cp_cls = classify_glioma_cohort(
        "CPTAC_GBM", meta_cp, muts_cp,
        mol_list_to_df(gis_cp, ent2sym),
        mol_list_to_df(log2_cp, ent2sym),
        pd.DataFrame(),
    )
    cp_rna_sc = score_panels(mol_list_to_df(mrna_cp, ent2sym), panels, do_log2p1=True)
    cp_prot_df = mol_list_to_df(prot_cp, ent2sym)
    cp_prot_sc = score_panels(cp_prot_df, panels, do_log2p1=False)
    cp_full = cp_cls.join(cp_rna_sc, how="left").join(cp_prot_sc, rsuffix="_PROT", how="left")
    cp_full["has_RNA"] = cp_full["Pigmentation_Core5"].notna()
    cp_pat = cp_full[~cp_full["patientId"].duplicated(keep="first")].copy()

    # 4. Fetch GLASS (difg_glass_2019: primary / initial tumors deduplicated)
    meta_gl, muts_gl, _, _, arm_gl, mrna_gl, _ = fetch_study_bundle(
        "difg_glass_2019", panel_entrez, [1956],
        {"mut": "difg_glass_2019_mutations",
         "arm": "difg_glass_2019_armlevel_cna",
         "mrna": "difg_glass_2019_rna_seq_mrna",
         "seq_list": "difg_glass_2019_sequenced"},
    )
    meta_gl["study_tag"] = np.where(meta_gl["HISTOLOGY"].astype(str).eq("Glioblastoma"), "GBM", "LGG")
    gl_cls = classify_glioma_cohort("GLASS_DiffuseGlioma", meta_gl, muts_gl, pd.DataFrame(), pd.DataFrame(), arm_list_to_df(arm_gl))
    gl_expr = mol_list_to_df(mrna_gl, ent2sym)
    gl_max = gl_expr.max().max() if not gl_expr.empty else 0.0
    gl_sc = score_panels(gl_expr, panels, do_log2p1=(gl_max > 50.0))
    gl_full = gl_cls.join(gl_sc, how="left")
    gl_full["has_RNA"] = gl_full["Pigmentation_Core5"].notna()
    # Keep earliest/primary specimen per patient when RNA available
    gl_full["is_primary"] = gl_full["SAMPLE_TYPE"].astype(str).str.contains("Primary", case=False, na=False)
    gl_full = gl_full.sort_values(["has_RNA", "is_primary"], ascending=[False, False])
    gl_pat = gl_full[~gl_full["patientId"].duplicated(keep="first")].copy()

    # --------------------------------------------------------------------------
    # A. Patient-Cohort WHO 2021 Classification Census
    # --------------------------------------------------------------------------
    census_rows = []
    for cname, df_c in [("TCGA_DiffuseGlioma", tcga_pat), ("CPTAC_GBM", cp_pat), ("GLASS_DiffuseGlioma", gl_pat)]:
        for gmol in ["Group1_MolGBM", "Group2_Unconfirmed", "Group3_NonGBM"]:
            sub = df_c[df_c["WHO2021_Mol_Group"] == gmol]
            sub_rna = sub[sub["has_RNA"]]
            sub_strict = df_c[(df_c["WHO2021_Mol_Group_StrictAdult"] == gmol) & df_c["has_RNA"]]
            census_rows.append({
                "cohort": cname,
                "WHO2021_Mol_Group": gmol,
                "n_patients_total": len(sub),
                "n_patients_with_RNA": int(sub["has_RNA"].sum()),
                "n_StrictAdult_with_RNA": int(len(sub_strict)),
                "n_age_NaN_with_RNA": int(sub_rna["age_years"].isna().sum()),
                "n_BRAF_V600E_total": int(sub["BRAF_V600E"].sum()),
                "n_BRAF_V600E_with_RNA": int((sub["BRAF_V600E"] & sub["has_RNA"]).sum()),
                "n_Group1_WHO_incl_HistGBM": int((sub["WHO2021_Full_Group"] == "Group1_WHO2021_GBM").sum()),
            })
    census_df = pd.DataFrame(census_rows)
    census_df.to_csv(AN_OUT / "03a_PatientCohort_WHO2021_Census.csv", index=False)

    # Save exact list of all BRAF V600E patient tumors across TCGA, CPTAC-GBM, and GLASS
    v600e_list = []
    for cname, df_c in [("TCGA_DiffuseGlioma", tcga_pat), ("CPTAC_GBM", cp_pat), ("GLASS_DiffuseGlioma", gl_pat)]:
        sub = df_c[df_c["BRAF_V600E"]].copy()
        cols = ["patientId", "age_years", "study_tag", "WHO2021_Mol_Group", "WHO2021_Mol_Group_StrictAdult",
                "WHO2021_Full_Group", "WHO2021_Reason", "IDH_mut_any", "H3_mut_WES", "TERTp_mut",
                "EGFR_amp", "plus7_minus10", "CDKN2A_homdel", "has_RNA", "Pigmentation_Core5",
                "Melanin_Enzymes3", "Lysosome_Core4", "Cys_GSH_Core", "FSP1_AIFM2_Single",
                "GPX4_Expr_Single", "MITF_Single", "AXL_minus_MITF_Orig"]
        for c in cols:
            if c not in sub.columns:
                sub[c] = np.nan
        sub["sampleId"] = sub.index
        sub["cohort"] = cname
        v600e_list.append(sub[["cohort", "sampleId"] + cols])
    v600e_patients = pd.concat(v600e_list, axis=0)
    v600e_patients.to_csv(AN_OUT / "03b_Patient_BRAF_V600E_Glioma_Registry.csv", index=False)

    # --------------------------------------------------------------------------
    # B. Within-Platform Cross-Lineage & Within-Cohort Comparisons
    # --------------------------------------------------------------------------
    comp_rows = []
    feats = ["Pigmentation_Core5", "Melanin_Enzymes3", "Lysosome_Core4", "Lysosome_CLEAR_Broad",
             "Cys_GSH_Core", "FSP1_AIFM2_Single", "GPX4_Expr_Single", "CTNS_Single", "MITF_Single", "AXL_minus_MITF_Orig"]

    # 1. TCGA: Group1 MolGBM vs Adult TCGA SKCM (all) & SKCM BRAF V600E & Glioma Group1 BRAF V600E
    tcga_g1_rna = tcga_pat[(tcga_pat["WHO2021_Mol_Group"] == "Group1_MolGBM") & tcga_pat["has_RNA"]]
    tcga_g1_strict = tcga_pat[(tcga_pat["WHO2021_Mol_Group_StrictAdult"] == "Group1_MolGBM") & tcga_pat["has_RNA"]]
    tcga_g1who_rna = tcga_pat[(tcga_pat["WHO2021_Full_Group"] == "Group1_WHO2021_GBM") & tcga_pat["has_RNA"]]
    tcga_g12_rna = tcga_pat[tcga_pat["WHO2021_Mol_Group"].isin(["Group1_MolGBM", "Group2_Unconfirmed"]) & tcga_pat["has_RNA"]]
    skcm_rna = skcm_pat_adult[skcm_pat_adult["has_RNA"]]
    skcm_v600e_rna = skcm_rna[skcm_rna["BRAF_V600E"]]
    skcm_nonv600e_rna = skcm_rna[~skcm_rna["BRAF_V600E"]]
    tcga_g1_v600e = tcga_g1_rna[tcga_g1_rna["BRAF_V600E"]]
    tcga_g1_nonv600e = tcga_g1_rna[~tcga_g1_rna["BRAF_V600E"]]

    for f in feats:
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1 vs Adult_SKCM_All", "MolGBM_Group1", tcga_g1_rna[f], "SKCM_All", skcm_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1_StrictAdult vs Adult_SKCM_All", "MolGBM_StrictAdult", tcga_g1_strict[f], "SKCM_All", skcm_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1_WHO vs Adult_SKCM_All", "MolGBM_WHO", tcga_g1who_rna[f], "SKCM_All", skcm_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "Glioma_Group12 vs Adult_SKCM_All", "Glioma_G12", tcga_g12_rna[f], "SKCM_All", skcm_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1 vs SKCM_BRAF_V600E", "MolGBM_Group1", tcga_g1_rna[f], "SKCM_V600E", skcm_v600e_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "Within_SKCM_V600E_vs_nonV600E", "SKCM_V600E", skcm_v600e_rna[f], "SKCM_nonV600E", skcm_nonv600e_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "Within_MolGBM_V600E_vs_nonV600E", "MolGBM_V600E", tcga_g1_v600e[f], "MolGBM_nonV600E", tcga_g1_nonv600e[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "V600E_Only_MolGBM_vs_SKCM", "MolGBM_V600E", tcga_g1_v600e[f], "SKCM_V600E", skcm_v600e_rna[f], f))

    # 2. CPTAC-GBM: Group 1 BRAF V600E vs BRAF non-V600E (BOTH mRNA AND MS Proteomics + Path-Review Sensitivity!)
    cp_g1 = cp_pat[(cp_pat["WHO2021_Mol_Group"] == "Group1_MolGBM") & cp_pat["has_RNA"]]
    pass_mask = pd.Series(True, index=cp_g1.index)
    if "EXPERT_PATH_REVIEW" in cp_g1.columns:
        pass_mask &= ~cp_g1["EXPERT_PATH_REVIEW"].astype(str).str.upper().eq("FAIL")
    if "EXCLUDED_IN_DOWNSTREAM_ANALYSIS" in cp_g1.columns:
        pass_mask &= ~cp_g1["EXCLUDED_IN_DOWNSTREAM_ANALYSIS"].astype(str).str.upper().eq("YES")
    cp_g1_pass = cp_g1[pass_mask]
    cp_v6 = cp_g1[cp_g1["BRAF_V600E"]]
    cp_nv6 = cp_g1[~cp_g1["BRAF_V600E"]]
    cp_v6_pass = cp_g1_pass[cp_g1_pass["BRAF_V600E"]]
    cp_nv6_pass = cp_g1_pass[~cp_g1_pass["BRAF_V600E"]]
    for f in feats:
        comp_rows.append(compare_two_groups("CPTAC_GBM_mRNA", "Within_MolGBM_V600E_vs_nonV600E", "CPTAC_MolGBM_V600E", cp_v6[f], "CPTAC_MolGBM_nonV600E", cp_nv6[f], f))
        comp_rows.append(compare_two_groups("CPTAC_GBM_mRNA_PathPass", "Within_MolGBM_V600E_vs_nonV600E_PathPass", "CPTAC_MolGBM_V600E_Pass", cp_v6_pass[f], "CPTAC_MolGBM_nonV600E_Pass", cp_nv6_pass[f], f))
        pf = f"{f}_PROT"
        if pf in cp_g1.columns:
            comp_rows.append(compare_two_groups("CPTAC_GBM_MS_Proteomics", "Within_MolGBM_V600E_vs_nonV600E", "CPTAC_MolGBM_V600E", cp_v6[pf], "CPTAC_MolGBM_nonV600E", cp_nv6[pf], f))
            comp_rows.append(compare_two_groups("CPTAC_GBM_MS_Proteomics_PathPass", "Within_MolGBM_V600E_vs_nonV600E_PathPass", "CPTAC_MolGBM_V600E_Pass", cp_v6_pass[pf], "CPTAC_MolGBM_nonV600E_Pass", cp_nv6_pass[pf], f))

    # 3. GLASS: Group 1 vs Group 3 (IDH-mut) and within-Group1 V600E if available
    gl_g1 = gl_pat[(gl_pat["WHO2021_Mol_Group"] == "Group1_MolGBM") & gl_pat["has_RNA"]]
    gl_g3 = gl_pat[(gl_pat["WHO2021_Mol_Group"] == "Group3_NonGBM") & gl_pat["has_RNA"]]
    for f in feats:
        comp_rows.append(compare_two_groups("GLASS_RNA", "MolGBM_Group1 vs IDH_H3_mut_Group3", "GLASS_Group1_MolGBM", gl_g1[f], "GLASS_Group3_NonGBM", gl_g3[f], f))

    comp_df = pd.DataFrame(comp_rows)
    comp_df.to_csv(AN_OUT / "03c_PatientCohort_Lineage_and_BRAF_Comparisons.csv", index=False)

    # --------------------------------------------------------------------------
    # C. Within-Cohort Spearman Correlations & CPTAC mRNA-vs-Proteomics Concordance
    # --------------------------------------------------------------------------
    corr_rows = []
    cohort_sets = [
        ("TCGA_SKCM_Adult_RNA", skcm_rna, ""),
        ("TCGA_SKCM_V600E_RNA", skcm_v600e_rna, ""),
        ("TCGA_MolGBM_Group1_RNA", tcga_g1_rna, ""),
        ("CPTAC_MolGBM_Group1_RNA", cp_g1, ""),
        ("CPTAC_MolGBM_Group1_Proteomics", cp_g1, "_PROT"),
        ("GLASS_MolGBM_Group1_RNA", gl_g1, ""),
    ]
    pairs = [
        ("Pigmentation_Core5", "AXL_minus_MITF_Orig"),
        ("Pigmentation_Core5", "MITF_Single"),
        ("Pigmentation_Core5", "Lysosome_Core4"),
        ("Lysosome_Core4", "Cys_GSH_Core"),
        ("Lysosome_Core4", "FSP1_AIFM2_Single"),
        ("Lysosome_Core4", "GPX4_Expr_Single"),
        ("Cys_GSH_Core", "GPX4_Expr_Single"),
        ("Cys_GSH_Core", "FSP1_AIFM2_Single"),
        ("AXL_minus_MITF_Orig", "Cys_GSH_Core"),
        ("AXL_minus_MITF_Orig", "FSP1_AIFM2_Single"),
    ]
    for cname, df_c, suf in cohort_sets:
        for fx, fy in pairs:
            cx, cy = f"{fx}{suf}", f"{fy}{suf}"
            if cx not in df_c.columns or cy not in df_c.columns:
                continue
            sub = df_c[[cx, cy]].dropna()
            if len(sub) < 5:
                continue
            rho, pv = stats.spearmanr(sub[cx], sub[cy])
            corr_rows.append({"cohort": cname, "x": fx, "y": fy, "n": len(sub), "spearman_rho": float(rho), "p": float(pv)})
    corr_df = pd.DataFrame(corr_rows)
    corr_df.to_csv(AN_OUT / "03d_PatientCohort_Correlations.csv", index=False)

    # 03e CPTAC mRNA vs MS Proteomics Concordance (Group 1 MolGBM + Path-Pass sensitivity)
    conc_panels = [
        "GPX4_Expr_Single", "FSP1_AIFM2_Single", "Lysosome_Core4", "Lysosome_CLEAR_Broad",
        "Cys_GSH_Core", "CTNS_Single", "PUFA_Sensitizer", "NRF2_Disjoint",
    ]
    conc_rows = []
    for p in conc_panels:
        genes_nom = panels.get(p, [])
        genes_prot = [g for g in genes_nom if g in cp_prot_df.columns and cp_prot_df[g].notna().any()]
        pcol = f"{p}_PROT"
        for tag, sub_df in [("CPTAC_Group1_MolGBM", cp_g1), ("CPTAC_Group1_MolGBM_PathPass", cp_g1_pass)]:
            if p not in sub_df.columns or pcol not in sub_df.columns:
                continue
            sub = sub_df[[p, pcol]].dropna()
            if len(sub) >= 5:
                rho, pv = stats.spearmanr(sub[p], sub[pcol])
                conc_rows.append({
                    "cohort": tag,
                    "panel_id": p,
                    "n_genes_nominal": len(genes_nom),
                    "n_genes_measured_in_proteomics": len(genes_prot),
                    "genes_measured_in_proteomics": ";".join(genes_prot),
                    "n_patients": len(sub),
                    "spearman_rho": float(rho),
                    "p": float(pv),
                })
            else:
                conc_rows.append({
                    "cohort": tag,
                    "panel_id": p,
                    "n_genes_nominal": len(genes_nom),
                    "n_genes_measured_in_proteomics": len(genes_prot),
                    "genes_measured_in_proteomics": ";".join(genes_prot),
                    "n_patients": len(sub),
                    "spearman_rho": np.nan,
                    "p": np.nan,
                })
    conc_df = pd.DataFrame(conc_rows)
    conc_df.to_csv(AN_OUT / "03e_CPTAC_mRNA_vs_Proteomics_Concordance.csv", index=False)

    print("\n=== 03a Patient Cohort WHO 2021 Census ===")
    print(census_df.to_string(index=False))
    print("\n=== 03b BRAF V600E Patient Gliomas Across TCGA / CPTAC / GLASS ===")
    print(v600e_patients[["cohort", "sampleId", "age_years", "study_tag", "WHO2021_Mol_Group", "WHO2021_Mol_Group_StrictAdult", "TERTp_mut", "EGFR_amp", "plus7_minus10", "has_RNA", "Pigmentation_Core5", "Lysosome_Core4", "Cys_GSH_Core"]].to_string(index=False))
    print("\n=== 03c Key Cross-Lineage & Within-Lineage Highlights ===")
    hl_view = comp_df[
        comp_df["analysis"].isin(["MolGBM_Group1 vs Adult_SKCM_All", "MolGBM_Group1_StrictAdult vs Adult_SKCM_All", "MolGBM_Group1 vs SKCM_BRAF_V600E", "Within_MolGBM_V600E_vs_nonV600E"])
        & comp_df["feature"].isin(["Pigmentation_Core5", "Melanin_Enzymes3", "Lysosome_Core4", "Cys_GSH_Core", "FSP1_AIFM2_Single", "GPX4_Expr_Single", "AXL_minus_MITF_Orig"])
    ][["cohort", "analysis", "feature", "n_a", "med_a", "n_b", "med_b", "HL_a_minus_b", "MW_p", "test_status"]]
    print(hl_view.to_string(index=False))
    print("\n=== 03e CPTAC mRNA vs MS Proteomics Concordance ===")
    print(conc_df[["cohort", "panel_id", "n_genes_nominal", "n_genes_measured_in_proteomics", "n_patients", "spearman_rho", "p"]].to_string(index=False))


if __name__ == "__main__":
    main()
