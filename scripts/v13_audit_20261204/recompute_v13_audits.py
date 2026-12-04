"""Reproduce the v13 statistical corrections and sensitivity tables."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.formula.api import ols
from statsmodels.stats.multitest import multipletests

REPO = Path(__file__).resolve().parents[2]
RESULTS = REPO / "results"
SOURCE = REPO / "figures/source_data"
V12 = RESULTS / "v12_external_validation_20261203"
V13 = RESULTS / "v13_audit_20261204"
TCGA_FEATURES = ["Pigmentation_Core5", "FSP1_AIFM2_Single", "Cys_GSH_Core", "AXL_minus_MITF_Orig"]
RNASEQ_COVARIATES = ["Lysosome_Core4", "Cys_GSH_Core", "MITF_Single", "AXL_Program_Orig10"]


def tcga_sensitivities(specimens):
    plotted = pd.read_csv(SOURCE / "SuppFig8b_TCGA_patient_tumors.csv")
    selected = specimens.loc[specimens["cohort"].str.startswith("TCGA"), ["patientId", "age_years", "SAMPLE_TYPE"]]
    models = plotted.merge(selected, on="patientId", validate="1:1")
    assert len(models) == len(plotted)
    age = models.age_years.ge(18)
    primary = models.SAMPLE_TYPE.eq("Primary")
    counts = models.groupby(["cohort", "SAMPLE_TYPE"], dropna=False).age_years.agg(n="size", n_with_age="count")
    counts["n_age_missing"] = counts.n - counts.n_with_age
    comparisons = []
    for label, mask in (
        ("v12 full contrast", models["cohort"].notna()),
        ("documented adult in both cohorts", age),
        ("primary in both cohorts", primary),
        ("documented adult and primary in both cohorts", age & primary),
    ):
        glioma = models.loc[mask & models.cohort.eq("TCGA_MolGBM_Group1")]
        melanoma = models.loc[mask & models.cohort.eq("TCGA_SKCM_V600E")]
        for feature in TCGA_FEATURES:
            x, y = glioma[feature].dropna(), melanoma[feature].dropna()
            test = stats.mannwhitneyu(x, y, alternative="two-sided")
            comparisons.append({
                "contrast": label, "feature": feature, "glioma_n": len(x), "melanoma_n": len(y),
                "glioma_median": x.median(), "melanoma_median": y.median(),
                "U": test.statistic, "nominal_p": test.pvalue,
                "rank_biserial_glioma_minus_melanoma": 2 * test.statistic / (len(x) * len(y)) - 1,
            })
    table = pd.DataFrame(comparisons)
    table["BH_q_within_four_displayed_scores"] = table.groupby("contrast", sort=False).nominal_p.transform(
        lambda p: multipletests(p, method="fdr_bh")[1]
    )
    return counts.reset_index(), table


def demeter2_partial_ranks():
    models = pd.read_csv(SOURCE / "SuppFig7c_DEMETER2_melanoma_scatter.csv", index_col="index")
    scores = pd.read_csv(RESULTS / "mechanistic_dissection/master_depmap_scores_rawLog2TPM.csv", index_col=0)
    models = models.join(scores[RNASEQ_COVARIATES], validate="1:1")
    source = pd.read_csv(V12 / "02b_DEMETER2_melanoma_state_and_partial.csv").set_index("feature")
    rows = []
    for predictor, label in [
        ("Melanin_Core5", "Pigmentation core (5) | 4-covar"),
        ("Lysosome_Core4", "Lysosome core (4) | 4-covar"),
        ("Cys_GSH_Core", "Cys/GSH core (6) | 4-covar"),
    ]:
        covariates = RNASEQ_COVARIATES if predictor == "Melanin_Core5" else [
            "Melanin_Core5", *(g for g in RNASEQ_COVARIATES if g != predictor)
        ]
        ranked = models[[predictor, "GPX4", *covariates]].dropna().rank()
        design = np.column_stack([np.ones(len(ranked)), ranked[covariates]])
        pair = ranked[[predictor, "GPX4"]].to_numpy()
        residual = pair - design @ np.linalg.lstsq(design, pair, rcond=None)[0]
        pearson = stats.pearsonr(residual[:, 0], residual[:, 1])
        rho = float(pearson.statistic)
        df = len(ranked) - np.linalg.matrix_rank(design) - 1
        p = 2 * stats.t.sf(abs(rho) * np.sqrt(df / (1 - rho**2)), df)
        rows.append({
            "feature": label, "n": len(ranked), "rho": rho, "v12_p_using_n_minus_2": pearson.pvalue,
            "residual_df": df, "corrected_nominal_p": p, "covariates": ";".join(covariates),
        })
        np.testing.assert_allclose([rho, pearson.pvalue], source.loc[label, ["rho", "p"]].astype(float), atol=1e-12)
    return pd.DataFrame(rows)


def cptac_matched_genes(depmap_dir, cache, specimens):
    gene = pd.read_csv(depmap_dir / "Gene.csv", low_memory=False).dropna(subset=["symbol", "entrez_id"])
    symbols = {}
    for row in gene.itertuples():
        symbols.setdefault(int(row.entrez_id), row.symbol)
    symbols.update({2629: "GBA1", 84883: "AIFM2"})
    panels = pd.read_csv(REPO / "supplement/S2_mechanistic_and_basal_gene_sets_complete.csv").set_index("panel_id")

    def read_assay(assay):
        path = cache / f"gbm_cptac_2021_{assay}_panels_v2.json"
        data = pd.DataFrame(json.loads(path.read_text(encoding="utf-8")))
        data["symbol"] = data.entrezGeneId.map(symbols)
        data["value"] = pd.to_numeric(data.value, errors="coerce")
        return data.pivot_table(index="sampleId", columns="symbol", values="value", aggfunc="mean")

    rna, protein = np.log2(1 + read_assay("mrna")), read_assay("prot")
    group = specimens.loc[specimens.cohort.eq("CPTAC_GBM") & specimens.WHO2021_Mol_Group.eq("Group1_MolGBM"), "sampleId"]
    reference = pd.read_csv(V12 / "03e_CPTAC_mRNA_vs_Proteomics_Concordance.csv").query("cohort == 'CPTAC_Group1_MolGBM'")
    rows = []
    for panel in reference.itertuples():
        genes = [gene.strip() for gene in panels.loc[panel.panel_id, "genes"].split(";") if gene.strip()]
        shared = [g for g in genes if g in rna and g in protein and protein[g].notna().any()]
        if not shared:
            continue
        a, b = rna.reindex(group)[shared], protein.reindex(group)[shared]
        complete = ~(a.isna() | b.isna()).any(axis=1)
        test = stats.spearmanr(a.loc[complete].mean(axis=1), b.loc[complete].mean(axis=1))
        rows.append({
            "panel": panel.panel_id, "n_genes_nominal": len(genes), "n_shared_genes": len(shared),
            "shared_genes": ";".join(shared), "n_complete_paired_tumors": int(complete.sum()),
            "matched_gene_rho": test.statistic, "nominal_p": test.pvalue,
            "v12_available_gene_rho": panel.spearman_rho,
        })
    return pd.DataFrame(rows)


def ctrp_dna_profile_sensitivity(depmap_dir):
    profiles = pd.read_csv(depmap_dir / "OmicsDefaultModelProfiles.csv")
    profile_map = profiles.set_index("ProfileID")["ModelID"].to_dict()
    has_dna = set(profiles.loc[profiles.ProfileType.eq("dna"), "ModelID"])
    v600e = set()
    for rows in pd.read_csv(
        depmap_dir / "OmicsSomaticMutationsMAFProfile.maf", sep="\t", chunksize=100_000,
        usecols=["Tumor_Sample_Barcode", "Hugo_Symbol", "Protein_Change"],
    ):
        hit = rows.Hugo_Symbol.eq("BRAF") & rows.Protein_Change.eq("p.V600E")
        v600e.update(rows.loc[hit, "Tumor_Sample_Barcode"].map(profile_map).dropna())
    meta = pd.read_csv(depmap_dir / "Model.csv", index_col="ModelID")
    compound = pd.read_csv(RESULTS / "basal_and_dependency/CTRP_corrected_model_join.csv", index_col="ModelID")
    compound = compound.drop(index="ACH-000676", errors="ignore")
    compound = compound.join(meta[["OncotreeLineage", "PatientID"]], rsuffix="_metadata")
    compound["has_call"] = compound.index.isin(v600e)
    compound["donor_cluster"] = compound.PatientID.fillna(compound.index.to_series())
    rows = []
    for name in ("ML210", "RSL3", "ML162", "erastin"):
        full = compound.dropna(subset=[name, "OncotreeLineage"]).rename(columns={name: "AUC"})
        for label, models in [
            ("original recorded-call indicator", full),
            ("default DNA profile required", full.loc[full.index.isin(has_dna)]),
        ]:
            braf = ols("AUC ~ C(has_call)", models).fit()
            lineage = ols("AUC ~ C(OncotreeLineage)", models).fit()
            combined = ols("AUC ~ C(OncotreeLineage) + C(has_call)", models).fit(
                cov_type="cluster", cov_kwds={"groups": models.donor_cluster}
            )
            rows.append({
                "endpoint": name, "scope": label, "n": len(models), "n_V600E": int(models.has_call.sum()),
                "BRAF_R2": braf.rsquared, "lineage_R2": lineage.rsquared,
                "incremental_R2": combined.rsquared - lineage.rsquared,
                "donor_clustered_P": combined.pvalues["C(has_call)[T.True]"],
            })
    return pd.DataFrame(rows)


def glass_multiplicity():
    table = pd.read_csv(V12 / "03c_PatientCohort_Lineage_and_BRAF_Comparisons.csv")
    table = table.loc[table.cohort.eq("GLASS_RNA")].copy()
    assert len(table) == 10
    table["BH_q_within_10_nominal_comparisons"] = multipletests(table.MW_p, method="fdr_bh")[1]
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--depmap-dir", type=Path, required=True)
    parser.add_argument("--cbio-cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.resolve() == V13.resolve():
        parser.error("--out must be a separate replay directory")
    specimens = pd.read_csv(V12 / "03f_Selected_Patient_Specimens.csv")
    assert not specimens.duplicated(["cohort", "patientId"]).any()
    tcga_counts, tcga_tests = tcga_sensitivities(specimens)
    results = {
        "TCGA_SuppFig8b_specimen_counts.csv": tcga_counts,
        "TCGA_specimen_and_age_sensitivity.csv": tcga_tests,
        "DEMETER2_partial_rank_df_audit.csv": demeter2_partial_ranks(),
        "CPTAC_matched_gene_panel_sensitivity.csv": cptac_matched_genes(args.depmap_dir, args.cbio_cache, specimens),
        "GLASS_Group1_vs_Group3_BH.csv": glass_multiplicity(),
        "CTRPv2_default_DNA_profile_sensitivity.csv": ctrp_dna_profile_sensitivity(args.depmap_dir),
    }
    args.out.mkdir(parents=True, exist_ok=True)
    for filename, table in results.items():
        expected = pd.read_csv(V13 / filename)
        pd.testing.assert_frame_equal(table.reset_index(drop=True), expected, check_dtype=False, rtol=1e-10, atol=1e-12)
        table.to_csv(args.out / filename, index=False)
        print(f"Reproduced {filename} ({len(table)} rows)")


if __name__ == "__main__":
    main()
