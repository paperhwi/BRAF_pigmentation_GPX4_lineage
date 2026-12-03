from pathlib import Path
import sys
root=Path.cwd()
sys.path.insert(0,str(root/'reanalysis_20261110/.deps'))
out=root/'manuscript_update_20261203_v12'
path=root/'manuscript_update_20261203_complement/code/03_external_patient_cohorts_validation.py'
code=path.read_text(encoding='utf-8')
code=code.replace('AN_OUT = COMP_DIR / "analysis"',f'AN_OUT = Path({str(out/"patient")!r})')
code=code.replace('    # Save exact list of all BRAF V600E patient tumors', '''    selected = []
    for cohort, records in [("TCGA_DiffuseGlioma", tcga_pat), ("TCGA_SKCM", skcm_pat_adult),
                            ("CPTAC_GBM", cp_pat), ("GLASS_DiffuseGlioma", gl_pat)]:
        out = records.reindex(columns=["patientId","age_years","SAMPLE_TYPE","WHO2021_Mol_Group",
            "WHO2021_Mol_Group_StrictAdult","IDH_mut_any","H3_mut_WES","has_RNA","BRAF_V600E"]).copy()
        out.insert(0,"cohort",cohort)
        out.insert(1,"sampleId",out.index)
        selected.append(out)
    pd.concat(selected, ignore_index=True).to_csv(AN_OUT / "03f_Selected_Patient_Specimens.csv",index=False)

    # Save exact list of all BRAF V600E patient tumors''')
code=code.replace('    for f in feats:\n        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1 vs Adult_SKCM_All"', '''    for f in feats:
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1_StrictAdult vs SKCM_BRAF_V600E", "MolGBM_StrictAdult", tcga_g1_strict[f], "SKCM_V600E", skcm_v600e_rna[f], f))
        comp_rows.append(compare_two_groups("TCGA_PanCan_RSEMv2", "MolGBM_Group1 vs Adult_SKCM_All"''')
code=code.replace('"HL_a_minus_b": float(np.median(a) - np.median(b)) if (len(a) > 0 and len(b) > 0) else np.nan,','"HL_a_minus_b": np.nan,')
code=code.replace('"MolGBM_Group1 vs IDH_H3_mut_Group3"','"MolGBM_Group1 vs Group3"')
exec(compile(code,str(path),'exec'),{'__file__':str(path),'__name__':'__main__'})
