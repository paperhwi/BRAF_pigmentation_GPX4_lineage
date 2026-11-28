from audit_dependency import *

def main():
    p=ROOT/'reanalysis_20261110/data/CTRPv2/CTRPv2.csv'
    mapping=read(OUT/'raw_CTRP_mapping_audit.csv');mapping['ModelID']=mapping.RRID_ModelID.fillna(mapping.name_ModelID)
    d=read(OUT/'raw_rebuilt_CTRP_unique_models.csv').set_index('ModelID')
    blocks=[];names={'ML210':'ML210','ML162':'ML162','(1S,3R)-Rsl3':'RSL3'}
    for x in pd.read_csv(p,usecols=['cell_line_name','drug_name','min_dose_M','max_dose_M','AUC_curvecurator','area_under_curve'],chunksize=50000):blocks.append(x[x.drug_name.isin(names)])
    r=pd.concat(blocks).merge(mapping[['cell_line_name','ModelID']],on='cell_line_name',validate='many_to_one').join(d[['lineage_group']],on='ModelID')
    r=r[r.lineage_group.isin(['Melanoma','Glioma'])];r['drug']=r.drug_name.map(names)
    ranges=r.groupby(['drug','lineage_group','min_dose_M','max_dose_M']).size().reset_index(name='n_source_records')
    save(ranges,'CTRP_probe_dose_range_audit.csv')
    rows=[]
    for scheme,mask,endpoint in [('original_all',pd.Series(True,index=r.index),'area_under_curve'),('common_1nM_to_33uM',np.isclose(r.min_dose_M,1e-9,atol=1e-13)&np.isclose(r.max_dose_M,3.3e-5,atol=1e-10),'area_under_curve'),('alternate_normalized_curve_fit_AUC',pd.Series(True,index=r.index),'AUC_curvecurator')]:
        # Alias records collapse to model means exactly as primary AUC workflow.
        b=r.loc[mask].groupby(['ModelID','drug','lineage_group'])[endpoint].mean().reset_index()
        for drug in names.values():
            a=b[b.drug.eq(drug)&b.lineage_group.eq('Melanoma')][endpoint].dropna();g=b[b.drug.eq(drug)&b.lineage_group.eq('Glioma')][endpoint].dropna()
            rows.append(dict(sensitivity=scheme,drug=drug,endpoint=endpoint,n_melanoma=len(a),n_glioma=len(g),median_melanoma=a.median(),median_glioma=g.median(),median_glioma_minus_melanoma=g.median()-a.median(),p=stats.mannwhitneyu(a,g).pvalue))
    out=pd.DataFrame(rows);out['BH_q_3_drug_sensitivity_family']=out.groupby('sensitivity').p.transform(lambda p:bh(p))
    save(out,'CTRP_common_dose_and_alternate_AUC_sensitivity.csv')
    print(out.to_string(index=False))

if __name__=='__main__':main()
