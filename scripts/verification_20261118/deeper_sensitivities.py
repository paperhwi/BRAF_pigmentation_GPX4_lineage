"""Additional patient-cluster, score-construction and coessentiality sensitivities."""
from audit_dependency import *
from sklearn.preprocessing import FunctionTransformer

AXL='AXL NGFR WNT5A EGFR NRG1 LOXL2 FN1 TGFBI SERPINE1 FOSL1'.split()
MITF='MITF MLANA PMEL TYR TYRP1 DCT SOX10 GPR143 TRPM1'.split()
def collapse_state(x):
    return (x[:,:len(AXL)].mean(axis=1)-x[:,len(AXL):].mean(axis=1)).reshape(-1,1)

def main():
    allgenes=AXL+MITF
    ex=read(D/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in allgenes,index_col=0)
    ex.columns=[c.split(' (')[0] for c in ex];ex=ex[allgenes]
    z=(ex-ex.mean())/ex.std();global_score=z[AXL].mean(axis=1)-z[MITF].mean(axis=1)
    old=read(T/'official_expression_program_scores.csv',index_col=0)
    assert np.allclose(global_score.loc[old.index],old.dediff,atol=1e-12)
    c=read(T/'CTRP_corrected_model_join.csv')
    a=c[c.lineage_group.eq('Melanoma')&~c.BRAF_status.eq('Unknown')].dropna(subset=['ML210','official_dediff','official_NRF2','official_GSH_defense']).copy()
    x=ex.loc[a.ModelID].to_numpy();y=a.ML210.to_numpy();groups=a.PatientID.to_numpy()
    pred=np.empty(len(a));base=np.empty(len(a))
    for tr,te in LeaveOneGroupOut().split(x,y,groups):
        model=make_pipeline(StandardScaler(),FunctionTransformer(collapse_state),StandardScaler(),Ridge())
        search=GridSearchCV(model,{'ridge__alpha':np.logspace(-3,3,13)},scoring='neg_mean_squared_error',cv=GroupKFold(5),n_jobs=1)
        search.fit(x[tr],y[tr],groups=groups[tr]);pred[te]=search.predict(x[te]);base[te]=y[tr].mean()
    perf=pd.DataFrame([dict(scheme='nested_leave_one_donor_out_gene_z_fitted_in_every_training_fold',n_models=len(a),n_donors=a.PatientID.nunique(),R2=r2_score(y,pred),RMSE=np.sqrt(mean_squared_error(y,pred)),Q2=1-np.sum((y-pred)**2)/np.sum((y-base)**2))])
    save(perf,'full_fold_gene_score_construction_CV.csv')
    save(pd.DataFrame(dict(ModelID=a.ModelID,PatientID=a.PatientID,observed=y,predicted=pred,fold_training_mean=base)),'full_fold_gene_score_construction_predictions.csv')
    # Library composition and common-media subsets remain source-context sensitivities.
    d=read(OUT/'raw_rebuilt_DepMap_all_models.csv',index_col=0)
    libs=read(D/'AchillesScreenQCReport.csv');libs=libs[libs.PassesQC.eq(True)&libs.CanInclude.eq(True)]
    d['library']=libs.groupby('ModelID').Library.agg(lambda x:'+'.join(sorted(set(x)))).reindex(d.index).fillna('Unknown')
    b=d[d.lineage_group.isin(['Melanoma','Glioma'])].copy()
    mediatab=pd.crosstab(b.OnboardedMedia,b.lineage_group)
    common=mediatab[(mediatab.Melanoma>=4)&(mediatab.Glioma>=4)].index
    rows=[]
    for media in common:
        sub=b[b.OnboardedMedia.eq(media)];mel=sub[sub.lineage_group.eq('Melanoma')].GPX4;gli=sub[sub.lineage_group.eq('Glioma')].GPX4
        rows.append(dict(media=media,n_melanoma=len(mel),n_glioma=len(gli),median_melanoma=mel.median(),median_glioma=gli.median(),p=stats.mannwhitneyu(mel,gli).pvalue))
    save(pd.DataFrame(rows),'shared_culture_media_GPX4_sensitivity.csv')
    chi2,p,df,_=stats.chi2_contingency(pd.crosstab(b.lineage_group,b.library))
    (OUT/'source_context_notes.json').write_text(json.dumps({'lineage_library_chi2':chi2,'df':df,'p':p,'common_media_rule':'at least 4 measured models per disease cohort in same onboarded media; exploratory and unadjusted','global_gene_z_scaling':'Original score weights were standardized across all official RNA models. New CV recomputes every gene z score in inner/outer training folds; it changes both preprocessing and reference population, so is a sensitivity, not a correction to a prespecified external feature.'},indent=2),encoding='utf-8')
    # Selected coessentiality after simultaneous Oncotree and library adjustment.
    genes={'GPX4','EEFSEC','PSTK','SEPSECS','SEPHS2','SECISBP2'}
    raw=read(D/'CRISPRGeneEffect.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in genes,index_col=0)
    raw.columns=[c.split(' (')[0] for c in raw]
    raw=raw.join(d[['OncotreeLineage','library','PatientID']])
    raw.OncotreeLineage=raw.OncotreeLineage.fillna('Unknown');raw.library=raw.library.fillna('Unknown')
    resid={g:smf.ols(f'{g} ~ C(OncotreeLineage) + C(library)',data=raw).fit().resid for g in genes}
    rows=[]
    for g in sorted(genes-{'GPX4'}):
        rr=pd.concat([resid[g].rename('x'),resid['GPX4'].rename('y')],axis=1).dropna();r,p=stats.pearsonr(rr.x,rr.y)
        rows.append(dict(gene=g,n=len(rr),Oncotree_plus_library_residual_r=r,naive_residual_Pearson_p=p))
    save(pd.DataFrame(rows),'coessentiality_Oncotree_plus_library_sensitivity.csv')
    print(perf.to_string(index=False))

if __name__=='__main__':main()
