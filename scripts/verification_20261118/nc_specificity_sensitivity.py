"""Sensitivity of basal NC/SCP-to-GPX4 association to scoring and donor unit."""
from audit_dependency import *

def main():
    sets=read(ROOT/'lineage_constraint_20261112/tables/normal_developmental_gene_sets.csv')
    sel=['Dev_NC_SCP_Core_Human','Dev_NC_SCP_Hub_Kastriti_GSE201257_Ortho','Disjoint_NC_SCP_Progenitor','Master_NC_Progenitor_TFs_Receptors','Dev_NC_FetalMel_Belote_GSE151091','Dev_Mature_Melanocyte_Human']
    genes=set(';'.join(sets[sets.signature.isin(sel)].genes).split(';'))
    ex=read(D/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in genes,index_col=0)
    ex.columns=[c.split(' (')[0] for c in ex]
    z=(ex-ex.mean())/ex.std()
    d=read(T/'dependency_state_expression_join.csv',index_col=0)
    meta=read(T/'official_DepMap_measured_models.csv',index_col=0)
    d=d.join(meta[['PatientID']])
    c=read(T/'CTRP_corrected_model_join.csv').set_index('ModelID')
    rows=[]
    for method,mat in [('gene_z_mean',z),('log2_TPMp1_mean',ex)]:
        for name in sel:
            gs=sets.set_index('signature').loc[name,'genes'].split(';');present=[g for g in gs if g in mat]
            score=mat[present].mean(axis=1).rename('score')
            for endpoint,base,lincol,statecol in [('GPX4_Chronos',d,'lineage_group','dediff'),('ML210_AUC',c,'lineage_group','official_dediff')]:
                b=base[base[lincol].eq('Melanoma')].join(score)
                target='GPX4' if endpoint=='GPX4_Chronos' else 'ML210'
                for unit in ['model','patient_median']:
                    u=b[['score',target,statecol,'PatientID']].dropna().copy()
                    if unit=='patient_median':u=u.groupby('PatientID')[['score',target,statecol]].median()
                    r,p=stats.spearmanr(u.score,u[target])
                    # Partial rank correlation adjusts generic mesenchymal/pigmentation axis.
                    ranked=u[['score',target,statecol]].rank()
                    X=np.c_[np.ones(len(u)),ranked[statecol]]
                    a=ranked.score-X@np.linalg.lstsq(X,ranked.score,rcond=None)[0]
                    bb=ranked[target]-X@np.linalg.lstsq(X,ranked[target],rcond=None)[0]
                    pr=stats.pearsonr(a,bb).statistic
                    tv=pr*np.sqrt((len(u)-3)/(1-pr**2))
                    pp=2*stats.t.sf(abs(tv),len(u)-3)
                    rows.append(dict(endpoint=endpoint,score_method=method,unit=unit,signature=name,n=len(u),rho=r,p=p,partial_rank_r_adjusted_dediff=pr,partial_rank_p=pp))
    out=pd.DataFrame(rows)
    out['BH_q_within_endpoint_score_unit']=out.groupby(['endpoint','score_method','unit']).p.transform(lambda p:bh(p))
    out['partial_BH_q_within_endpoint_score_unit']=out.groupby(['endpoint','score_method','unit']).partial_rank_p.transform(lambda p:bh(p))
    save(out,'NC_specificity_scoring_donor_and_drug_sensitivity.csv')
    print(out.query("score_method == 'gene_z_mean' and unit == 'model'").to_string(index=False))

if __name__=='__main__':main()
