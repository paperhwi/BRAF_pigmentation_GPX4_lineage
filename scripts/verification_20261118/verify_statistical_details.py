from audit_dependency import *
from statsmodels.stats.power import TTestIndPower

def main():
    d=read(T/'official_DepMap_measured_models.csv',index_col=0)
    rows=[]
    for lin in ['Melanoma','Glioma']:
        s=d[d.lineage_group.eq(lin)];a=s[s.BRAF_status.eq('V600E')].GPX4;b=s[~s.BRAF_status.eq('V600E')].GPX4
        sd=np.sqrt(((len(a)-1)*a.var()+(len(b)-1)*b.var())/(len(a)+len(b)-2))
        approx=(stats.norm.ppf(.975)+stats.norm.ppf(.8))*sd*np.sqrt(1/len(a)+1/len(b))
        t_mde=TTestIndPower().solve_power(effect_size=None,nobs1=len(a),ratio=len(b)/len(a),power=.8,alpha=.05)*sd
        rows.append(dict(lineage=lin,n_V600E=len(a),n_non_V600E=len(b),pooled_SD=sd,normal_approx_MDE=approx,t_test_MDE=t_mde))
    save(pd.DataFrame(rows),'MDE_assumption_check.csv')
    genes={'GPX4','EEFSEC','PSTK','SEPSECS','SEPHS2','SECISBP2'}
    raw=read(D/'CRISPRGeneEffect.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in genes,index_col=0)
    raw.columns=[c.split(' (')[0] for c in raw]
    lin=d.OncotreeLineage.reindex(raw.index).fillna('Unknown')
    adj=raw-raw.groupby(lin).transform('mean')
    rows=[]
    source=read(T/'official_GPX4_codependency.csv').set_index('gene')
    for g in sorted(genes-{'GPX4'}):
        b=adj[[g,'GPX4']].dropna();r,p=stats.pearsonr(b[g],b.GPX4)
        assert np.isclose(r,source.loc[g,'lineage_centered_r'])
        rows.append(dict(gene=g,n=len(b),lineage_centered_r=r,p_naive_pearson_df_n_minus_2=p,source_r=source.loc[g,'lineage_centered_r']))
    save(pd.DataFrame(rows),'selenoprotein_coessentiality_recalculation.csv')
    print('STATISTICAL_DETAILS_DONE')

if __name__=='__main__':main()
