"""Rebuild basal dependency/pharmacology joins from local primary source files."""
from audit_dependency import *
import statsmodels.formula.api as smf
from sklearn.base import BaseEstimator, TransformerMixin

FIG=ROOT/'manuscript_revision_20261117/figures/source_data'
checks=[]
def check(label,observed,expected,tol=1e-9,note=''):
    if isinstance(observed,(float,int,np.floating,np.integer)) and isinstance(expected,(float,int,np.floating,np.integer)):
        ok=bool(np.isclose(observed,expected,atol=tol,rtol=tol,equal_nan=True));delta=float(observed)-float(expected)
    else:ok=observed==expected;delta=np.nan
    checks.append(dict(claim=label,observed=observed,reference=expected,absolute_difference=abs(delta) if np.isfinite(delta) else np.nan,status='PASS' if ok else 'REVIEW',note=note))

def norm(s):return ''.join(c for c in str(s).upper() if c.isalnum())

def main():
    m=read(D/'Model.csv').set_index('ModelID')
    m['lineage_group']=np.where(m.OncotreePrimaryDisease.eq('Melanoma'),'Melanoma',np.where(m.OncotreePrimaryDisease.eq('Diffuse Glioma'),'Glioma','Other'))
    raw=read(D/'CRISPRGeneEffect.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in ['GPX4','SLC7A11'],index_col=0)
    raw.columns=[c.split(' (')[0] for c in raw]
    # Somatic status is rebuilt from default DNA profiles and observed MAF entries.
    df=read(D/'OmicsDefaultModelProfiles.csv');mp=df[df.ProfileType.eq('dna')].set_index('ProfileID').ModelID.to_dict()
    observed=set();braf=[];maf=D/'OmicsSomaticMutationsMAFProfile.maf';used.append(maf)
    for block in pd.read_csv(maf,sep='\t',chunksize=100000,usecols=['Tumor_Sample_Barcode','Hugo_Symbol','Protein_Change']):
        block['ModelID']=block.Tumor_Sample_Barcode.map(mp);observed.update(block.ModelID.dropna())
        braf.append(block[block.Hugo_Symbol.eq('BRAF')])
    variants=pd.concat(braf);status=pd.Series('Unknown',index=m.index)
    status.loc[status.index.intersection(observed)]='No BRAF call'
    for mod,g in variants.dropna(subset=['ModelID']).groupby('ModelID'):
        status.loc[mod]='V600E' if g.Protein_Change.fillna('').str.contains(r'V600E|Val600Glu').any() else 'Other BRAF'
    m['BRAF_status']=status
    d=m.join(raw,how='inner')
    old=read(T/'official_DepMap_measured_models.csv',index_col=0)
    check('RawModelID_count',len(d),len(old));check('RawModelID_set',set(d.index)==set(old.index),True)
    for col in ['GPX4','SLC7A11']:
        check(f'Raw_join_{col}_max_abs_diff',np.nanmax(abs(d[col]-old.loc[d.index,col])),0.)
    for col in ['BRAF_status','lineage_group','PatientID','RRID']:
        check(f'Raw_join_{col}_mismatches',int((d[col].fillna('NA')!=old.loc[d.index,col].fillna('NA')).sum()),0)
    save(d.rename_axis('ModelID').reset_index(),'raw_rebuilt_DepMap_all_models.csv')
    lib=read(D/'AchillesScreenQCReport.csv');lib=lib[lib.PassesQC.eq(True)&lib.CanInclude.eq(True)]
    patterns=lib.groupby('ModelID').Library.agg(lambda x:'+'.join(sorted(set(x))))
    d['passing_library_membership']=patterns.reindex(d.index).fillna('Unknown')
    oldlib=read(T/'DepMap_screen_library_audit.csv',index_col=0)
    check('Library_membership_mismatches',int((d.passing_library_membership!=oldlib.loc[d.index,'passing_library_membership']).sum()),0)
    rows=[]
    for label,mask in [('all_measured',pd.Series(True,index=d.index)),('Avana_member',d.passing_library_membership.str.contains('Avana')),('KY_member',d.passing_library_membership.str.contains('KY')),('Avana_only',d.passing_library_membership.eq('Avana')),('KY_only',d.passing_library_membership.eq('KY'))]:
        for gene in ['GPX4','SLC7A11']:
            a=d.loc[mask&d.lineage_group.eq('Melanoma'),gene].dropna();b=d.loc[mask&d.lineage_group.eq('Glioma'),gene].dropna()
            if min(len(a),len(b))<3:continue
            r=np.random.default_rng(20261110)
            boot=np.median(r.choice(b.to_numpy(),(4000,len(b))),axis=1)-np.median(r.choice(a.to_numpy(),(4000,len(a))),axis=1)
            rows.append(dict(subset=label,gene=gene,n_melanoma=len(a),n_glioma=len(b),median_glioma_minus_melanoma=b.median()-a.median(),CI_low=np.percentile(boot,2.5),CI_high=np.percentile(boot,97.5),p=stats.mannwhitneyu(a,b).pvalue))
    rs=pd.DataFrame(rows);rs['BH_q']=bh(rs.p);save(rs,'raw_rebuilt_library_sensitivity.csv')
    prior=read(T/'DepMap_library_sensitivity.csv').set_index(['subset','gene'])
    for _,r in rs.iterrows():
        for col in ['n_melanoma','n_glioma','median_glioma_minus_melanoma','CI_low','CI_high','p','BH_q']:
            check(f'Library_{r.subset}_{r.gene}_{col}',r[col],prior.loc[(r.subset,r.gene),col])
    # HC3 recreation plus donor-cluster uncertainty and source-composition audit.
    b=d[d.lineage_group.isin(['Melanoma','Glioma'])].copy()
    rows=[]
    for gene in ['GPX4','SLC7A11']:
        f=f'{gene} ~ C(lineage_group, Treatment(reference="Melanoma")) + C(passing_library_membership)'
        for cov in ['HC3','patient_cluster']:
            fit=smf.ols(f,data=b).fit(cov_type='HC3') if cov=='HC3' else smf.ols(f,data=b).fit(cov_type='cluster',cov_kwds={'groups':b.PatientID})
            key=next(k for k in fit.params.index if 'lineage_group' in k);ci=fit.conf_int().loc[key]
            rows.append(dict(gene=gene,covariance=cov,n=int(fit.nobs),n_patients=b.PatientID.nunique(),beta=fit.params[key],CI_low=ci.iloc[0],CI_high=ci.iloc[1],p=fit.pvalues[key]))
    r=pd.DataFrame(rows);save(r,'raw_rebuilt_HC3_and_donor_cluster_OLS.csv')
    prior=read(T/'DepMap_library_adjusted_OLS.csv').set_index('gene')
    for _,row in r[r.covariance.eq('HC3')].iterrows():
        check(f'HC3_{row.gene}_beta',row.beta,prior.loc[row.gene,'glioma_minus_melanoma']);check(f'HC3_{row.gene}_p',row.p,prior.loc[row.gene,'p'])
    pd.crosstab(b.lineage_group,b.passing_library_membership).to_csv(OUT/'lineage_library_composition.csv')
    pd.crosstab(b.lineage_group,b.OnboardedMedia).to_csv(OUT/'lineage_culture_media_composition.csv')
    # Primary source CTRP mapping reconstructed independently using RRID and names.
    aliases={};rrids={}
    for mid,r in m.iterrows():
        for key in ['CellLineName','StrippedCellLineName','CCLEName']:
            if pd.notna(r.get(key)):aliases.setdefault(norm(r[key]),set()).add(mid)
        rid=re.search(r'CVCL_\w+',str(r.RRID))
        if rid:rrids.setdefault(rid.group(),set()).add(mid)
    aliases={k:next(iter(v)) for k,v in aliases.items() if len(v)==1};rrids={k:next(iter(v)) for k,v in rrids.items() if len(v)==1}
    ci=read(ROOT/'reanalysis_20261110/data/CTRPv2/cell_line_names.csv')
    idmap=ci.drop_duplicates('cell_line_name').set_index('cell_line_name').cellosaurus_id.to_dict()
    compounds={'(1S,3R)-Rsl3':'RSL3','ML210':'ML210','ML162':'ML162','erastin':'erastin','ML320':'ML320','Dabrafenib':'Dabrafenib','PLX-4032':'PLX-4032','PLX-4720':'PLX-4720'}
    cp=ROOT/'reanalysis_20261110/data/CTRPv2/CTRPv2.csv';used.append(cp);blocks=[]
    for x in pd.read_csv(cp,usecols=['cell_line_name','drug_name','area_under_curve','tissue','cellosaurus_id'],chunksize=50000):blocks.append(x[x.drug_name.isin(compounds)])
    resp=pd.concat(blocks);resp['drug']=resp.drug_name.map(compounds)
    a=resp.groupby(['cell_line_name','drug']).area_under_curve.mean().unstack()
    a['tissue']=resp.groupby('cell_line_name').tissue.first();a=a.reset_index()
    mappings=[]
    def match(name):
        nameid=aliases.get(norm(name));rid=idmap.get(name);rrid=rrids.get(str(rid))
        mappings.append(dict(cell_line_name=name,cellosaurus_id=rid,name_ModelID=nameid,RRID_ModelID=rrid,conflict=bool(nameid and rrid and nameid!=rrid)))
        return None if nameid and rrid and nameid!=rrid else rrid or nameid
    a['ModelID']=a.cell_line_name.map(match)
    save(pd.DataFrame(mappings),'raw_CTRP_mapping_audit.csv')
    a=a.dropna(subset=['ModelID']).merge(m[['lineage_group','BRAF_status','PatientID','OnboardedMedia','OncotreePrimaryDisease']],left_on='ModelID',right_index=True,validate='many_to_one')
    nums=a.select_dtypes(include='number').columns
    agg={k:('mean' if k in nums else 'first') for k in a if k!='ModelID'}
    a=a.groupby('ModelID',as_index=False).agg(agg)
    prior=read(T/'CTRP_corrected_model_join.csv').set_index('ModelID');aa=a.set_index('ModelID')
    check('Raw_CTRP_ModelID_set',set(aa.index)==set(prior.index),True)
    for col in compounds.values():check(f'Raw_CTRP_{col}_max_abs_diff',np.nanmax(abs(aa[col]-prior.loc[aa.index,col])),0.)
    check('Raw_CTRP_BRAF_status_mismatches',int((aa.BRAF_status!=prior.loc[aa.index,'BRAF_status']).sum()),0)
    save(a,'raw_rebuilt_CTRP_unique_models.csv')
    rows=[]
    for lin in ['Melanoma','Glioma']:
        for status in ['V600E','Other BRAF','No BRAF call','Unknown']:
            s=a[a.lineage_group.eq(lin)&a.BRAF_status.eq(status)].dropna(subset=['ML210'])
            rows.append(dict(lineage=lin,status=status,n=len(s),n_donors=s.PatientID.nunique(),median=s.ML210.median(),names=';'.join(s.cell_line_name)))
    strata=pd.DataFrame(rows);save(strata,'raw_rebuilt_ML210_exact_allele_strata.csv')
    # Figure source CSV validation uses raw-rebuilt identities and measurements.
    f=read(FIG/'Figure1a_model_values.csv');idcol='index' if 'index' in f else 'ModelID'
    check('Figure1a_ModelID_set',set(f[idcol])==set(b.index),True)
    check('Figure1a_GPX4_max_abs_diff',np.max(abs(f.GPX4.to_numpy()-d.loc[f[idcol],'GPX4'].to_numpy())),0.)
    f=read(FIG/'FigureS1bc_ML210_allele.csv').set_index('ModelID')
    check('FigureS1_allele_ModelID_set',set(f.index)==set(a[a.lineage_group.isin(['Melanoma','Glioma'])].dropna(subset=['ML210']).ModelID),True)
    check('FigureS1_allele_status_mismatches',int((f.BRAF_status!=aa.loc[f.index,'BRAF_status']).sum()),0)
    check('FigureS1_Unknown_melanoma',int(((f.lineage_group=='Melanoma')&(f.BRAF_status=='Unknown')).sum()),1)
    r=pd.DataFrame(checks);save(r,'raw_join_and_source_claim_validation.csv')
    print(r.groupby('status').size().to_dict())
    print(r[r.status!='PASS'].to_string(index=False))

if __name__=='__main__':main()
