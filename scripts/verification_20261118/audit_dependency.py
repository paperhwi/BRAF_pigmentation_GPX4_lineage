"""Independent numerical audit and additional sensitivity analyses; originals untouched."""
from pathlib import Path
import sys, os, re, json, hashlib, platform, itertools
ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'reanalysis_20261110/.deps'))
os.environ['OMP_NUM_THREADS']='2'
os.environ['OPENBLAS_NUM_THREADS']='2'
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge, RidgeCV
from sklearn.model_selection import LeaveOneOut, LeaveOneGroupOut, GroupKFold, GridSearchCV, cross_val_predict
from sklearn.metrics import r2_score, mean_squared_error
import statsmodels.formula.api as smf
OUT=Path(__file__).resolve().parent
T=ROOT/'reanalysis_20261110/tables'
D=ROOT/'reanalysis_20261110/data/depmap24Q4'
SEED=20261117
rng=np.random.default_rng(SEED)
used=[]
def read(p,**kwargs):
    used.append(Path(p));return pd.read_csv(p,**kwargs)
def save(d,name):
    d.to_csv(OUT/name,index=False)
def bh(p): return multipletests(p,method='fdr_bh')[1]
def hl(a,b): return np.median(np.asarray(a)[:,None]-np.asarray(b)[None,:])
def diffstats(a,b):
    a=np.asarray(a);b=np.asarray(b)
    ab=rng.choice(a,(10000,len(a)));bb=rng.choice(b,(10000,len(b)))
    med=np.median(ab,axis=1)-np.median(bb,axis=1)
    hls=np.array([hl(x,y) for x,y in zip(ab,bb)])
    u,p=stats.mannwhitneyu(a,b,alternative='two-sided')
    return dict(n_a=len(a),n_b=len(b),median_a=np.median(a),median_b=np.median(b),
                median_difference=np.median(a)-np.median(b),median_diff_CI_low=np.percentile(med,2.5),
                median_diff_CI_high=np.percentile(med,97.5),HL=hl(a,b),HL_CI_low=np.percentile(hls,2.5),
                HL_CI_high=np.percentile(hls,97.5),MW_p=p,rank_biserial=2*u/(len(a)*len(b))-1)
def bootrho(a,b,n=10000):
    a=np.asarray(a);b=np.asarray(b);ix=rng.integers(0,len(a),(n,len(a)))
    x=stats.rankdata(a[ix],axis=1);y=stats.rankdata(b[ix],axis=1)
    x-=x.mean(axis=1,keepdims=True);y-=y.mean(axis=1,keepdims=True)
    rho=(x*y).sum(axis=1)/np.sqrt((x*x).sum(axis=1)*(y*y).sum(axis=1))
    return np.nanpercentile(rho,[2.5,97.5])
def spearman(a,b):
    r,p=stats.spearmanr(a,b)
    if len(a)<=9:
        x=stats.rankdata(np.asarray(a));x=x-x.mean()
        y=stats.rankdata(np.asarray(b));y=y-y.mean()
        observed=abs(np.dot(x,y));tol=1e-10
        p=np.mean([abs(np.dot(x,np.asarray(yp)))>=observed-tol for yp in itertools.permutations(y)])
    return r,p

def main():
    d=read(T/'official_DepMap_measured_models.csv',index_col=0)
    raw=read(D/'CRISPRGeneEffect.csv',usecols=lambda c:c in ['', 'Unnamed: 0','GPX4 (2879)','SLC7A11 (23657)'])
    # Verify original measured values against target columns from the primary source.
    assert raw.shape[1]==3,raw.columns
    raw=raw.set_index(raw.columns[0]);raw.columns=[c.split(' (')[0] for c in raw]
    for g in ['GPX4','SLC7A11']:
        assert np.allclose(d[g],raw.loc[d.index,g],equal_nan=True)
    rows=[]
    for lin in ['Melanoma','Glioma']:
        s=d[d.lineage_group.eq(lin)]
        for unit in ['model','patient_median']:
            b=s.copy()
            if unit=='patient_median':
                # No donor can contribute both allele groups in this comparison.
                assert b.groupby('PatientID').BRAF_status.nunique().max()==1
                b=b.groupby(['PatientID','BRAF_status'],as_index=False).GPX4.median()
            a=b[b.BRAF_status.eq('V600E')].GPX4.dropna()
            z=b[~b.BRAF_status.eq('V600E')].GPX4.dropna()
            rows.append(dict(lineage=lin,unit=unit,a='V600E',b='non-V600E',**diffstats(a,z)))
    save(pd.DataFrame(rows),'BRAF_GPX4_effects_and_bootstrap_CI.csv')
    rows=[]
    for g in ['GPX4','SLC7A11']:
        a=d[d.lineage_group.eq('Glioma')][g].dropna();b=d[d.lineage_group.eq('Melanoma')][g].dropna()
        rows.append(dict(gene=g,a='Glioma',b='Melanoma',**diffstats(a,b)))
    result=pd.DataFrame(rows);result['BH_q']=bh(result.MW_p)
    save(result,'between_lineage_recalculation.csv')
    # Broad Oncotree rank is distinct from the disease-defined comparison.
    pc=d.groupby('OncotreeLineage').GPX4.agg(['count','median','mean']).reset_index()
    pc=pc[pc['count']>=10].sort_values('median');pc['rank']=np.arange(1,len(pc)+1)
    save(pc,'pan_cancer_Oncotree_rank_recalculation.csv')
    comp=d[d.OncotreeLineage.isin(['CNS/Brain','Skin'])].groupby(['OncotreeLineage','OncotreePrimaryDisease']).GPX4.agg(['count','median']).reset_index()
    save(comp,'pan_cancer_rank_disease_composition.csv')
    save(d[d.lineage_group.isin(['Melanoma','Glioma'])][['PatientID','CellLineName','OncotreePrimaryDisease','OncotreeSubtype','Age','BRAF_status','GPX4','SLC7A11']].rename_axis('ModelID').reset_index(), 'audited_dependency_model_inventory.csv')
    # State correlations from the existing basal source; CIs do not establish invariance.
    state=read(T/'dependency_state_expression_join.csv',index_col=0)
    state=state.join(d[['PatientID']])
    rows=[]
    for lin,features in [('Melanoma',['dediff','Mel_NCSC','NRF2_disjoint','GSH_defense']),('Glioma',['Glioma_AC','Glioma_MES','Glioma_OPC','Glioma_NPC','NRF2_disjoint','GSH_defense'])]:
        for f in features:
            b=state[state.lineage_group.eq(lin)].dropna(subset=[f,'GPX4'])
            r,p=stats.spearmanr(b[f],b.GPX4);lo,hi=bootrho(b[f],b.GPX4)
            rows.append(dict(lineage=lin,feature=f,n=len(b),rho=r,p=p,CI_low=lo,CI_high=hi,
                             excludes_rho_below_minus_0_3=bool(lo>-.3),excludes_rho_above_plus_0_3=bool(hi<.3)))
    r=pd.DataFrame(rows);r['BH_q_10_tests']=bh(r.p);save(r,'basal_state_correlations_recalculation.csv')
    # Project the manuscript's actual NC/SCP signatures, distinct from AXL-minus-MITF.
    sets=read(ROOT/'lineage_constraint_20261112/tables/normal_developmental_gene_sets.csv')
    sel=['Dev_NC_SCP_Core_Human','Dev_NC_SCP_Hub_Kastriti_GSE201257_Ortho','Disjoint_NC_SCP_Progenitor','Master_NC_Progenitor_TFs_Receptors','Dev_NC_FetalMel_Belote_GSE151091','Dev_Mature_Melanocyte_Human']
    genes=set(';'.join(sets[sets.signature.isin(sel)].genes).split(';'))
    expr=read(D/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in genes,index_col=0)
    expr.columns=[c.split(' (')[0] for c in expr]
    z=(expr-expr.mean())/expr.std()
    act=pd.DataFrame(index=z.index)
    coverage=[]
    for name in sel:
        gs=sets.set_index('signature').loc[name,'genes'].split(';');present=[g for g in gs if g in z]
        act[name]=z[present].mean(axis=1)
        coverage.append(dict(signature=name,n_requested=len(gs),n_present=len(present),missing=';'.join(g for g in gs if g not in z)))
    act=act.join(d[['GPX4','lineage_group','BRAF_status','PatientID']])
    save(pd.DataFrame(coverage),'basal_developmental_signature_coverage.csv')
    rows=[]
    for lin in ['Melanoma','Glioma']:
        for subset in ['all','V600E']:
            for name in sel:
                b=act[act.lineage_group.eq(lin)]
                if subset=='V600E': b=b[b.BRAF_status.eq('V600E')]
                b=b.dropna(subset=[name,'GPX4'])
                r,p=spearman(b[name],b.GPX4)
                lo,hi=bootrho(b[name],b.GPX4) if len(b)>=10 else (np.nan,np.nan)
                rows.append(dict(lineage=lin,subset=subset,signature=name,n=len(b),rho=r,p=p,CI_low=lo,CI_high=hi))
    r=pd.DataFrame(rows);r['BH_q_24_exploratory_tests']=bh(r.p);save(r,'basal_actual_NC_SCP_vs_GPX4_additional.csv')
    save(act.reset_index(),'basal_actual_developmental_scores.csv')
    # CTRP numerical validation and donor-grouped prediction sensitivity.
    c=read(T/'CTRP_corrected_model_join.csv')
    rows=[]
    for drug in ['ML210','RSL3','ML162','erastin']:
        a=c[c.lineage_group.eq('Glioma')][drug].dropna();b=c[c.lineage_group.eq('Melanoma')][drug].dropna()
        rows.append(dict(drug=drug,a='Glioma',b='Melanoma',**diffstats(a,b)))
    r=pd.DataFrame(rows);r['BH_q_4_drugs']=bh(r.MW_p);save(r,'CTRP_between_lineage_recalculation.csv')
    aa=c[c.lineage_group.eq('Melanoma')&~c.BRAF_status.eq('Unknown')].dropna(subset=['ML210','official_dediff','official_NRF2','official_GSH_defense']).copy()
    aa['V600E']=aa.BRAF_status.eq('V600E').astype(float)
    features={'BRAF_allele':['V600E'],'state':['official_dediff'],'state_and_defense':['V600E','official_dediff','official_NRF2','official_GSH_defense'],'state_and_disjoint_defense':['V600E','official_dediff','official_NRF2_disjoint','official_GSH_defense']}
    perfs=[];preds=[]
    def performance(name,pred,base,scheme):
        y=aa.ML210.to_numpy()
        perfs.append(dict(scheme=scheme,model=name,n_models=len(aa),n_patients=aa.PatientID.nunique(),RMSE=np.sqrt(mean_squared_error(y,pred)),R2_global_mean=r2_score(y,pred),Q2_out_of_fold_training_mean=1-np.sum((y-pred)**2)/np.sum((y-base)**2)))
        for mid,pat,obs,p in zip(aa.ModelID,aa.PatientID,y,pred):preds.append(dict(scheme=scheme,model=name,ModelID=mid,PatientID=pat,observed=obs,predicted=p))
    loo=LeaveOneOut()
    base=(aa.ML210.sum()-aa.ML210.to_numpy())/(len(aa)-1)
    for name,ff in features.items():
        pred=cross_val_predict(make_pipeline(StandardScaler(),RidgeCV(alphas=np.logspace(-3,3,13),cv=5)),aa[ff],aa.ML210,cv=loo)
        performance(name,pred,base,'original_LOO_reproduced')
    # Scaling and alpha selection are repeated inside each inner training fold;
    # inner and outer folds keep all cell models from the same patient together.
    groups=aa.PatientID.fillna(aa.ModelID).to_numpy()
    logo=LeaveOneGroupOut();y=aa.ML210.to_numpy();groupbase=np.empty(len(aa))
    splits=list(logo.split(aa,y,groups))
    for tr,te in splits: groupbase[te]=y[tr].mean()
    for name,ff in features.items():
        pred=np.empty(len(aa));X=aa[ff].to_numpy()
        for tr,te in splits:
            search=GridSearchCV(make_pipeline(StandardScaler(),Ridge()),{'ridge__alpha':np.logspace(-3,3,13)},scoring='neg_mean_squared_error',cv=GroupKFold(n_splits=5),n_jobs=1)
            search.fit(X[tr],y[tr],groups=groups[tr]);pred[te]=search.predict(X[te])
        performance(name,pred,groupbase,'strict_nested_leave_one_patient_out')
    save(pd.DataFrame(perfs),'CTRP_reproduced_and_grouped_CV_performance.csv')
    save(pd.DataFrame(preds),'CTRP_reproduced_and_grouped_CV_predictions.csv')
    # Age/histology/BRAF scope of baseline glioma screens versus transcriptome models.
    save(d[d.lineage_group.eq('Glioma')&d.BRAF_status.eq('V600E')][['CellLineName','Age','OncotreeSubtype','OncotreePrimaryDisease','GPX4']].rename_axis('ModelID').reset_index(), 'glioma_V600E_baseline_scope.csv')
    manifest=[]
    for p in dict.fromkeys(used):
        manifest.append(dict(path=str(p.relative_to(ROOT)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    save(pd.DataFrame(manifest),'input_manifest.csv')
    (OUT/'analysis_specification.json').write_text(json.dumps({'seed':SEED,'bootstrap_resamples':10000,'CI':'percentile 95%, independent-model or donor-median as labelled','allele_effect_direction':'V600E minus non-V600E','lineage_effect_direction':'glioma minus melanoma','actual_NC_signature_scores':'unweighted mean of gene-wise z-scores computed over all official expression models; basal cross-model exploratory association, not treatment-induced dependency','CV':'R2_global_mean uses observed grand mean denominator; Q2 uses each held-out fold training mean; strict nested patient CV scales only inner training data','python':platform.python_version()},indent=2),encoding='utf-8')
    print('DEPENDENCY_AUDIT_DONE')
    print(pd.DataFrame(perfs).to_string(index=False))

if __name__=='__main__':main()
