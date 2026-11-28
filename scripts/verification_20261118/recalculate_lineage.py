"""Independent numerical audit of frozen lineage signatures and source expression.

Run from any directory: python verification_20261118/lineage/recalculate_lineage.py
Outputs are confined to this audit directory. No original files are modified.
Percentile ranks, pseudocounts and gene exclusions are sensitivity analyses,
not newly prespecified confirmatory tests. Study and lineage remain confounded.
"""
from pathlib import Path
import hashlib, itertools, json, re, sys, os
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[1]
OLD = ROOT/'reanalysis_20261110'
SHARED = ROOT.parent/'05_public_data_preliminary'/'braf'
PREV = ROOT/'lineage_constraint_20261112'/'tables'
INPUTS = []
# Optional pure-Python Excel reader is retained with the historical analysis.
# Append after loading numerical packages so their compiled versions are stable.
sys.path.append(str(OLD/'.deps'))
if os.environ.get("BRAF_EXCEL_PACKAGES"):
    sys.path.append(os.environ["BRAF_EXCEL_PACKAGES"])

def record(p):
    INPUTS.append({'path': str(p), 'sha256': hashlib.sha256(p.read_bytes()).hexdigest(), 'bytes': p.stat().st_size})
    return p

def gene(g):
    g = str(g).strip().upper()
    return {'WARS':'WARS1','FSP1':'AIFM2','KIAA0101':'PCLAF','H2AFZ':'H2AZ1'}.get(g,g)

def exact_p(a,b):
    a,b = np.asarray(a),np.asarray(b)
    z = np.r_[a,b]; n = len(a); observed = abs(a.mean()-b.mean())
    null=[]
    for ids in itertools.combinations(range(len(z)),n):
        mask=np.zeros(len(z),bool);mask[list(ids)]=True
        null.append(abs(z[mask].mean()-z[~mask].mean()))
    return float(np.mean(np.asarray(null)>=observed-1e-12))

def compare(df, value='score'):
    a=df.loc[df.lineage=='Melanoma',value].dropna().to_numpy()
    b=df.loc[df.lineage=='Glioma',value].dropna().to_numpy()
    return {'n_melanoma':len(a),'n_glioma':len(b),'mean_melanoma':a.mean(),'mean_glioma':b.mean(),
            'min_melanoma':a.min(),'max_melanoma':a.max(),'min_glioma':b.min(),'max_glioma':b.max(),
            'difference':a.mean()-b.mean(),'nonoverlap':bool(a.min()>b.max() or a.max()<b.min()),
            'melanoma_positive':int((a>0).sum()),'glioma_positive':int((b>0).sum()),
            'exact_abs_mean_p':exact_p(a,b),
            'exact_MWU_p':stats.mannwhitneyu(a,b,alternative='two-sided',method='exact').pvalue}

def load_sources():
    units=[]
    def add(model,lineage,condition,matrix,pre,post,unit):
        units.append({'model':model,'lineage':lineage,'condition':condition,'matrix':matrix,
                      'pre':list(pre),'post':list(post),'source_unit':unit})
    for p in [OLD/'data/geo/GSE75299_CellLine.FPKM.batch1.xlsx',
              SHARED/'GSE103687_CellLine.FPKM.batch4.xlsx',SHARED/'GSE103688_CellLine.FPKM.batch3.xlsx']:
        d=pd.read_excel(record(p),sheet_name='FPKM').set_index('Gene')
        d.index=d.index.map(gene);d=d.groupby(level=0).mean().clip(lower=0)
        for model in ['M229','M238','M249','M395','M397','SKMEL28']:
            cols=[c for c in d.columns if c.startswith(model+'-')]
            pre=next((c for c in cols if c in [model+'-P-avg',model+'-P2',model+'-P3']),None)
            if pre is None: continue
            for state in ['BRAFi2D','DTP','DTPP','SDR']:
                post=next((c for c in cols if c in [model+'-'+state,model+'-'+state+'-avg']),None)
                if post: add(model,'Melanoma',state,d,[pre],[post],'FPKM')
    manifest=pd.read_csv(record(SHARED/'GSE249718_file_manifest.tsv'),sep='\t')
    counts={};groups={}
    for r in manifest.itertuples(index=False):
        q=pd.read_csv(record(SHARED/r.filename),sep='\t',usecols=['name','num_reads'])
        counts[r.gsm]=q.set_index('name').num_reads
        title=r.title.lower()
        groups[r.gsm]='control' if '5d dmso' in title else ('on_drug' if 'withdrawal' not in title else 'withdrawal_'+re.search(r'\+ (0\.5h|2h|6h|24h|72h)',title).group(1))
    counts=pd.DataFrame(counts).fillna(0);counts.index=counts.index.map(gene);counts=counts.groupby(level=0).sum()
    cpm=counts.div(counts.sum(axis=0),axis=1)*1e6
    for cond in set(groups.values())-{'control'}:
        add('BT-40','Glioma','on_drug_5d' if cond=='on_drug' else cond,cpm,
            [c for c,g in groups.items() if g=='control'],[c for c,g in groups.items() if g==cond],'CPM')
    d=pd.read_csv(record(SHARED/'GSE287972_STN49_gene_count.csv.gz'))
    cols=[c for c in d if re.match(r'^(CTRL|BMi)',c)]
    counts=d[cols].apply(pd.to_numeric);counts.index=d.gene_name.map(gene);counts=counts.groupby(level=0).sum()
    cpm=counts.div(counts.sum(axis=0),axis=1)*1e6
    for tp in ['24','48']:
        add('STN-49','Glioma','BRAFi_MEKi_'+tp+'h',cpm,[c for c in cols if 'CTRL' in c and tp in c],
            [c for c in cols if 'BMi' in c and tp in c],'CPM')
    d=pd.read_csv(record(OLD/'data/geo/GSM8756617_aGBM5_gene_count.csv.gz'))
    cols=[c for c in d if c.startswith('SU-aGBM5')]
    counts=d[cols].apply(pd.to_numeric);counts.index=d.HGNC.map(gene);counts=counts.groupby(level=0).sum()
    cpm=counts.div(counts.sum(axis=0),axis=1)*1e6
    for tp in ['24','48']:
        add('SU-aGBM5','Glioma','BRAFi_MEKi_'+tp+'h',cpm,[c for c in cols if 'DMSO' in c],
            [c for c in cols if 'DT'+tp in c],'CPM')
    return units

def subset(df,regime):
    if regime=='Primary':
        mask=((df.lineage=='Melanoma')&(df.condition=='DTP'))|((df.lineage=='Glioma')&df.condition.isin(['on_drug_5d','BRAFi_MEKi_48h']))
    elif regime=='Original_acute_with_5d_BT40':
        mask=((df.lineage=='Melanoma')&(df.condition=='BRAFi2D'))|((df.lineage=='Glioma')&df.condition.isin(['on_drug_5d','BRAFi_MEKi_24h']))
    elif regime=='Strict_48h_no_BT40':
        mask=((df.lineage=='Melanoma')&(df.condition=='BRAFi2D'))|((df.lineage=='Glioma')&(df.condition=='BRAFi_MEKi_48h'))
    elif regime=='24h_glioma_48h_melanoma_no_BT40':
        mask=((df.lineage=='Melanoma')&(df.condition=='BRAFi2D'))|((df.lineage=='Glioma')&(df.condition=='BRAFi_MEKi_24h'))
    else: raise ValueError(regime)
    return df.loc[mask]

def main():
    OUT.mkdir(exist_ok=True,parents=True)
    frozen=pd.read_csv(record(PREV/'normal_developmental_gene_sets.csv'))
    sigs=dict(zip(frozen.signature,frozen.genes.str.split(';')))
    sigs['Master_NC_TF_only_excluding_receptors']=[g for g in sigs['Master_NC_Progenitor_TFs_Receptors'] if g not in ['NGFR','GFRA1','GFRA2']]
    sigs['NC_core_without_FOXD3_NGFR_SOX10']=[g for g in sigs['Dev_NC_SCP_Core_Human'] if g not in ['FOXD3','NGFR','SOX10']]
    shared=set(sigs['Shared_Schwann_CNS_Myelin_Glial_Effectors'])
    sigs['Disjoint_NC_without_shared_myelin_effectors']=[g for g in sigs['Disjoint_NC_SCP_Progenitor'] if g not in shared]
    units=load_sources()
    common=set.intersection(*(set(u['matrix'].index) for u in units))
    genes=sorted(common)
    pd.Series(genes,name='gene').to_csv(OUT/'common_gene_universe.csv',index=False)
    delta_records=[]; score_records=[]; coverage=[]
    transforms=['original_log2_plus1','common_log2_plus1','common_log2_plus0.1','common_log2_plus10','common_within_sample_percentile_rank']
    for u in units:
        for transform in transforms:
            d=u['matrix'] if transform=='original_log2_plus1' else u['matrix'].loc[genes]
            if transform.endswith('percentile_rank'): x=d.rank(axis=0,method='average',pct=True)
            else: x=np.log2(d+({'common_log2_plus0.1':.1,'common_log2_plus10':10}.get(transform,1.0)))
            delta=x[u['post']].mean(axis=1)-x[u['pre']].mean(axis=1)
            meta={k:u[k] for k in ['model','lineage','condition','source_unit']}
            for name,gs in sigs.items():
                present=delta.index.intersection(gs)
                score_records.append({**meta,'transform':transform,'feature':name,'score':delta.loc[present].mean(),'genes_measured':len(present)})
                if transform=='original_log2_plus1':coverage.append({**meta,'feature':name,'n_defined':len(gs),'n_measured':len(present),'missing_genes':';'.join(sorted(set(gs)-set(present)))})
            if transform=='original_log2_plus1':
                for g,value in delta.items(): delta_records.append({**meta,'gene':g,'delta':value})
    scores=pd.DataFrame(score_records);scores.to_csv(OUT/'independent_scores_all_transforms.csv',index=False)
    pd.DataFrame(coverage).to_csv(OUT/'signature_coverage.csv',index=False)
    deltas=pd.DataFrame(delta_records);deltas.to_csv(OUT/'gene_deltas_original_scale.csv.gz',index=False,compression='gzip')
    results=[];lom=[]
    for regime in ['Primary','Original_acute_with_5d_BT40','Strict_48h_no_BT40','24h_glioma_48h_melanoma_no_BT40']:
        ds=subset(scores,regime)
        for (transform,feature),group in ds.groupby(['transform','feature']):
            results.append({'regime':regime,'transform':transform,'feature':feature,**compare(group)})
            if transform=='original_log2_plus1' and regime=='Primary':
                for model in group.model:
                    rest=group[group.model!=model]
                    n_mel=(rest.lineage=='Melanoma').sum();n_total=len(rest)
                    floor=1/len(list(itertools.combinations(range(n_total),n_mel)))
                    comp=compare(rest)
                    lom.append({'regime':regime,'feature':feature,'dropped_model':model,'combinatorial_floor':floor,
                                'attains_abs_mean_floor':abs(comp['exact_abs_mean_p']-floor)<1e-12,**comp})
    contrasts=pd.DataFrame(results);contrasts.to_csv(OUT/'sensitivity_contrasts.csv',index=False)
    pd.DataFrame(lom).to_csv(OUT/'independent_LOMO.csv',index=False)
    original=pd.read_csv(record(PREV/'human_model_reciprocal_lineage_scores.csv'))
    prior=original.melt(id_vars=['model_id','condition_or_contrast'],value_vars=[g for g in frozen.signature],var_name='feature',value_name='prior_score')
    check=scores[scores['transform']=='original_log2_plus1'].merge(prior,left_on=['model','condition','feature'],right_on=['model_id','condition_or_contrast','feature'])
    check['absolute_error']=(check.score-check.prior_score).abs()
    check.to_csv(OUT/'source_rescoring_agreement.csv',index=False)
    tests=pd.read_csv(record(PREV/'cross_lineage_hypothesis_tests.csv'))
    tests['BH_47_within_regime']=tests.groupby('regime').exact_perm_p_84.transform(lambda v:multipletests(v,method='fdr_bh')[1])
    tests['BH_94_both_regimes']=multipletests(tests.exact_perm_p_84,method='fdr_bh')[1]
    tests.to_csv(OUT/'full_catalog_multiplicity.csv',index=False)
    # Leave-one-gene-out over the primary raw-scale contrasts, excluding composite axes.
    pd_primary=subset(deltas,'Primary'); drop_records=[]
    for feature in ['Dev_NC_SCP_Core_Human','Disjoint_NC_SCP_Progenitor','Master_NC_Progenitor_TFs_Receptors',
                    'Dev_NC_FetalMel_Belote_GSE151091','Dev_NC_SCP_Hub_Kastriti_GSE201257_Ortho','GSH_Defense']:
        gs=sigs[feature]
        for removed in gs:
            sub=pd_primary[pd_primary.gene.isin(set(gs)-{removed})]
            means=sub.groupby(['model','lineage','condition'],as_index=False).delta.mean().rename(columns={'delta':'score'})
            drop_records.append({'feature':feature,'removed_gene':removed,**compare(means)})
    drop=pd.DataFrame(drop_records);drop.to_csv(OUT/'leave_one_gene_out.csv',index=False)
    drop.groupby('feature').agg(n_gene_drops=('removed_gene','size'),n_nonoverlap=('nonoverlap','sum'),
            min_difference=('difference','min'),max_difference=('difference','max'),min_p=('exact_abs_mean_p','min'),max_p=('exact_abs_mean_p','max')).to_csv(OUT/'leave_one_gene_out_summary.csv')
    pd.DataFrame(INPUTS).drop_duplicates('path').to_csv(OUT/'input_manifest_sha256.csv',index=False)
    summary={'common_gene_count':len(common),'n_source_contrasts':len(units),'rescored_values':len(check),
             'maximum_absolute_rescoring_error':check.absolute_error.max(),
             'runtime_python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,
             'notes':['No original files changed','All new sensitivity analyses exploratory',
                      'No transform removes the confounding of lineage with study, assay and treatment',
                      'Percentile rank compares relative abundance; it is not absolute RNA quantification or a complete CPM/FPKM harmonization']}
    (OUT/'execution_summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))
    print(contrasts[(contrasts.regime=='Primary')&(contrasts['transform']=='original_log2_plus1')][['feature','mean_melanoma','mean_glioma','exact_abs_mean_p','nonoverlap']].to_string(index=False))

if __name__=='__main__': main()
