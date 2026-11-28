"""Rebuild raw count matrices and clinical paired scores for the Nov18 verification.

All outputs are task-local. Source counts and prior deliverables remain untouched.
"""
from pathlib import Path
import sys,os,re,json,hashlib,itertools,importlib.metadata
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'reanalysis_20261110/.deps'))
os.environ.setdefault('OMP_NUM_THREADS','1');os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np,pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
OUT=Path(__file__).resolve().parent
COUNT=OUT/'count_de';COUNT.mkdir(exist_ok=True)
CLIN=OUT/'clinical';CLIN.mkdir(exist_ok=True)
SHARED=ROOT.parent/'05_public_data_preliminary/braf'
OLD=ROOT/'reanalysis_20261110/tables'
used=[]
def read(p,**kw):
    used.append(Path(p));return pd.read_csv(p,**kw)
def gene(g):
    g=str(g).upper();return {'WARS':'WARS1','FSP1':'AIFM2'}.get(g,g)
def build_counts():
    results={};rows=[]
    manifest=read(SHARED/'GSE249718_file_manifest.tsv',sep='\t')
    cc={};gr={}
    for r in manifest.itertuples(index=False):
        d=read(SHARED/r.filename,sep='\t',usecols=['name','num_reads'])
        cc[r.gsm]=d.set_index('name').num_reads
        title=r.title.lower()
        gr[r.gsm]='control' if '5d dmso' in title else 'on_drug' if 'withdrawal' not in title else 'withdrawal_'+re.search(r'\+ (0\.5h|2h|6h|24h|72h)',title).group(1)
    raw=pd.DataFrame(cc).fillna(0)
    results['BT40']=(raw,gr,[('BT40_on_drug','on_drug','control')])
    for model,p,gcol in [('STN49',SHARED/'GSE287972_STN49_gene_count.csv.gz','gene_name'),('aGBM5',ROOT/'reanalysis_20261110/data/geo/GSM8756617_aGBM5_gene_count.csv.gz','HGNC')]:
        d=read(p)
        if model=='STN49':
            cols=[c for c in d if re.match(r'^(CTRL|BMi)',c)]
            groups={c:('ctrl' if c.startswith('CTRL') else 'treat')+re.search(r'(24|48)',c).group(1) for c in cols}
            contrasts=[('STN49_24h','treat24','ctrl24'),('STN49_48h','treat48','ctrl48')]
        else:
            cols=[c for c in d if c.startswith('SU-aGBM5')]
            groups={c:'control' if 'DMSO' in c else 'treat24' if 'DT24' in c else 'treat48' for c in cols}
            contrasts=[('aGBM5_24h_vs_control48h','treat24','control'),('aGBM5_48h','treat48','control')]
        results[model]=(d.set_index(gcol)[cols],groups,contrasts)
    for model,(raw,groups,contrasts) in results.items():
        raw.index=raw.index.map(gene);raw=raw.groupby(level=0).sum()
        assert raw.notna().all().all() and (raw>=0).all().all()
        integer=raw.astype(int)
        kept=integer.loc[(integer>=10).sum(axis=1)>=2]
        prior=read(OLD/f'{model}_raw_counts.csv.gz',index_col=0)
        assert set(kept.index)==set(prior.index) and set(kept.columns)==set(prior.columns)
        err=(kept-prior).abs().to_numpy().max()
        assert err==0
        meta=pd.DataFrame({'condition':[groups[c] for c in kept.columns]},index=kept.columns)
        oldmeta=read(OLD/f'{model}_samples.csv',index_col=0)
        assert meta.equals(oldmeta.loc[meta.index])
        rows.append({'model':model,'raw_genes':len(raw),'retained_genes':len(kept),'libraries':len(kept.columns),'fractional_entries':int((raw.to_numpy()!=integer.to_numpy()).sum()),'fractional_total_removed_by_historical_int_cast':float((raw-integer).to_numpy().sum()),'saved_count_max_difference':int(err),'design_agreement':True})
        kept.to_csv(COUNT/f'{model}_source_rebuilt_counts.csv.gz');meta.to_csv(COUNT/f'{model}_source_rebuilt_design.csv')
        yield model,kept,meta,contrasts
    pd.DataFrame(rows).to_csv(COUNT/'source_matrix_agreement.csv',index=False)

target='GPX4 GCLC GCLM GSS GSR SLC7A11 SLC3A2 ACSL4 FOXD3 TFAP2A TFAP2B PAX3 NGFR SOX10 PDGFRA MBP GFAP'.split()
check=[];target_rows=[]
for model,c,m,contrasts in build_counts():
    print('FITTING_FROM_SOURCE',model,c.shape,flush=True)
    dds=DeseqDataSet(counts=c.T,metadata=m,design='~condition',refit_cooks=True,n_cpus=1,quiet=True);dds.deseq2()
    for label,t,r in contrasts:
        ds=DeseqStats(dds,contrast=['condition',t,r],n_cpus=1,quiet=True);ds.summary();res=ds.results_df
        res.index.name='gene';res.to_csv(COUNT/f'DE_{label}.csv.gz')
        previous=read(ROOT/'audit_20261117/count_de'/f'DE_{label}.csv.gz',index_col=0)
        row={'model':model,'contrast':label,'genes':len(res)}
        for col in ['baseMean','log2FoldChange','lfcSE','stat','pvalue','padj']:
            a,b=res[col],previous.loc[res.index,col]
            assert a.isna().equals(b.isna())
            row[col+'_max_abs_difference']=float((a-b).abs().max())
            assert row[col+'_max_abs_difference']<1e-8
        check.append(row)
        for g in target:
            if g in res.index:target_rows.append({'model':model,'contrast':label,'gene':g,**res.loc[g].to_dict(),'n_treated':int((m.condition==t).sum()),'n_control':int((m.condition==r).sum())})
        print('REFIT_DONE',label,flush=True)
pd.DataFrame(check).to_csv(COUNT/'DE_repeat_agreement.csv',index=False)
pd.DataFrame(target_rows).to_csv(COUNT/'target_results.csv',index=False)

def sf(v):
    v=np.asarray(v,float);null=np.array(list(itertools.product([-1.,1.],repeat=len(v))))@v/len(v)
    return float((np.abs(null)>=abs(v.mean())-1e-12).mean())
signature_table=read(ROOT/'lineage_constraint_20261112/tables/normal_developmental_gene_sets.csv')
sets={r.signature:r.genes.split(';') for r in signature_table.itertuples(index=False)}
sets={k:sets[k] for k in ['Dev_NC_SCP_Core_Human','Disjoint_NC_SCP_Progenitor','Master_NC_Progenitor_TFs_Receptors','Dev_NC_FetalMel_Belote_GSE151091','GSH_Defense']}
sets.update({'T_NK_markers':'CD3D CD3E CD8A NKG7 GNLY PRF1 GZMB'.split(),'Macrophage_markers':'CD14 CD68 CSF1R C1QA C1QB TYROBP LYZ'.split(),'Melanocytic_markers':'MLANA PMEL TYR TYRP1 DCT SLC45A2 GPR143 TRPM1 OCA2 MITF MIA GPNMB'.split(),**{g:[g] for g in ['GPX4','SLC7A11','FOXD3','SOX10']}})
raw=read(SHARED/'GSE75299_PatientFPKM.txt.gz',sep='\t').set_index('Gene');raw.index=raw.index.astype(str).str.upper();raw=raw.groupby(level=0).mean()
patients=[];summaries=[];timing=[]
for subset,limit in [('all_on_treatment',10000),('on_treatment_le28d',28)]:
    for offset in [1.,.1]:
        mat=np.log2(raw+offset);paired=[]
        for pt in sorted({s.split('-')[0] for s in mat}):
            pre=[s for s in mat if s==pt+'-baseline'];post=[]
            for s in mat:
                mo=re.fullmatch(re.escape(pt)+r'-D(\d+)[A-Z]?',s)
                if mo and int(mo.group(1))<=limit:post.append(s)
            if not pre or not post:continue
            if offset==1:timing.append({'subset':subset,'patient':pt,'baseline':';'.join(pre),'on_treatment':';'.join(post)})
            for feature,genes in sets.items():
                g=mat.index.intersection(genes);baseline=float(mat.loc[g,pre].to_numpy().mean());on=float(mat.loc[g,post].to_numpy().mean())
                paired.append({'subset':subset,'offset':offset,'patient':pt,'feature':feature,'baseline_score':baseline,'on_treatment_score':on,'delta':on-baseline,'n_genes':len(g)})
        d=pd.DataFrame(paired);patients.extend(paired);family=[]
        for f,g in d.groupby('feature',sort=False):
            family.append({'subset':subset,'offset':offset,'feature':f,'n_patients':len(g),'mean_delta':g.delta.mean(),'p_signflip':sf(g.delta),'n_positive':int((g.delta>0).sum())})
        q=multipletests([x['p_signflip'] for x in family],method='fdr_bh')[1]
        for r,qq in zip(family,q):r['q_BH_12_features']=float(qq)
        summaries.extend(family)
pd.DataFrame(patients).to_csv(CLIN/'patient_scores.csv',index=False);s=pd.DataFrame(summaries);s.to_csv(CLIN/'paired_tests.csv',index=False);pd.DataFrame(timing).to_csv(CLIN/'timing.csv',index=False)
prior=read(ROOT/'audit_20261117/clinical/patient_paired_sensitivity_summary.csv')
merged=s.merge(prior,on=['subset','offset','feature'],suffixes=('_new','_old'),validate='one_to_one')
clinical_check=[]
for field in ['mean_delta','p_signflip','q_BH_12_features','n_patients','n_positive']:
    error=float((merged[field+'_new']-merged[field+'_old']).abs().max());assert error<1e-12
    clinical_check.append({'field':field,'rows':len(merged),'max_abs_difference':error})
pd.DataFrame(clinical_check).to_csv(CLIN/'repeat_agreement.csv',index=False)

manifest=[{'path':str(p.relative_to(ROOT)) if p.is_relative_to(ROOT) else str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'bytes':p.stat().st_size} for p in dict.fromkeys(used)]
(OUT/'count_clinical_input_manifest.json').write_text(json.dumps({'inputs':manifest,'versions':{x:importlib.metadata.version(x) for x in ['numpy','pandas','scipy','pydeseq2']}},indent=2),encoding='utf-8')
print('ALL_SOURCE_COUNT_AND_CLINICAL_CHECKS_PASS',flush=True)
