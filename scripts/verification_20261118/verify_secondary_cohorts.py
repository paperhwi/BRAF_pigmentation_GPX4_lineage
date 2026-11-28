"""Recalculate two secondary clinical cohorts without executing legacy writers."""
from pathlib import Path
import datetime,gzip,hashlib,itertools,json,re,sys,urllib.request
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[1]
SHARED=ROOT.parent/'05_public_data_preliminary/braf'
OUT.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def canonical(g):return {'WARS':'WARS1','FSP1':'AIFM2','KIAA0101':'PCLAF','H2AFZ':'H2AZ1'}.get(str(g).upper(),str(g).upper())
def sf(v):
    v=np.asarray(v,float);v=v[np.isfinite(v)]
    signs=np.asarray(list(itertools.product([-1.,1.],repeat=len(v))))
    return float(np.mean(np.abs(signs@v/len(v))>=abs(v.mean())-1e-12))

def download_verify(spec):
    accession,filename=spec
    prefix=accession[:-3]+'nnn'
    url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{prefix}/{accession}/suppl/{filename}'
    dest=OUT/filename
    row={'accession':accession,'url':url,'local_original':str(SHARED/filename),'fresh_copy':str(dest),'retrieved_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
    try:
        b=urllib.request.urlopen(url,timeout=90).read();dest.write_bytes(b)
        row.update({'ok':True,'fresh_bytes':len(b),'fresh_sha256':sha(dest),'original_sha256':sha(SHARED/filename),'byte_identical':b==(SHARED/filename).read_bytes()})
    except Exception as exc:row.update({'ok':False,'error':repr(exc)})
    return row

def parse_soft(path,acc):
    s=gzip.open(path,'rt',encoding='utf8',errors='replace').read()
    series=s.split('^SAMPLE = ')[0]
    (OUT/(acc+'_series_provenance.txt')).write_text('\n'.join(x for x in series.splitlines() if x.startswith(('!Series_title','!Series_summary','!Series_overall_design','!Series_supplementary_file','!Series_pubmed_id'))),encoding='utf8')
    rows=[]
    for block in re.split(r'(?=\^SAMPLE = )',s):
        if not block.startswith('^SAMPLE'):continue
        gsm=re.search(r'^\^SAMPLE = (.+)',block,re.M).group(1).strip()
        title=re.search(r'^!Sample_title = (.+)',block,re.M).group(1).strip()
        chars={}
        for v in re.findall(r'^!Sample_characteristics_ch1 = (.+)',block,re.M):
            if ': ' in v:k,value=v.split(': ',1);chars[k]=value
        row={'cohort':acc,'gsm':gsm,'title':title,**chars}
        row['treatment_protocol']=' | '.join(re.findall(r'^!Sample_treatment_protocol_ch1 = (.+)',block,re.M))
        row['processing']=' | '.join(re.findall(r'^!Sample_data_processing = (.+)',block,re.M))
        rows.append(row)
    return pd.DataFrame(rows)

def scores_from_pairs(pairs,label,variant,sigs):
    rows=[]
    for pid,pre,post in pairs:
        pre=pre.copy();post=post.copy()
        pre.index=pre.index.map(canonical);post.index=post.index.map(canonical)
        pre=pre.groupby(level=0).mean();post=post.groupby(level=0).mean()
        common=pre.index.intersection(post.index);delta=post.loc[common]-pre.loc[common]
        for name,gs in sigs.items():
            present=common.intersection(gs)
            rows.append({'cohort':label,'variant':variant,'patient_id':pid,'feature':name,'n_genes':len(present),
                         'baseline_score':pre.loc[present].mean(),'post_score':post.loc[present].mean(),'delta':delta.loc[present].mean()})
    return rows

def main():
    sigtable=pd.read_csv(ROOT/'lineage_constraint_20261112/tables/normal_developmental_gene_sets.csv')
    sigs=dict(zip(sigtable.signature,sigtable.genes.str.split(';')))
    with ThreadPoolExecutor(max_workers=2) as pool:
        provenance=list(pool.map(download_verify,[('GSE77940','GSE77940_pre_post_melanoma.xlsx'),('GSE196434','GSE196434_MR_GEO_rawdata.txt.gz')]))
    pd.DataFrame(provenance).to_csv(OUT/'official_supplement_hash_verification.csv',index=False)
    # Prefer fresh official files after verifying byte identity; retain the local
    # snapshot only as a documented fallback should the public endpoint fail.
    def supplied(name):return OUT/name if (OUT/name).exists() else SHARED/name
    meta779=parse_soft(SHARED/'GSE77940_family.soft.gz','GSE77940')
    meta196=parse_soft(SHARED/'GSE196434_family.soft.gz','GSE196434')
    r779=pd.read_excel(supplied('GSE77940_pre_post_melanoma.xlsx'))
    expression_columns=[c for c in r779 if c!='Gene Symbol']
    x=r779[expression_columns].apply(pd.to_numeric,errors='coerce').clip(lower=0)
    x=np.log2(x+.1);x.index=r779['Gene Symbol'].astype(str).str.upper();x=x.groupby(level=0).mean()
    pairs779=[];pairmanifest=[]
    for pid in range(1,7):
        pres=[c for c in x if c.lower().startswith(f'patient {pid} pre')]
        posts=[c for c in x if c.lower().startswith(f'patient {pid} post')]
        assert len(pres)==len(posts)==1,(pid,pres,posts)
        pairs779.append((f'P{pid}',x[pres].mean(axis=1),x[posts].mean(axis=1)))
        pairmanifest.append({'cohort':'GSE77940','patient_id':f'P{pid}','pre_columns':';'.join(pres),'post_columns':';'.join(posts),'n_pre':len(pres),'n_post':len(posts)})
    score_rows=scores_from_pairs(pairs779,'GSE77940_pre_post_relapse','RPKM_log2_plus0.1',sigs)
    meta779['patient_id']=meta779.title.str.extract(r'patient (\d+)',expand=False).map(lambda s:'P'+s)
    meta779['phase']=np.where(meta779.title.str.contains('pre-treatment',case=False),'PRE','POST_RELAPSE')
    meta779['selected_pair']=True
    # Reconstruct the original nine patient pairs from the explicit S4 patient ID,
    # not the newer bracketed pt label in the GEO sample title.
    idkey=[c for c in meta196 if c.startswith('pt id-tm id')]
    assert len(idkey)==1
    meta196['patient_id']=meta196[idkey[0]].str.split('-').str[0]
    meta196['phase']=meta196.sample_class.str.split().str[0].str.upper()
    meta196['matrix_column']=meta196.title.str.split().str[0]
    counts=pd.read_csv(supplied('GSE196434_MR_GEO_rawdata.txt.gz'),sep='\t').set_index('GENE_ID').apply(pd.to_numeric,errors='coerce')
    h=pd.read_csv(SHARED/'hgnc_complete_set.txt',sep='\t',low_memory=False).dropna(subset=['symbol','ensembl_gene_id'])
    emap={str(e).split('.')[0]:str(s).upper() for s,e in zip(h.symbol,h.ensembl_gene_id)}
    mapped=pd.Index([emap.get(str(i).split('.')[0],'') for i in counts.index])
    keep=mapped!=''; selected=counts.loc[keep].copy();selected.index=mapped[keep]
    # The source matrix appends five HTSeq assignment counters. These are NOT
    # gene-expression features and must never enter a CPM library denominator.
    gene_rows=counts.index.to_series().str.match(r'^ENSG\d+(?:\.\d+)?(?:_PAR_Y)?$').to_numpy()
    assigned_lib=counts.loc[gene_rows].sum(axis=0)
    denominators={'original_mapped_gene_denominator':selected.sum(axis=0),
                  'all_gene_assigned_denominator':assigned_lib}
    fraction=selected.sum(axis=0)/assigned_lib
    qc=counts.loc[~gene_rows]
    qc.to_csv(OUT/'GSE196434_HTSeq_assignment_counters.csv')
    pd.DataFrame({'sample':counts.columns,'mapped_fraction_of_gene_assigned_counts':fraction.values,
                  'all_supplied_rows_including_QC':counts.sum(axis=0).values,
                  'gene_assigned_reads':assigned_lib.values,'mapped_reads':selected.sum(axis=0).values,
                  'QC_counter_total':qc.sum(axis=0).values}).to_csv(OUT/'GSE196434_library_denominator_audit.csv',index=False)
    by=defaultdict(lambda:defaultdict(list))
    for r in meta196.itertuples(index=False):
        if r.matrix_column in counts:by[r.patient_id][r.phase].append(r.matrix_column)
    paired_ids=sorted(pid for pid,ph in by.items() if ph.get('PRE') and ph.get('POST'))
    assert len(paired_ids)==9,paired_ids
    meta196['selected_pair']=meta196.patient_id.isin(paired_ids)&meta196.matrix_column.isin(counts.columns)
    for pid in paired_ids:
        pairmanifest.append({'cohort':'GSE196434','patient_id':pid,'pre_columns':';'.join(by[pid]['PRE']),'post_columns':';'.join(by[pid]['POST']),'n_pre':len(by[pid]['PRE']),'n_post':len(by[pid]['POST'])})
    for variant,lib in denominators.items():
        expr=np.log2(selected.div(lib,axis=1)*1e6+1).groupby(level=0).mean()
        pairs=[(pid,expr[by[pid]['PRE']].mean(axis=1),expr[by[pid]['POST']].mean(axis=1)) for pid in paired_ids]
        score_rows.extend(scores_from_pairs(pairs,'GSE196434_PRE_POST',variant,sigs))
    # Preferred standard pipeline: preserve all assigned ENSG counts in the
    # library denominator, aggregate duplicated gene symbols on the linear
    # count scale, then transform. Unmapped ENSG genes remain in the denominator.
    aggregated=selected.groupby(level=0).sum()
    preferred_expr=np.log2(aggregated.div(assigned_lib,axis=1)*1e6+1)
    preferred_pairs=[(pid,preferred_expr[by[pid]['PRE']].mean(axis=1),preferred_expr[by[pid]['POST']].mean(axis=1)) for pid in paired_ids]
    score_rows.extend(scores_from_pairs(preferred_pairs,'GSE196434_PRE_POST','gene_assigned_symbol_sum_before_log',sigs))
    allscores=pd.DataFrame(score_rows);allscores.to_csv(OUT/'secondary_patient_scores.csv',index=False)
    summary=[]
    for (cohort,variant,feature),g in allscores.groupby(['cohort','variant','feature']):
        vals=g.delta.to_numpy()
        summary.append({'cohort':cohort,'variant':variant,'feature':feature,'n_patients':len(vals),
                        'mean_delta':vals.mean(),'median_delta':np.median(vals),'n_positive':int((vals>0).sum()),
                        'exact_signflip_p':sf(vals)})
    stats=pd.DataFrame(summary)
    stats['BH_26_modules_within_cohort_variant']=stats.groupby(['cohort','variant']).exact_signflip_p.transform(lambda p:multipletests(p,method='fdr_bh')[1])
    stats.to_csv(OUT/'secondary_paired_tests.csv',index=False)
    pd.concat([meta779,meta196],ignore_index=True).to_csv(OUT/'secondary_sample_metadata_manifest.csv',index=False)
    pd.DataFrame(pairmanifest).to_csv(OUT/'secondary_pair_manifest.csv',index=False)
    # Compare only expression outcomes, never __n coverage metadata, with the
    # stored lineage-analysis summaries.
    prev=pd.read_csv(ROOT/'lineage_constraint_20261112/tables/clinical_melanoma_patient_reciprocal_scores.csv')
    prev=prev[prev.cohort.isin(['GSE77940_pre_post_relapse','GSE196434_PRE_POST'])]
    previous=prev.melt(id_vars=['cohort','patient_id'],value_vars=list(sigs),var_name='feature',value_name='prior_delta')
    original=allscores[(allscores.variant=='RPKM_log2_plus0.1')|(allscores.variant=='original_mapped_gene_denominator')]
    agreement=original.merge(previous,on=['cohort','patient_id','feature'],validate='one_to_one')
    agreement['absolute_delta_error']=abs(agreement.delta-agreement.prior_delta)
    agreement.to_csv(OUT/'secondary_original_score_agreement.csv',index=False)
    oldsummary=pd.read_csv(ROOT/'lineage_constraint_20261112/tables/clinical_melanoma_cohort_reciprocal_summary.csv')
    invalid=oldsummary[oldsummary.feature.str.endswith('__n')]
    invalid.to_csv(OUT/'legacy_invalid_tests_of_gene_coverage.csv',index=False)
    execution={'n_GSE77940_pairs':len(pairs779),'n_GSE196434_pairs':len(paired_ids),'n_scores_reproduced':len(agreement),
               'maximum_absolute_delta_error':agreement.absolute_delta_error.max(),
               'original_GSE196434_rows':len(counts),'gene_assigned_rows':int(gene_rows.sum()),
               'nonexpression_HTSeq_counter_rows':counts.index[~gene_rows].tolist(),'mapped_rows':int(keep.sum()),
               'unique_mapped_symbols':int(selected.index.nunique()),
               'duplicate_symbol_rows_beyond_first':int(len(selected)-selected.index.nunique()),
               'min_mapped_fraction_of_gene_assigned_counts':float(fraction.min()),
               'max_mapped_fraction_of_gene_assigned_counts':float(fraction.max()),
               'legacy_nonexpression_coverage_tests':len(invalid),'public_file_matches':provenance}
    (OUT/'execution_summary.json').write_text(json.dumps(execution,indent=2,ensure_ascii=False),encoding='utf8')
    print(json.dumps({k:v for k,v in execution.items() if k!='public_file_matches'},indent=2))
    print(stats[stats.feature.isin(['Dev_NC_SCP_Core_Human','Master_NC_Progenitor_TFs_Receptors'])].to_string(index=False))

if __name__=='__main__':main()
