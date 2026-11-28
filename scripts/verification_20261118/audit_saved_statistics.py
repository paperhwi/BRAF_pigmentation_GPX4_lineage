"""Recompute all existing 47-feature statistics and the eight LOMO claims."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests
from recalculate_lineage import exact_p, compare, subset, PREV, OUT

d=pd.read_csv(PREV/'human_model_reciprocal_lineage_scores.csv').rename(columns={'model_id':'model','tumor_lineage':'lineage','condition_or_contrast':'condition'})
d['lineage']=d.lineage.map(lambda x:'Melanoma' if x.startswith('Melanoma') else 'Glioma')
old=pd.read_csv(PREV/'cross_lineage_hypothesis_tests.csv')
rows=[]
for r in old.itertuples(index=False):
    regime='Primary' if r.regime.startswith('Primary') else 'Original_acute_with_5d_BT40'
    group=subset(d,regime).rename(columns={r.feature:'score'})
    c=compare(group)
    rows.append({'regime':regime,'feature':r.feature,'previous_p':r.exact_perm_p_84,
                 'p_absolute_error':abs(r.exact_perm_p_84-c['exact_abs_mean_p']),**c})
results=pd.DataFrame(rows)
results['BH_47_within_regime']=results.groupby('regime').exact_abs_mean_p.transform(lambda x:multipletests(x,method='fdr_bh')[1])
results['BH_94_both_regimes']=multipletests(results.exact_abs_mean_p,method='fdr_bh')[1]
results.to_csv(OUT/'all_94_statistics_recalculated.csv',index=False)
features=['Dev_NC_SCP_Core_Human','Disjoint_NC_SCP_Progenitor','Dev_NC_FetalMel_Belote_GSE151091',
          'Dev_NC_SCP_Hub_Kastriti_GSE201257_Ortho','Master_NC_Progenitor_TFs_Receptors',
          'gene_NGFR','gene_MITF','GSH_Defense']
primary=subset(d,'Primary')
lomo=[]
for feature in features:
    for model in primary.model:
        group=primary.loc[primary.model!=model].rename(columns={feature:'score'})
        c=compare(group)
        floor=1/(56 if len(group[group.lineage=='Melanoma'])==5 else 28)
        lomo.append({'feature':feature,'dropped_model':model,'floor':floor,
                     'attains_floor':abs(c['exact_abs_mean_p']-floor)<1e-12,**c})
ld=pd.DataFrame(lomo);ld.to_csv(OUT/'eight_claims_LOMO_recalculated.csv',index=False)
summary=ld.groupby('feature').agg(n_subsets=('dropped_model','size'),n_nonoverlap=('nonoverlap','sum'),
                                n_at_floor=('attains_floor','sum'),min_p=('exact_abs_mean_p','min'),max_p=('exact_abs_mean_p','max'))
summary.to_csv(OUT/'eight_claims_LOMO_summary.csv')
print('All 94 tests max abs error:',results.p_absolute_error.max())
print(summary.to_string())
