"""Fully nested construction of expression modules with efficient exact ridge algebra.

All gene means/SDs, module means/SDs and ridge choices use training rows only.
Inner selection matches GridSearchCV's unweighted mean of fold MSEs.
"""
from audit_dependency import *
from sklearn.linear_model import Ridge

PANELS={
 'AXL':'AXL NGFR WNT5A EGFR NRG1 LOXL2 FN1 TGFBI SERPINE1 FOSL1'.split(),
 'MITF':'MITF MLANA PMEL TYR TYRP1 DCT SOX10 GPR143 TRPM1'.split(),
 'NRF2':'NQO1 GCLC GCLM TXN TXNRD1 SRXN1 GSR HMOX1 G6PD ME1 ABCC1 FTL FTH1 AKR1C1'.split(),
 'GSH':'GPX4 GCLC GCLM GSS GSR'.split()}
PANELS['NRF2_disjoint']=[g for g in PANELS['NRF2'] if g not in PANELS['GSH']]
GENES=list(dict.fromkeys(sum(PANELS.values(),[])))
WEIGHTS={k:np.array([1/len(v) if g in v else 0 for g in GENES]) for k,v in PANELS.items()}
ALPHAS=np.logspace(-3,3,13)
KEYS=['BRAF_allele','state','state_and_defense','state_and_disjoint_defense']

def features(train,test,atr,ate,key):
    mu=train.mean(axis=0);sd=train.std(axis=0);sd[sd==0]=1
    tr=(train-mu)/sd;te=(test-mu)/sd
    def make(z,allele):
        state=z@(WEIGHTS['AXL']-WEIGHTS['MITF'])
        if key=='BRAF_allele':return allele[:,None]
        if key=='state':return state[:,None]
        defense='NRF2' if key=='state_and_defense' else 'NRF2_disjoint'
        return np.c_[allele,state,z@WEIGHTS[defense],z@WEIGHTS['GSH']]
    a=make(tr,atr);b=make(te,ate)
    mu=a.mean(axis=0);sd=a.std(axis=0);sd[sd==0]=1
    return (a-mu)/sd,(b-mu)/sd

def predict_ridge(x,y,xt,alpha):
    xm=x.mean(axis=0);ym=y.mean();xx=x-xm
    beta=np.linalg.solve(xx.T@xx+alpha*np.eye(x.shape[1]),xx.T@(y-ym))
    return ym+(xt-xm)@beta

def main():
    ex=read(D/'OmicsExpressionProteinCodingGenesTPMLogp1.csv',usecols=lambda c:c in ['', 'Unnamed: 0'] or c.split(' (')[0] in GENES,index_col=0)
    ex.columns=[c.split(' (')[0] for c in ex];ex=ex[GENES]
    c=read(T/'CTRP_corrected_model_join.csv')
    a=c[c.lineage_group.eq('Melanoma')&~c.BRAF_status.eq('Unknown')].dropna(subset=['ML210','official_dediff','official_NRF2','official_GSH_defense']).copy()
    x=ex.loc[a.ModelID].to_numpy();y=a.ML210.to_numpy();groups=a.PatientID.to_numpy();allele=a.BRAF_status.eq('V600E').to_numpy().astype(float)
    p=np.empty((len(a),4));base=np.empty(len(a));tunes=[]
    for outer,(tr,te) in enumerate(LeaveOneGroupOut().split(x,y,groups)):
        base[te]=y[tr].mean()
        inner=list(GroupKFold(5).split(x[tr],y[tr],groups[tr]))
        for k,key in enumerate(KEYS):
            scores=np.zeros((len(ALPHAS),len(inner)))
            for fold,(it,iv) in enumerate(inner):
                ii=tr[it];jj=tr[iv]
                xx,xt=features(x[ii],x[jj],allele[ii],allele[jj],key)
                for ai,alpha in enumerate(ALPHAS):scores[ai,fold]=np.mean((y[jj]-predict_ridge(xx,y[ii],xt,alpha))**2)
            ai=np.argmin(scores.mean(axis=1));alpha=ALPHAS[ai]
            xx,xt=features(x[tr],x[te],allele[tr],allele[te],key)
            pred=predict_ridge(xx,y[tr],xt,alpha)
            # Independent sklearn solver check for every selected outer model.
            assert np.allclose(pred,Ridge(alpha=alpha).fit(xx,y[tr]).predict(xt),atol=1e-10)
            p[te,k]=pred
            tunes.append(dict(held_out_donor=groups[te][0],model=key,selected_alpha=alpha,mean_inner_MSE=scores[ai].mean()))
    rows=[];predrows=[]
    for k,key in enumerate(KEYS):
        rows.append(dict(scheme='strict_nested_leave_one_patient_out_full_gene_construction',model=key,n_models=len(a),n_patients=a.PatientID.nunique(),RMSE=np.sqrt(mean_squared_error(y,p[:,k])),R2_global_mean=r2_score(y,p[:,k]),Q2_out_of_fold_training_mean=1-np.sum((y-p[:,k])**2)/np.sum((y-base)**2)))
        for mid,pat,obs,pr in zip(a.ModelID,a.PatientID,y,p[:,k]):predrows.append(dict(model=key,ModelID=mid,PatientID=pat,observed=obs,predicted=pr))
    save(pd.DataFrame(rows),'fully_nested_gene_construction_CV_performance.csv')
    save(pd.DataFrame(predrows),'fully_nested_gene_construction_CV_predictions.csv')
    save(pd.DataFrame(tunes),'fully_nested_gene_construction_inner_tuning.csv')
    # The allelic model is unchanged by gene normalization and must reproduce.
    old=read(OUT/'CTRP_reproduced_and_grouped_CV_predictions.csv')
    old=old[old.scheme.eq('strict_nested_leave_one_patient_out')&old.model.eq('BRAF_allele')].set_index('ModelID')
    assert np.allclose(p[:,0],old.loc[a.ModelID,'predicted'],atol=1e-10)
    (OUT/'fully_nested_CV_specification.json').write_text(json.dumps({'gene_panels':PANELS,'alpha_grid':ALPHAS.tolist(),'outer':'LeaveOneGroupOut, PatientID, 39 donors','inner':'5-fold GroupKFold, PatientID, mean fold MSE selection','transformations':'Training-only gene z (population SD), fixed panel averaging, training-only module z, ridge with intercept','comparison_with_prior':'Prior analysis fixed gene z reference from all official RNA models, then nested module scaling/ridge. This analysis recomputes the gene reference within melanoma training folds. Reference population and any unlabeled test inclusion both change.','solver_validation':'Every outer prediction matched independent sklearn Ridge solver; allelic-model predictions matched prior donor-grouped analysis within 1e-10'},indent=2),encoding='utf-8')
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':main()
