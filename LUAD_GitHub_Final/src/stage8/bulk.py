from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
from lifelines import CoxPHFitter,CoxTimeVaryingFitter
from lifelines.utils import concordance_index

w=Path('work/luad_study/stage8')
r=Path('outputs/肺腺癌研究')
out=r/'阶段8_四项补充分析';out.mkdir(exist_ok=True)
s=r/'阶段7_英文稿件与主图表/Supplementary_data'
d=pd.read_csv(s/'Scores_bridge16065.tsv',sep='\t')
old=pd.read_csv(s/'TableS23_IECV_held_out_predictions.tsv',sep='\t').set_index('sample').reindex(d['sample'])
sources=sorted(d.cohort.unique())
clinical=['age','male','stage_IB']
e2f=set((s/'E2F183_genes.txt').read_text().split())
ccp=set((s/'CCP30_rank_genes.txt').read_text().split())
bg=(s/'Background16065.txt').read_text().split()
shared=sorted(e2f&ccp); unique=sorted(e2f-ccp)
(out/'shared_genes.txt').write_text('\n'.join(shared)+'\n')
(out/'nonoverlap_E2F_genes.txt').write_text('\n'.join(unique)+'\n')
bridge_raw=['E2F183_raw','CCP30rank_raw','E2F_nonoverlap','CYT2rank_raw']
for source in sources:
    subset=d.cohort==source
    x=pd.read_pickle(Path('work/luad_study/stage5b')/(source+'_gene_median.pkl'))
    rank=(x.loc[bg,d.loc[subset,'sample']].rank()-.5)/len(bg)
    assert np.allclose(rank.loc[sorted(e2f)].mean(),d.loc[subset,'E2F183_raw'])
    d.loc[subset,'E2F_nonoverlap']=rank.loc[unique].mean().to_numpy()
    del rank,x

def fit(train,test,markers,stratified=True):
    train=train.copy();test=test.copy()
    for col in markers:
        mu,sd=train[col].mean(),train[col].std()
        train[col]=(train[col]-mu)/sd
        test[col]=(test[col]-mu)/sd
    cov=clinical+markers
    strata=['cohort'] if stratified else []
    f=CoxPHFitter().fit(train[cov+['os_time','os_event']+strata],'os_time','os_event',strata=strata or None)
    return test[cov].to_numpy()@f.params_.loc[cov].to_numpy()
def pct(values):
    return (pd.Series(values).rank().to_numpy()-.5)/len(values)
def concordance(test,p):
    return concordance_index(test.os_time,-p,test.os_event)
models={'clinical':[], 'E2F':['E2F183_raw'],'CCP30':['CCP30rank_raw'],
        'E2F_nonoverlap':['E2F_nonoverlap'],'CCP30_plus_nonoverlap':['CCP30rank_raw','E2F_nonoverlap']}
stored_models={'clinical':'M0','E2F':'M1_E2F','CCP30':'B_CCP30rank'}
contrasts=[('E2F','clinical'),('CCP30','clinical'),('E2F','CCP30')]
rng=np.random.default_rng(8417)
rows=[];score_rows=[];boot_rows=[]
for source in sources:
    test=d[d.cohort==source].copy()
    train=[d[d.cohort==n] for n in sources if n!=source]
    merged=pd.concat(train)
    p={name:fit(merged,test,markers) for name,markers in models.items()}
    for name,col in stored_models.items():
        ref=old.iloc[test.index][col].to_numpy()
        assert np.allclose(p[name],ref,atol=1e-6), (source,name)
    row=dict(cohort=source,n=len(test),deaths=test.os_event.sum(),
        rho_E2F_CCP30=test.E2F183_raw.corr(test.CCP30rank_raw,method='spearman'),
        rho_nonoverlap_CCP30=test.E2F_nonoverlap.corr(test.CCP30rank_raw,method='spearman'))
    row.update({k+'_C':concordance(test,v) for k,v in p.items()})
    score_rows.append(row)
    for name,values in p.items(): test[name]=values
    test[['sample','cohort','os_time','os_event']+list(p)].to_csv(out/(source+'_overlap_predictions.tsv'),sep='\t',index=False)
    samples={pair:[] for pair in contrasts}
    for rep in range(200):
        boot=pd.concat([x.iloc[rng.integers(len(x),size=len(x))] for x in train])
        v={name:pct(fit(boot,test,models[name])) for name in stored_models}
        for a,b in contrasts:samples[(a,b)].append(v[a]-v[b])
    for a,b in contrasts:
        delta=pct(p[a])-pct(p[b]); draws=np.array(samples[(a,b)])
        up=(draws>=(.10-1e-12)).mean(axis=0); down=(draws<=-(.10-1e-12)).mean(axis=0)
        support=np.where(delta>=(.10-1e-12),up,np.where(delta<=-(.10-1e-12),down,np.nan))
        low,high=np.quantile(draws,[.025,.975],axis=0)
        for j,sample in enumerate(test['sample']):
            rows.append(dict(cohort=source,sample=sample,contrast=f'{a} vs {b}',base_percentile=pct(p[b])[j],
                             delta=delta[j],bootstrap_low=low[j],bootstrap_high=high[j],direction_support=support[j]))
        moved=np.abs(delta)>=(.10-1e-12)
        boot_rows.append(dict(cohort=source,contrast=f'{a} vs {b}',n=len(test),median_abs_delta=np.median(np.abs(delta)),
            up=int((delta>=(.10-1e-12)).sum()),down=int((delta<=-(.10-1e-12)).sum()),moved=int(moved.sum()),
            supported=int((moved&(support>=.80)).sum())))
    pd.DataFrame(rows).to_csv(out/'patient_rank_changes.tsv',sep='\t',index=False)
    pd.DataFrame(boot_rows).to_csv(out/'rank_summary.tsv',sep='\t',index=False)
    pd.DataFrame(score_rows).to_csv(out/'score_overlap_iecv.tsv',sep='\t',index=False)
    print(source,'complete',flush=True)

# Expand into event-time intervals, with covariates evaluated at each interval end.
times=[];tests=[]
for source,x in d.groupby('cohort'):
    if x.os_event.sum()<30 or set(x.time_unit)!={'days'}: continue
    x=x.copy()
    x['e2f']=(x.E2F183_raw-x.E2F183_raw.mean())/x.E2F183_raw.std()
    grid=np.sort(x.loc[x.os_event==1,'os_time'].unique())
    pieces=[]
    for i,row in x.iterrows():
        end=np.r_[grid[grid<row.os_time],row.os_time]
        piece=pd.DataFrame(dict(id=i,start=np.r_[0,end[:-1]],stop=end,event=0))
        piece.loc[piece.index[-1],'event']=row.os_event
        for col in clinical+['e2f']:piece[col]=row[col]
        piece['e2f_logtime']=row.e2f*np.log(end/365.25)
        pieces.append(piece)
    long=pd.concat(pieces,ignore_index=True)
    kwargs=dict(id_col='id',start_col='start',stop_col='stop',event_col='event')
    f=CoxTimeVaryingFitter().fit(long,**kwargs)
    ref=CoxTimeVaryingFitter().fit(long.drop(columns='e2f_logtime'),**kwargs)
    cols=['e2f','e2f_logtime']; ids=[f.params_.index.get_loc(k) for k in cols]
    cov=f.variance_matrix_.to_numpy()[np.ix_(ids,ids)]
    tests.append(dict(cohort=source,n=len(x),deaths=x.os_event.sum(),time_interaction=f.params_['e2f_logtime'],
                      p_lr=chi2.sf(max(0,2*(f.log_likelihood_-ref.log_likelihood_)),1)))
    for year in np.unique(np.r_[np.linspace(1,3,61),1,2,3]):
        at_risk=int((x.os_time>=year*365.25).sum())
        if at_risk<20:continue
        z=np.array([1,np.log(year)]); effect=z@f.params_[cols];se=np.sqrt(z@cov@z)
        times.append(dict(cohort=source,year=year,at_risk=at_risk,hr=np.exp(effect),
                          lower=np.exp(effect-1.96*se),upper=np.exp(effect+1.96*se)))
pd.DataFrame(tests).to_csv(out/'time_effect_tests.tsv',sep='\t',index=False)
pd.DataFrame(times).to_csv(out/'time_effect_curves.tsv',sep='\t',index=False)
