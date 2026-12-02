from pathlib import Path
import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, CoxTimeVaryingFitter
from scipy.stats import chi2

# Reuse fixed scoring and fitting functions without repeating ranking bootstraps.
here=Path(__file__).parent
src=(here/'bulk.py').read_text()
exec(src[:src.index('rows=[];score_rows')])
rng=np.random.default_rng(8420)
contrasts=[('E2F_nonoverlap','clinical'),('E2F_nonoverlap','E2F'),('CCP30_plus_nonoverlap','CCP30')]
all_draws=[];all_nums=[];all_den=[];summary=[]
for source in sources:
    z=d[d.cohort==source]
    train=d[d.cohort!=source]
    predictions={name:fit(train,z,cols) for name,cols in models.items()}
    t,e=z.os_time.to_numpy(),z.os_event.to_numpy()
    i,j=np.triu_indices(len(z),1)
    earlier=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]>e[j])),i,j)
    later=np.where(earlier==i,j,i)
    keep=(e[earlier]==1)&((t[earlier]<t[later])|(e[later]==0))
    earlier,later=earlier[keep],later[keep]
    credit={name:(pr[earlier]>pr[later]).astype(float)+.5*(pr[earlier]==pr[later]) for name,pr in predictions.items()}
    diffs=np.column_stack([credit[a]-credit[b] for a,b in contrasts])
    weights=rng.multinomial(len(z),np.full(len(z),1/len(z)),size=1000)
    pair_weights=weights[:,earlier]*weights[:,later]
    ns=pair_weights@diffs;ds=pair_weights.sum(axis=1)
    all_nums.append(ns);all_den.append(ds);all_draws.append((diffs.sum(axis=0),len(earlier)))
    for k,(a,b) in enumerate(contrasts):
        lo,hi=np.quantile(ns[ds>0,k]/ds[ds>0],[.025,.975])
        summary.append([source,a,b,diffs[:,k].mean(),lo,hi])
den=np.sum(all_den,axis=0);num=np.sum(all_nums,axis=0)
point=sum(x for x,_ in all_draws)/sum(x for _,x in all_draws)
for k,(a,b) in enumerate(contrasts):
    lo,hi=np.quantile(num[den>0,k]/den[den>0],[.025,.975])
    summary.append(['All five (pair weighted)',a,b,point[k],lo,hi])
pd.DataFrame(summary,columns=['cohort','model','reference','delta_C','lower95_conditional','upper95_conditional']).to_csv(out/'overlap_paired_intervals.tsv',sep='\t',index=False)

pur=pd.read_csv(here/'purity.tsv',sep='\t').query("`call status`=='called'").dropna(subset=['purity'])
pur=pur[pur['sample'].str.slice(13,15).eq('01')].copy()
pur['array']=pur['sample'].str.slice(0,15)
# Use only unambiguous sample matches.
pur=pur[~pur.array.duplicated(keep=False)].set_index('array')
z=d.query("cohort=='TCGA-LUAD'").copy()
z['purity']=z['sample'].str[:15].map(pur.purity)
z=z.dropna(subset=['purity']).copy()
rows=[]
for marker in ['E2F183_raw','CYT2rank_raw']:z[marker]=(z[marker]-z[marker].mean())/z[marker].std()
z['purity10']=10*z.purity
for adjusted in [False,True]:
    cov=clinical+['E2F183_raw','CYT2rank_raw']+(['purity10'] if adjusted else [])
    model=CoxPHFitter().fit(z[cov+['os_time','os_event']],'os_time','os_event')
    for term,row in model.summary.iterrows():
        rows.append([adjusted,term,len(z),z.os_event.sum(),row['exp(coef)'],row['exp(coef) lower 95%'],row['exp(coef) upper 95%'],row.p])
pd.DataFrame(rows,columns=['adjusted','term','n','deaths','hr','lower','upper','p']).to_csv(out/'purity_sensitivity.tsv',sep='\t',index=False)
z[['sample','purity']].to_csv(out/'purity_matching.tsv',sep='\t',index=False)
print(len(z),z.os_event.sum())
# Exact day-unit provenance is available in the archived source fields for GSE37745 and GSE72094.
d.loc[d.cohort.isin(['GSE37745','GSE72094']),'time_unit']='days'
exec(src[src.index('times=[];tests=[]'):])
