"""Refit primary fixed models and benchmark point estimates from frozen score tables."""
from pathlib import Path
import numpy as np,pandas as pd,json
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
ROOT=Path(__file__).resolve().parent
out=ROOT/'results/core';out.mkdir(parents=True,exist_ok=True)
s=Path('outputs/肺腺癌研究/阶段7_英文稿件与主图表/Supplementary_data')
d=pd.read_csv(ROOT/'data/scores_original.tsv',sep='\t');dev=d[d.cohort=='TCGA-LUAD']
cl=['age','male','stage_IB'];models={'M0':cl,'M1':cl+['E2F183_z'],'M2':cl+['E2F183_z','CYT2rank_z']}
reference=pd.read_csv(s/'TableS2_original_coefficients.tsv',sep='\t');checks=[];pred={};rows=[]
for name,cols in models.items():
 f=CoxPHFitter(penalizer=0).fit(dev[cols+['os_time','os_event']],'os_time','os_event')
 old=reference[reference.model==name].set_index('term').coef
 error=float(np.max(np.abs(f.params_.loc[old.index]-old)))
 assert error<1e-7,(name,error);checks.append({'model':name,'max_coefficient_abs_error':error})
 for cohort in ['GSE31210','GSE50081']:
  x=d[d.cohort==cohort];pr=x[cols].to_numpy()@f.params_.loc[cols].to_numpy();pred[(name,cohort)]=pr
  rows.append({'cohort':cohort,'model':name,'C':float(concordance_index(x.os_time,-pr,x.os_event))})
# Within-cohort pairs only, including tied-time event/censor pairs as in the original procedure.
def contributions(x,pr):
 t=x.os_time.to_numpy();e=x.os_event.to_numpy();i,j=np.triu_indices(len(x),1)
 ok=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[ok];j=j[ok]
 early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i)
 return float(((pr[early]>pr[late])+.5*(pr[early]==pr[late])).sum()),len(i)
for name in models:
 parts=[contributions(d[d.cohort==c],pred[name,c]) for c in ['GSE31210','GSE50081']]
 rows.append({'cohort':'pair_weighted','model':name,'C':sum(a for a,b in parts)/sum(b for a,b in parts)})
result=pd.DataFrame(rows);ref=pd.read_csv(s/'TableS1_original_primary_performance.tsv',sep='\t')
for row in result.itertuples():
 subset=ref[(ref.metric==row.model+'_C') & (ref.cohort==row.cohort)]
 if row.cohort=='pair_weighted':subset=ref[(ref.metric==row.model+'_C') & ~ref.cohort.isin(['GSE31210','GSE50081'])]
 assert len(subset)==1
 error=abs(row.C-float(subset.iloc[0].estimate));assert error<1e-7,(row.cohort,row.model,error)
 checks.append({'cohort':row.cohort,'model':row.model,'C_abs_error':error})
# Refit all fixed benchmark models for both score backgrounds; compare stored development coefficients.
for version,file in [('original16320','scores_original.tsv'),('bridge16065','scores_bridge.tsv')]:
 a=pd.read_csv(ROOT/'data'/file,sep='\t');a=a[a.cohort=='TCGA-LUAD'];r=pd.read_csv(Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证')/(version+'_开发系数.tsv'),sep='\t')
 for model,group in r.groupby('model'):
  cols=group.term.tolist();f=CoxPHFitter(penalizer=0).fit(a[cols+['os_time','os_event']],'os_time','os_event');old=group.set_index('term').coef
  err=float(np.max(np.abs(f.params_.loc[old.index]-old)));assert err<1e-7,(version,model,err)
  checks.append({'version':version,'model':model,'max_coefficient_abs_error':err})
result.to_csv(out/'primary_C.tsv',sep='\t',index=False)
(out/'verification.json').write_text(json.dumps({'checks':checks,'full_bootstrap_rerun':False},indent=2))
print(result.to_string(index=False));print('Fixed primary and benchmark coefficient checks passed.')
