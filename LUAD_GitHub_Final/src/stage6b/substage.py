from pathlib import Path
import numpy as np,pandas as pd,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6补充_分期内验证与复发筛查')
allrows=[];counts=[];inter=[]
for version in ['original16320','bridge16065']:
 pred=pd.read_csv(B/f'{version}_固定模型外部预测.tsv',sep='\t');clinical=pd.read_csv(B/f'{version}_评分临床.tsv',sep='\t');pred=pred.merge(clinical[['sample','stage_IB']],on='sample',validate='one_to_one');models=['M0','M1_E2F','M2_E2F_CYT','B_CCP30rank','B_CCP31mean'];comp=[('E2F-v-clinical',1,0),('immune-v-E2F',2,1),('E2F-v-CCP30',1,3),('E2F-v-CCP31mean',1,4)]
 for stage,ib in [('IA',0),('IB',1)]:
  ext={n:x.reset_index(drop=True) for n,x in pred[pred.stage_IB==ib].groupby('cohort')};sets={};boots={};rng=np.random.default_rng(20261106+ib)
  for n,x in ext.items():
   t=x.os_time.to_numpy();e=x.os_event.to_numpy();pr=x[models].to_numpy().T;i,j=np.triu_indices(len(x),1);v=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);c=np.array([(p[early]>p[late])+.5*(p[early]==p[late]) for p in pr]);sets[n]=(i,j,c);boots[n]=[];counts.append({'version':version,'stage':stage,'cohort':n,'n':len(x),'events':int(e.sum()),'pairs':len(i),'precision_flag':'<10 deaths; descriptive, limited precision' if e.sum()<10 else '>=10 deaths; not a power certification'})
   if len(i):assert all(abs(c[k].mean()-concordance_index(t,-pr[k],e))<1e-10 for k in range(len(models)))
  boots['pair_weighted']=[];boots['equal_cohort']=[]
  for _ in range(1000):
   nums=[];dens=[];cs=[]
   for n,x in ext.items():
    i,j,c=sets[n];w=rng.multinomial(len(x),np.full(len(x),1/len(x)));pw=w[i]*w[j];num=c@pw;den=pw.sum();z=num/den if den else np.full(len(models),np.nan);nums.append(num);dens.append(den);cs.append(z);boots[n].append(z)
   boots['pair_weighted'].append(sum(nums)/sum(dens) if sum(dens)>0 else np.full(len(models),np.nan));boots['equal_cohort'].append(np.mean(cs,axis=0) if all(np.isfinite(z).all() for z in cs) else np.full(len(models),np.nan))
  for n,bs in boots.items():
   ar=np.array(bs)
   if n=='pair_weighted':pt=sum(v[2].sum(axis=1) for v in sets.values())/sum(len(v[0]) for v in sets.values())
   elif n=='equal_cohort':pt=np.mean([v[2].mean(axis=1) for v in sets.values()],axis=0)
   else:pt=sets[n][2].mean(axis=1) if len(sets[n][0]) else np.full(len(models),np.nan)
   pd.DataFrame(ar,columns=models).to_csv(O/f'{version}_{stage}_{n}_bootstrap.tsv',sep='\t',index=False)
   for k,m in enumerate(models):
    z=ar[:,k];valid=int(np.isfinite(z).sum());lo,hi=np.nanpercentile(z,[2.5,97.5]) if valid>=950 else [np.nan,np.nan];allrows.append({'version':version,'stage':stage,'cohort':n,'metric':m+'_C','estimate':pt[k],'lower95':lo,'upper95':hi,'valid_bootstrap':valid,'note':'interval not interpreted if valid<950/1000'})
   for lab,hi,lo in comp:
    z=ar[:,hi]-ar[:,lo];valid=int(np.isfinite(z).sum());a,b=np.nanpercentile(z,[2.5,97.5]) if valid>=950 else [np.nan,np.nan];allrows.append({'version':version,'stage':stage,'cohort':n,'metric':lab+'_deltaC','estimate':pt[hi]-pt[lo],'lower95':a,'upper95':b,'valid_bootstrap':valid,'note':'posthoc subgroup; no inference from comparing within-group P values'})
 # One interaction in the original development sample, not selected using external performance.
 if version=='original16320':
  d=clinical[clinical.cohort=='TCGA-LUAD'].copy();d['E2F_by_IB']=d.E2F183_z*d.stage_IB;cols=['age','male','stage_IB','E2F183_z','E2F_by_IB'];f=CoxPHFitter();f.fit(d[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');f.summary.to_csv(O/'TCGA_E2F与亚分期交互探索.tsv',sep='\t')
pd.DataFrame(counts).to_csv(O/'亚分期人群与事件审查.tsv',sep='\t',index=False);r=pd.DataFrame(allrows);r.to_csv(O/'亚分期固定模型_排序比较.tsv',sep='\t',index=False);print(pd.DataFrame(counts).to_string(index=False));print(r[r.cohort.isin(['pair_weighted','equal_cohort'])&r.metric.str.contains('deltaC')].to_string(index=False));print('DONE')
