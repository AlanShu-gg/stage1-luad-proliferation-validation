from pathlib import Path
import pandas as pd,numpy as np,json,warnings,hashlib
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
O=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');R=Path('outputs/肺腺癌研究/阶段4_核心分析')
clinical=['age','male','stage_IB'];models={'M0':clinical,'M1_E2F':clinical+['E2F183_z'],'M2_E2F_CYT':clinical+['E2F183_z','CYT2rank_z'],'B_CCP30rank':clinical+['CCP30rank_z'],'J_CCP30rank_E2F':clinical+['CCP30rank_z','E2F183_z'],'B_CCP31mean':clinical+['CCP31mean_z'],'J_CCP31mean_E2F':clinical+['CCP31mean_z','E2F183_z']}
comparisons=[('E2F-v-clinical','M1_E2F','M0'),('immune-v-E2F','M2_E2F_CYT','M1_E2F'),('CCP30-v-clinical','B_CCP30rank','M0'),('E2F-v-CCP30','M1_E2F','B_CCP30rank'),('addE2F-to-CCP30','J_CCP30rank_E2F','B_CCP30rank'),('CCP31mean-v-clinical','B_CCP31mean','M0'),('E2F-v-CCP31mean','M1_E2F','B_CCP31mean'),('addE2F-to-CCP31mean','J_CCP31mean_E2F','B_CCP31mean')]
def pairdata(d,pred):
 t=d.os_time.to_numpy();e=d.os_event.to_numpy();i,j=np.triu_indices(len(d),1);v=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);c=np.array([(p[early]>p[late]).astype(float)+.5*(p[early]==p[late]) for p in pred]);return i,j,c
for version in ['original16320','bridge16065']:
 d=pd.read_csv(O/f'{version}_评分临床.tsv',sep='\t');dev=d[d.cohort=='TCGA-LUAD'].copy();ext={name:x.reset_index(drop=True) for name,x in d[d.cohort!='TCGA-LUAD'].groupby('cohort')};fits={};coefs=[];fitlog=[]
 for m,cols in models.items():
  with warnings.catch_warnings(record=True) as ws:
   warnings.simplefilter('always');f=CoxPHFitter();f.fit(dev[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');fits[m]=f;z=f.summary.reset_index().rename(columns={'covariate':'term'});z.insert(0,'model',m);coefs.append(z);fitlog.append({'model':m,'warnings':[str(x.message) for x in ws]})
 coef=pd.concat(coefs);coef.to_csv(O/f'{version}_开发系数.tsv',sep='\t',index=False)
 if version=='original16320':
  old=pd.read_csv(R/'开发模型系数与HR.tsv',sep='\t')
  for a,b in [('M0','M0'),('M1_E2F','M1'),('M2_E2F_CYT','M2')]:
   x=coef[coef.model==a].set_index('term').coef;y=old[old.model==b].set_index('term').coef;assert np.abs(x-y).max()<1e-10
 corr=dev[['E2F183_z','CCP30rank_z','CCP31mean_z']].corr(method='spearman');corr.to_csv(O/f'{version}_开发评分相关.tsv',sep='\t')
 lock={'models':models,'coefficient_sha256':hashlib.sha256((O/f'{version}_开发系数.tsv').read_bytes()).hexdigest(),'score_sha256':hashlib.sha256((O/f'{version}_评分临床.tsv').read_bytes()).hexdigest(),'fit_warnings':fitlog,'note':'Coefficients written before new cohort prediction performance; clinical metadata already known; posthoc extension.'};(O/f'{version}_模型锁定.json').write_text(json.dumps(lock,ensure_ascii=False,indent=2))
 pairs={};pts=[];preds=[]
 for name,x in ext.items():
  pr=np.array([fits[m].predict_log_partial_hazard(x).to_numpy() for m in models]);i,j,con=pairdata(x,pr);pairs[name]=(i,j,con)
  for k,m in enumerate(models):
   c=con[k].mean();assert abs(c-concordance_index(x.os_time,-pr[k],x.os_event))<1e-10;pts.append({'cohort':name,'model':m,'n':len(x),'events':int(x.os_event.sum()),'pairs':len(i),'C':c})
  v=x[['sample','cohort','os_time','os_event']].copy()
  for k,m in enumerate(models):v[m]=pr[k]
  preds.append(v)
 pd.concat(preds).to_csv(O/f'{version}_固定模型外部预测.tsv',sep='\t',index=False)
 rng=np.random.default_rng(20261102);boots={n:[] for n in ext};groups={'old_external':['GSE31210','GSE50081'],'all_external':list(ext)}
 if version=='bridge16065':groups['new_external']=['GSE37745','GSE72094']
 else:groups['new_external']=['GSE37745']
 for g in groups:boots[g]=[]
 for b in range(1000):
  nums={};dens={}
  for n,x in ext.items():
   i,j,c=pairs[n];w=rng.multinomial(len(x),np.full(len(x),1/len(x)));pw=w[i]*w[j];den=pw.sum();num=c@pw;nums[n]=num;dens[n]=den;boots[n].append(num/den if den else np.full(len(models),np.nan))
  for g,ns in groups.items():
   boots[g].append(sum(nums[n] for n in ns)/sum(dens[n] for n in ns) if all(dens[n]>0 for n in ns) else np.full(len(models),np.nan))
 rows=[];names=list(models)
 for n,bs in boots.items():
  ar=np.array(bs);pd.DataFrame(ar,columns=names).to_csv(O/f'{version}_{n}_bootstrap.tsv',sep='\t',index=False)
  ns=groups[n] if n in groups else [n];pt=sum(pairs[k][2].sum(axis=1) for k in ns)/sum(len(pairs[k][0]) for k in ns)
  for k,m in enumerate(names):
   lo,hi=np.nanpercentile(ar[:,k],[2.5,97.5]);rows.append({'cohort':n,'metric':m+'_C','estimate':pt[k],'lower95':lo,'upper95':hi,'valid_bootstrap':int(np.isfinite(ar[:,k]).sum())})
  for label,a,b in comparisons:
   ia=names.index(a);ib=names.index(b);z=ar[:,ia]-ar[:,ib];lo,hi=np.nanpercentile(z,[2.5,97.5]);rows.append({'cohort':n,'metric':label+'_deltaC','estimate':pt[ia]-pt[ib],'lower95':lo,'upper95':hi,'valid_bootstrap':int(np.isfinite(z).sum())})
 pd.DataFrame(rows).to_csv(O/f'{version}_比较结果与区间.tsv',sep='\t',index=False);pd.DataFrame(pts).to_csv(O/f'{version}_各队列C.tsv',sep='\t',index=False)
 print('DONE',version,flush=True);rr=pd.DataFrame(rows);print(rr[rr.cohort.isin(['GSE37745','GSE72094','new_external','all_external'])&rr.metric.str.contains('deltaC')].to_string(index=False),flush=True)
