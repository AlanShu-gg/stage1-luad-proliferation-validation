from pathlib import Path
import pandas as pd,numpy as np,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
P=Path('work/luad_study/data');B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6补充_分期内验证与复发筛查');base=pd.read_csv(B/'original16320_评分临床.tsv',sep='\t');pred=pd.read_csv(B/'original16320_固定模型外部预测.tsv',sep='\t');q=json.loads((O/'复发候选资格与分析规则_拟合前.json').read_text());assert q['GSE50081']['included_n']==90
v=pd.read_csv(O/'GSE50081_记录复发_合格清单.tsv',sep='\t');c=pd.read_csv(P/'GSE31210_stage2_eligible_clinical.tsv',sep='\t');c['analysis_time']=pd.to_numeric(c['days before relapse/censor']);c['recurrence_event']=c.relapse.eq('relapsed').astype(int);cs={'GSE50081':v[['sample','analysis_time','recurrence_event','competing_death']], 'GSE31210':c[['sample','analysis_time','recurrence_event']]};models=['M0','M1_E2F','M2_E2F_CYT','B_CCP30rank','B_CCP31mean'];comparisons=[('E2F-v-clinical',1,0),('immune-v-E2F',2,1),('E2F-v-CCP30',1,3),('E2F-v-CCP31mean',1,4)];rows=[];coefs=[];logs=[]
for n,z in cs.items():
 d=pred[pred.cohort==n].merge(z,on='sample',validate='one_to_one');assert len(d)==len(z);t=d.analysis_time.to_numpy();e=d.recurrence_event.to_numpy();pr=d[models].to_numpy().T;i,j=np.triu_indices(len(d),1);keep=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[keep];j=j[keep];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);con=np.array([(p[early]>p[late])+.5*(p[early]==p[late]) for p in pr]);pt=con.mean(axis=1);assert all(abs(pt[k]-concordance_index(t,-pr[k],e))<1e-10 for k in range(len(models)));rng=np.random.default_rng(20261107);bs=[]
 for _ in range(1000):
  w=rng.multinomial(len(d),np.full(len(d),1/len(d)));pw=w[i]*w[j];bs.append(con@pw/pw.sum() if pw.sum() else np.full(len(models),np.nan))
 ar=np.array(bs);pd.DataFrame(ar,columns=models).to_csv(O/f'{n}_记录复发_固定OS模型bootstrap.tsv',sep='\t',index=False)
 for k,m in enumerate(models):
  lo,hi=np.nanpercentile(ar[:,k],[2.5,97.5]);rows.append({'cohort':n,'n':len(d),'recorded_recurrences':int(e.sum()),'metric':m+'_C','estimate':pt[k],'lower95':lo,'upper95':hi,'valid_bootstrap':int(np.isfinite(ar[:,k]).sum())})
 for lab,hi,lo in comparisons:
  zz=ar[:,hi]-ar[:,lo];a,b=np.nanpercentile(zz,[2.5,97.5]);rows.append({'cohort':n,'n':len(d),'recorded_recurrences':int(e.sum()),'metric':lab+'_deltaC','estimate':pt[hi]-pt[lo],'lower95':a,'upper95':b,'valid_bootstrap':int(np.isfinite(zz).sum())})
 # Separate association exploration, not fixed-model validation; limited events noted.
 if n=='GSE50081':
  x=base[base.cohort==n].merge(z,on='sample',validate='one_to_one')
  for name,cols in [('clinical_E2F',['age','male','stage_IB','E2F183_z']),('clinical_E2F_CYT',['age','male','stage_IB','E2F183_z','CYT2rank_z'])]:
   with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter('always');f=CoxPHFitter();f.fit(x[cols+['analysis_time','recurrence_event']],duration_col='analysis_time',event_col='recurrence_event');s=f.summary.reset_index().rename(columns={'covariate':'term'});s.insert(0,'model',name);coefs.append(s);logs.append({'model':name,'n':len(x),'events':int(x.recurrence_event.sum()),'warnings':[str(w.message) for w in ws]})
 # Actual independent metric check on expanded subject bootstrap, not only the point estimate.
 rng=np.random.default_rng(20261108)
 for _ in range(10):
  zz=rng.integers(0,len(d),len(d));w=np.bincount(zz,minlength=len(d));pw=w[i]*w[j];fast=con@pw/pw.sum();slow=np.array([concordance_index(t[zz],-p[zz],e[zz]) for p in pr]);assert np.max(np.abs(fast-slow))<1e-10
r=pd.DataFrame(rows);r.to_csv(O/'记录复发_固定OS模型终点迁移.tsv',sep='\t',index=False);pd.concat(coefs).to_csv(O/'GSE50081_记录复发_原因别关联探索.tsv',sep='\t',index=False);(O/'复发分析日志与限定.json').write_text(json.dumps({'models':logs,'verification':'point and 100 explicitly expanded bootstrap model comparisons match lifelines within 1e-10','interpretation':'competing nonrecurrence deaths censored for cause-specific analysis; no CIF/Fine-Gray/DFS composite or absolute recurrence probability claims; native time, no cross-cohort pooling; all exploratory.'},ensure_ascii=False,indent=2));print(r.to_string(index=False));print('DONE')
