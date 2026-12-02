from pathlib import Path
import pandas as pd,numpy as np,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
P=Path('work/luad_study/data');B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6_投稿前证据补强')
# Endpoint audit without fitting or excluding subjects according to score or outcome.
c=pd.read_csv(B/'GSE37745_纳入临床.tsv',sep='\t');c['rec_event']=c.recurrence.map({'yes':1,'no':0});c['rec_time']=pd.to_numeric(c['days to recurrence / to last visit'],errors='coerce');c['rec_record_valid']=c.rec_event.notna()&c.rec_time.gt(0);c['recurrence_after_recorded_death']=(c.rec_event==1)&(c.os_event==1)&(c.rec_time>c.os_time);c['recurrence_after_OS_censor']=(c.rec_event==1)&(c.os_event==0)&(c.rec_time>c.os_time);c['death_after_last_nonrecurrence_visit']=(c.rec_event==0)&(c.os_event==1)&(c.os_time>c.rec_time);c.to_csv(O/'GSE37745_复发终点逐例审查.tsv',sep='\t',index=False)
a={'n':len(c),'recurrence_unknown':int(c.rec_event.isna().sum()),'valid_recurrence_record':int(c.rec_record_valid.sum()),'recorded_recurrences':int(c.rec_event.fillna(0).sum()),'recurrence_after_recorded_death':int(c.recurrence_after_recorded_death.sum()),'recurrence_after_OS_censor':int(c.recurrence_after_OS_censor.sum()),'death_after_last_nonrecurrence_visit':int(c.death_after_last_nonrecurrence_visit.sum()),'decision':'Do not treat the full 70-patient cohort as independent recurrence validation: unknown recurrence for >50%, endpoint follow-up discordance, and limited events; no recurrence model fitted. Recurrence after OS censor may reflect later update, not impossible biology. Never code unknown as no recurrence.'};(O/'GSE37745_复发终点资格结论.json').write_text(json.dumps(a,ensure_ascii=False,indent=2));print('Recurrence audit',a,flush=True)
# Explicit smoking coding, retain unknowns as missing.
t=pd.read_csv(P/'TCGA_LUAD_clinicalMatrix.tsv',sep='\t',low_memory=False);t['ever_smoker']=pd.to_numeric(t.tobacco_smoking_history,errors='coerce').map({1:0,2:1,3:1,4:1,5:1});sm={'TCGA-LUAD':t[['sampleID','ever_smoker']].rename(columns={'sampleID':'sample'})}
for n,col,mp in [('GSE31210','smoking status',{'Never-smoker':0,'Ever-smoker':1}),('GSE50081','smoking',{'Never':0,'Current':1,'Ex-smoker':1}),('GSE72094','smoking_status',{'Never':0,'Ever':1})]:
 x=pd.read_csv(P/f'{n}_stage2_eligible_clinical.tsv',sep='\t');x['ever_smoker']=x[col].map(mp);sm[n]=x[['sample','ever_smoker']]
clinical=['age','male','stage_IB','ever_smoker'];models={'S0':clinical,'S1_E2F':clinical+['E2F183_z'],'S2_E2F_CYT':clinical+['E2F183_z','CYT2rank_z'],'S_CCP30rank':clinical+['CCP30rank_z'],'S_CCP31mean':clinical+['CCP31mean_z']};comparisons=[('E2F-v-clinical','S1_E2F','S0'),('immune-v-E2F','S2_E2F_CYT','S1_E2F'),('E2F-v-CCP30','S1_E2F','S_CCP30rank'),('E2F-v-CCP31mean','S1_E2F','S_CCP31mean')];audit=[];allcoef=[];rows=[];logs=[]
for version in ['original16320','bridge16065']:
 d=pd.read_csv(B/f'{version}_评分临床.tsv',sep='\t');ds={}
 for n,x in d.groupby('cohort'):
  if n not in sm:
   audit.append({'version':version,'cohort':n,'n':len(x),'known_smoking':0,'included_complete_n':0,'complete_events':0,'note':'no smoking field; not imputed'});continue
  x=x.merge(sm[n],on='sample',how='left',validate='one_to_one');y=x[x.ever_smoker.notna()].reset_index(drop=True);ds[n]=y;audit.append({'version':version,'cohort':n,'n':len(x),'known_smoking':len(y),'included_complete_n':len(y),'complete_events':int(y.os_event.sum()),'note':'complete cases, no unknown -> never coding'})
 dev=ds.pop('TCGA-LUAD');fits={}
 for name,cols in models.items():
  with warnings.catch_warnings(record=True) as ws:
   warnings.simplefilter('always');f=CoxPHFitter();f.fit(dev[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');fits[name]=f;s=f.summary.reset_index().rename(columns={'covariate':'term'});s.insert(0,'model',name);s.insert(0,'version',version);allcoef.append(s);logs.append({'version':version,'model':name,'warnings':[str(w.message) for w in ws]})
 ps={};bs={n:[] for n in ds};bs['within_cohort_pair_weighted']=[]
 for n,x in ds.items():
  pr=np.array([f.predict_log_partial_hazard(x).to_numpy() for f in fits.values()]);t=x.os_time.to_numpy();e=x.os_event.to_numpy();i,j=np.triu_indices(len(x),1);v=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);con=np.array([(p[early]>p[late])+.5*(p[early]==p[late]) for p in pr]);ps[n]=(i,j,con)
  assert all(abs(con[k].mean()-concordance_index(x.os_time,-pr[k],x.os_event))<1e-10 for k in range(len(models)))
 rng=np.random.default_rng(20261104)
 for _ in range(1000):
  nums=[];dens=[]
  for n,x in ds.items():
   i,j,con=ps[n];w=rng.multinomial(len(x),np.full(len(x),1/len(x)));pw=w[i]*w[j];num=con@pw;den=pw.sum();nums.append(num);dens.append(den);bs[n].append(num/den if den else np.full(len(models),np.nan))
  bs['within_cohort_pair_weighted'].append(sum(nums)/sum(dens) if all(dens) else np.full(len(models),np.nan))
 names=list(models)
 for n,values in bs.items():
  ar=np.array(values);ns=list(ds) if n=='within_cohort_pair_weighted' else [n];pt=sum(ps[k][2].sum(axis=1) for k in ns)/sum(len(ps[k][0]) for k in ns)
  for k,name in enumerate(names):
   lo,hi=np.nanpercentile(ar[:,k],[2.5,97.5]);rows.append({'version':version,'cohort':n,'metric':name+'_C','estimate':pt[k],'lower95':lo,'upper95':hi,'valid_bootstrap':int(np.isfinite(ar[:,k]).sum())})
  for lab,aa,bb in comparisons:
   ia=names.index(aa);ib=names.index(bb);z=ar[:,ia]-ar[:,ib];lo,hi=np.nanpercentile(z,[2.5,97.5]);rows.append({'version':version,'cohort':n,'metric':lab+'_deltaC','estimate':pt[ia]-pt[ib],'lower95':lo,'upper95':hi,'valid_bootstrap':int(np.isfinite(z).sum())})
pd.DataFrame(audit).to_csv(O/'吸烟字段与完整病例审查.tsv',sep='\t',index=False);pd.concat(allcoef).to_csv(O/'吸烟调整_开发系数与HR.tsv',sep='\t',index=False);pd.DataFrame(rows).to_csv(O/'吸烟调整_外部排序比较.tsv',sep='\t',index=False);(O/'吸烟调整_拟合日志.json').write_text(json.dumps(logs,ensure_ascii=False,indent=2));print(pd.DataFrame(audit).to_string(index=False),flush=True);print(pd.DataFrame(rows).query("cohort=='within_cohort_pair_weighted'").to_string(index=False),flush=True)
