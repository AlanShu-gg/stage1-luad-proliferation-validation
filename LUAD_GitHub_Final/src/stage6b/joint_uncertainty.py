from pathlib import Path
import numpy as np,pandas as pd,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6补充_分期内验证与复发筛查');d=pd.read_csv(B/'original16320_评分临床.tsv',sep='\t');dev=d[d.cohort=='TCGA-LUAD'].reset_index(drop=True);ext={n:x.reset_index(drop=True) for n,x in d[d.cohort!='TCGA-LUAD'].groupby('cohort')};cl=['age','male','stage_IB'];models={'M0':cl,'M1_E2F':cl+['E2F183_z'],'M2_E2F_CYT':cl+['E2F183_z','CYT2rank_z'],'B_CCP30rank':cl+['CCP30rank_z'],'B_CCP31mean':cl+['CCP31mean_z']};comp=[('E2F-v-clinical',1,0),('immune-v-E2F',2,1),('E2F-v-CCP30',1,3),('E2F-v-CCP31mean',1,4)];pairs={}
for n,x in ext.items():
 t=x.os_time.to_numpy();e=x.os_event.to_numpy();i,j=np.triu_indices(len(x),1);v=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);pairs[n]=(i,j,early,late)
boots={n:[] for n in ext};boots['pair_weighted']=[];rng=np.random.default_rng(20261109);fitlog=[];bad=[]
for b in range(500):
 ids=rng.integers(0,len(dev),len(dev));train=dev.iloc[ids].reset_index(drop=True).copy();xx={n:x.copy() for n,x in ext.items()}
 for raw in ['E2F183_raw','CYT2rank_raw','CCP30rank_raw','CCP31mean_raw']:
  mu=train[raw].mean();sd=train[raw].std(ddof=1);z=raw.replace('_raw','_z');train[z]=(train[raw]-mu)/sd
  for x in xx.values():x[z]=(x[raw]-mu)/sd
 try:
  fits={}
  for m,cols in models.items():
   with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter('always');f=CoxPHFitter();f.fit(train[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');fits[m]=f
   if ws:fitlog.append({'replicate':b,'model':m,'warnings':[str(z.message) for z in ws]})
  nums=[];dens=[]
  for n,x in xx.items():
   pr=np.array([f.predict_log_partial_hazard(x).to_numpy() for f in fits.values()]);i,j,early,late=pairs[n];con=np.array([(p[early]>p[late])+.5*(p[early]==p[late]) for p in pr]);w=rng.multinomial(len(x),np.full(len(x),1/len(x)));pw=w[i]*w[j];num=con@pw;den=pw.sum();nums.append(num);dens.append(den);boots[n].append(num/den if den else np.full(len(models),np.nan))
  boots['pair_weighted'].append(sum(nums)/sum(dens) if sum(dens) else np.full(len(models),np.nan))
 except Exception as e:
  bad.append({'replicate':b,'error':str(e)})
  for n in boots:boots[n].append(np.full(len(models),np.nan))
 if (b+1)%50==0:print('Joint bootstrap',b+1,'/500',flush=True)
point=pd.read_csv(B/'original16320_各队列C.tsv',sep='\t');rows=[];names=list(models)
for n,bs in boots.items():
 ar=np.array(bs);pd.DataFrame(ar,columns=names).to_csv(O/f'联合开发外部bootstrap_{n}.tsv',sep='\t',index=False)
 if n=='pair_weighted':pt=np.array([sum(point[(point.cohort==k)&(point.model==m)].iloc[0].C*len(pairs[k][0]) for k in ext)/sum(len(v[0]) for v in pairs.values()) for m in names])
 else:pt=np.array([point[(point.cohort==n)&(point.model==m)].iloc[0].C for m in names])
 for k,m in enumerate(names):
  z=ar[:,k];valid=int(np.isfinite(z).sum());lo,hi=np.nanpercentile(z,[2.5,97.5]) if valid>=475 else [np.nan,np.nan];rows.append({'cohort':n,'metric':m+'_C','frozen_estimate':pt[k],'joint_lower95':lo,'joint_upper95':hi,'valid_replicates':valid,'requested':500})
 for lab,hi,lo in comp:
  z=ar[:,hi]-ar[:,lo];valid=int(np.isfinite(z).sum());a,b=np.nanpercentile(z,[2.5,97.5]) if valid>=475 else [np.nan,np.nan];rows.append({'cohort':n,'metric':lab+'_deltaC','frozen_estimate':pt[hi]-pt[lo],'joint_lower95':a,'joint_upper95':b,'valid_replicates':valid,'requested':500})
r=pd.DataFrame(rows);r.to_csv(O/'联合开发外部不确定性_结果.tsv',sep='\t',index=False);(O/'联合bootstrap_运行诊断.json').write_text(json.dumps({'requested_replicates':500,'requested_model_fits':2500,'failed_replicates':bad,'warnings':fitlog,'seed':20261109,'scope':'resampling development + external patients conditional on fixed score definitions and eligibility; exploratory percentile intervals, not model selection or assay uncertainty'},ensure_ascii=False,indent=2));print(r[r.cohort=='pair_weighted'].to_string(index=False),flush=True)
