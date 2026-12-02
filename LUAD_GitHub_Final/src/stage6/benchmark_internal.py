from pathlib import Path
import pandas as pd,numpy as np,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6_投稿前证据补强');d=pd.read_csv(B/'original16320_评分临床.tsv',sep='\t');d=d[d.cohort=='TCGA-LUAD'].reset_index(drop=True);clinical=['age','male','stage_IB'];models={'B_CCP30rank':clinical+['CCP30rank_z'],'J_CCP30rank_E2F':clinical+['CCP30rank_z','E2F183_z'],'B_CCP31mean':clinical+['CCP31mean_z'],'J_CCP31mean_E2F':clinical+['CCP31mean_z','E2F183_z']};rows=[];apparent={}
for name,cols in models.items():
 f=CoxPHFitter();f.fit(d[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');apparent[name]=concordance_index(d.os_time,-f.predict_log_partial_hazard(d),d.os_event)
rng=np.random.default_rng(20261103)
for b in range(200):
 ix=rng.integers(0,len(d),len(d));train=d.iloc[ix].reset_index(drop=True).copy();orig=d.copy()
 for raw in ['E2F183_raw','CCP30rank_raw','CCP31mean_raw']:
  mu=train[raw].mean();sd=train[raw].std(ddof=1);z=raw.replace('_raw','_z');train[z]=(train[raw]-mu)/sd;orig[z]=(orig[raw]-mu)/sd
 for name,cols in models.items():
  try:
   with warnings.catch_warnings(record=True) as ws:
    warnings.simplefilter('always');f=CoxPHFitter();f.fit(train[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');ct=concordance_index(train.os_time,-f.predict_log_partial_hazard(train),train.os_event);co=concordance_index(orig.os_time,-f.predict_log_partial_hazard(orig),orig.os_event);rows.append({'replicate':b,'model':name,'C_boot_train':ct,'C_original':co,'optimism':ct-co,'E2F_coef':f.params_.get('E2F183_z',np.nan),'warnings':len(ws),'error':''})
  except Exception as e:rows.append({'replicate':b,'model':name,'error':str(e)})
 if (b+1)%25==0:print('Bootstrap',b+1,'/200',flush=True)
r=pd.DataFrame(rows);r.to_csv(O/'CCP模型_内部bootstrap明细.tsv',sep='\t',index=False);summary=[]
for name in models:
 x=r[(r.model==name)&(r.error=='')];v=x.E2F_coef.dropna();summary.append({'model':name,'apparent_C':apparent[name],'mean_optimism':x.optimism.mean(),'optimism_corrected_C':apparent[name]-x.optimism.mean(),'successful':len(x),'requested':200,'warnings_total':int(x.warnings.sum()),'E2F_positive_n':int((v>0).sum()) if len(v) else None,'E2F_negative_n':int((v<0).sum()) if len(v) else None})
s=pd.DataFrame(summary);s.to_csv(O/'CCP模型_内部乐观偏倚与符号稳定性.tsv',sep='\t',index=False);print(s.to_string(index=False),flush=True)
