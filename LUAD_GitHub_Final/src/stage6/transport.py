from pathlib import Path
import pandas as pd,numpy as np,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6_投稿前证据补强');summary=[];parts=[];local=[];log=[];weightrows=[]
for version in ['original16320','bridge16065']:
 d=pd.read_csv(B/f'{version}_评分临床.tsv',sep='\t');coef=pd.read_csv(B/f'{version}_开发系数.tsv',sep='\t');beta=coef[coef.model=='M1_E2F'].set_index('term').coef;tc=d[d.cohort=='TCGA-LUAD'];clinical=['age','male','stage_IB'];allcols=clinical+['E2F183_z']
 for n,x in d.groupby('cohort'):
  z={'version':version,'cohort':n,'n':len(x),'events':int(x.os_event.sum()),'age_mean_years':x.age.mean()*10,'male_fraction':x.male.mean(),'IB_fraction':x.stage_IB.mean(),'observed_OS_median_native':x.os_time.median(),'time_unit':'native unconfirmed' if n=='GSE50081' else 'days'}
  for col in ['E2F183_raw','CYT2rank_raw','E2F183_z','CYT2rank_z','CCP30rank_z','CCP31mean_z']:
   z[col+'_mean']=x[col].mean();z[col+'_sd']=x[col].std(ddof=1);lo,hi=tc[col].quantile([.05,.95]);z[col+'_outside_TCGA_5_95_fraction']=((x[col]<lo)|(x[col]>hi)).mean()
  summary.append(z);cp=x[clinical].to_numpy()@beta[clinical].to_numpy();bp=x.E2F183_z.to_numpy()*beta['E2F183_z'];parts.append({'version':version,'cohort':n,'clinical_part_sd':float(np.std(cp,ddof=1)),'E2F_part_sd':float(np.std(bp,ddof=1)),'covariance':float(np.cov(cp,bp,ddof=1)[0,1]),'clinical_part_C':concordance_index(x.os_time,-cp,x.os_event),'E2F_part_C_descriptive':concordance_index(x.os_time,-bp,x.os_event),'combined_C':concordance_index(x.os_time,-(cp+bp),x.os_event)})
  with warnings.catch_warnings(record=True) as ws:
   warnings.simplefilter('always');f=CoxPHFitter();f.fit(x[allcols+['os_time','os_event']],duration_col='os_time',event_col='os_event');s=f.summary.reset_index().rename(columns={'covariate':'term'});s.insert(0,'cohort',n);s.insert(0,'version',version);local.append(s);log.append({'version':version,'cohort':n,'events':int(x.os_event.sum()),'warnings':[str(w.message) for w in ws]})
 # Weight sensitivity, no updating of any predictions or cohorts.
 pred=pd.read_csv(B/f'{version}_固定模型外部预测.tsv',sep='\t');names=[c for c in pred if c not in ['sample','cohort','os_time','os_event']];cohorts={n:x.reset_index(drop=True) for n,x in pred.groupby('cohort')};sets={}
 for n,x in cohorts.items():
  t=x.os_time.to_numpy();e=x.os_event.to_numpy();p=x[names].to_numpy().T;i,j=np.triu_indices(len(x),1);v=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);con=np.array([(a[early]>a[late])+.5*(a[early]==a[late]) for a in p]);sets[n]=(i,j,con)
 groups={'all_pair_weighted':list(cohorts),'all_equal_cohort':list(cohorts)}
 for n in cohorts:groups['leave_out_'+n]=[x for x in cohorts if x!=n]
 boots={g:[] for g in groups};rng=np.random.default_rng(20261105)
 for _ in range(1000):
  nums={};dens={}
  for n,x in cohorts.items():
   i,j,c=sets[n];w=rng.multinomial(len(x),np.full(len(x),1/len(x)));pw=w[i]*w[j];nums[n]=c@pw;dens[n]=pw.sum()
  for g,ns in groups.items():
   if not all(dens[n] for n in ns):boots[g].append(np.full(len(names),np.nan))
   elif g=='all_equal_cohort':boots[g].append(np.mean([nums[n]/dens[n] for n in ns],axis=0))
   else:boots[g].append(sum(nums[n] for n in ns)/sum(dens[n] for n in ns))
 comparisons=[('E2F-v-clinical','M1_E2F','M0'),('immune-v-E2F','M2_E2F_CYT','M1_E2F'),('E2F-v-CCP30','M1_E2F','B_CCP30rank'),('addE2F-to-CCP30','J_CCP30rank_E2F','B_CCP30rank')]
 for g,ns in groups.items():
  a=np.array(boots[g]);pt=np.mean([sets[n][2].mean(axis=1) for n in ns],axis=0) if g=='all_equal_cohort' else sum(sets[n][2].sum(axis=1) for n in ns)/sum(len(sets[n][0]) for n in ns)
  for lab,hi,lo in comparisons:
   i=names.index(hi);j=names.index(lo);z=a[:,i]-a[:,j];l,u=np.nanpercentile(z,[2.5,97.5]);weightrows.append({'version':version,'summary':g,'metric':lab+'_deltaC','estimate':pt[i]-pt[j],'lower95':l,'upper95':u,'valid_bootstrap':int(np.isfinite(z).sum())})
pd.DataFrame(summary).to_csv(O/'队列构成与评分分布.tsv',sep='\t',index=False);pd.DataFrame(parts).to_csv(O/'固定M1_临床与增殖贡献诊断.tsv',sep='\t',index=False);pd.concat(local).to_csv(O/'各队列局部重拟合_关联诊断.tsv',sep='\t',index=False);pd.DataFrame(weightrows).to_csv(O/'队列等权与逐一去除敏感性.tsv',sep='\t',index=False);(O/'局部关联拟合日志.json').write_text(json.dumps(log,ensure_ascii=False,indent=2));print(pd.DataFrame(parts).to_string(index=False),flush=True);print(pd.DataFrame(weightrows).query("metric=='E2F-v-clinical_deltaC'").to_string(index=False),flush=True)
