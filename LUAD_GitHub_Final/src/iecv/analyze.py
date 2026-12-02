from pathlib import Path
import pandas as pd,numpy as np,json,hashlib,warnings,time
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
P=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6最终补强_IECV');start=time.time()
lock=json.loads((O/'拟合前输入与方案摘要.json').read_text());assert hashlib.sha256(Path(lock['input']).read_bytes()).hexdigest()==lock['input_sha256'];assert hashlib.sha256((O/'IECV执行方案_v1.0.md').read_bytes()).hexdigest()==lock['plan_sha256']
d=pd.read_csv(lock['input'],sep='\t');sources=sorted(d.cohort.unique());data={n:x.reset_index(drop=True) for n,x in d.groupby('cohort')};external=[n for n in sources if n!='TCGA-LUAD'];clinical=['age','male','stage_IB'];models={'M0':clinical,'M1_E2F':clinical+['E2F183_z'],'M2_E2F_CYT':clinical+['E2F183_z','CYT2rank_z'],'B_CCP30rank':clinical+['CCP30rank_z'],'J_CCP30rank_E2F':clinical+['CCP30rank_z','E2F183_z'],'B_CCP31mean':clinical+['CCP31mean_z'],'J_CCP31mean_E2F':clinical+['CCP31mean_z','E2F183_z']};names=list(models);raws=['E2F183_raw','CYT2rank_raw','CCP30rank_raw','CCP31mean_raw'];contrasts=[('E2F-v-clinical','M1_E2F','M0'),('immune-v-E2F','M2_E2F_CYT','M1_E2F'),('E2F-v-CCP30','M1_E2F','B_CCP30rank'),('E2F-v-CCP31mean','M1_E2F','B_CCP31mean'),('addE2F-to-CCP30','J_CCP30rank_E2F','B_CCP30rank'),('addE2F-to-CCP31mean','J_CCP31mean_E2F','B_CCP31mean')]
assert d['sample'].is_unique and len(d)==830 and d.os_event.sum()==208;assert np.isfinite(d[clinical+raws+['os_time','os_event']].to_numpy()).all();assert d.os_time.gt(0).all();pairs={};diagnostics=[];coefrows=[];scales={};pointpred=[];point_iecv={};point_old={};warnlog=[];fit_count=0
for n,x in data.items():
 t=x.os_time.to_numpy();e=x.os_event.to_numpy();i,j=np.triu_indices(len(x),1);v=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i);pairs[n]=(i,j,early,late)
def standardize(train,test):
 a=train.copy();b=test.copy();s={}
 for raw in raws:
  mu=float(a[raw].mean());sd=float(a[raw].std(ddof=1));assert np.isfinite(sd) and sd>0;z=raw.replace('_raw','_z');a[z]=(a[raw]-mu)/sd;b[z]=(b[raw]-mu)/sd;s[raw]={'mean':mu,'sd':sd}
 return a,b,s
def fit(train,cols,stratified,context):
 global fit_count
 with warnings.catch_warnings(record=True) as ws:
  warnings.simplefilter('always');f=CoxPHFitter(penalizer=0);use=cols+['os_time','os_event']+(['cohort'] if stratified else []);f.fit(train[use],duration_col='os_time',event_col='os_event',strata=['cohort'] if stratified else None,show_progress=False)
 fit_count+=1
 if ws:warnlog.append({'context':context,'warnings':[str(w.message) for w in ws]})
 return f
def predict(f,x,cols):return x[cols].to_numpy()@f.params_.loc[cols].to_numpy()
def contributions(n,pr):
 i,j,early,late=pairs[n];return np.array([(p[early]>p[late])+.5*(p[early]==p[late]) for p in pr])
def efron_ll(train,cols,beta):
 total=0.
 for n,x in train.groupby('cohort'):
  X=x[cols].to_numpy();eta=X@beta;T=x.os_time.to_numpy();E=x.os_event.to_numpy()
  for t in np.unique(T[E==1]):
   risk=T>=t;dead=(T==t)&(E==1);m=int(dead.sum());off=eta[risk].max();w=np.exp(eta-off);r0=w[risk].sum();d0=w[dead].sum();total+=eta[dead].sum()-sum(np.log(r0-l/m*d0)+off for l in range(m))
 return total
# Fit point estimates and save every fold model before computing its performance.
unit_checks=[]
for hold in sources:
 train=pd.concat([data[n] for n in sources if n!=hold],ignore_index=True);test=data[hold];assert not set(train['sample'])&set(test['sample']);a,b,s=standardize(train,test);scales[hold]=s;pr=[];fits={}
 diagnostics.append({'held_out':hold,'train_n':len(a),'train_deaths':int(a.os_event.sum()),'test_n':len(b),'test_deaths':int(b.os_event.sum()),'train_sources':sorted(a.cohort.unique().tolist()),'shared_sample_IDs':0})
 for m,cols in models.items():
  f=fit(a,cols,True,f'point:{hold}:{m}');fits[m]=f
  check=efron_ll(a,cols,f.params_.to_numpy());err=abs(check-f.log_likelihood_);assert err<1e-7,(hold,m,err)
  z=f.summary.reset_index().rename(columns={'covariate':'term'});z.insert(0,'model',m);z.insert(0,'held_out',hold);coefrows.append(z);pr.append(predict(f,b,cols))
  diagnostics.append({'held_out':hold,'model':m,'stratified_loglik_check_error':float(err)})
 pd.concat(coefrows).to_csv(O/'IECV_逐折开发系数与HR.tsv',sep='\t',index=False);(O/'IECV_逐折训练标准化.json').write_text(json.dumps(scales,indent=2))
 pr=np.array(pr);point_iecv[hold]=contributions(hold,pr)
 for k,m in enumerate(names):assert abs(point_iecv[hold][k].mean()-concordance_index(b.os_time,-pr[k],b.os_event))<1e-10
 pp=b[['sample','cohort','os_time','os_event']].copy()
 for k,m in enumerate(names):pp[m]=pr[k]
 pointpred.append(pp)
 if 'GSE50081' in set(a.cohort):
  changed=a.copy();changed.loc[changed.cohort=='GSE50081','os_time']*=365.25;f2=fit(changed,models['M1_E2F'],True,f'unit_check:{hold}');diff=np.max(np.abs(f2.params_.to_numpy()-fits['M1_E2F'].params_.to_numpy()));c1=concordance_index(b.os_time,-predict(fits['M1_E2F'],b,models['M1_E2F']),b.os_event);c2=concordance_index(b.os_time,-predict(f2,b,models['M1_E2F']),b.os_event);assert diff<1e-7 and abs(c1-c2)<1e-10;unit_checks.append({'held_out':hold,'coefficient_max_abs_diff':float(diff),'C_diff':float(c1-c2),'positive_time_multiplier':365.25})
 print('Point fold',hold,'done',round(time.time()-start,1),'s',flush=True)
pd.concat(pointpred).to_csv(O/'IECV_逐患者折外预测.tsv',sep='\t',index=False)
# Reproduce original TCGA-only procedure on exactly the same background and eligible test patients.
a,_,scaleold=standardize(data['TCGA-LUAD'],data['TCGA-LUAD']);oldfits={};oldpred=[];oldcoef=pd.read_csv(P/'bridge16065_开发系数.tsv',sep='\t')
for m,cols in models.items():
 f=fit(a,cols,False,f'old_point:{m}');oldfits[m]=f;x=oldcoef[oldcoef.model==m].set_index('term').coef;assert np.max(np.abs(f.params_.loc[x.index]-x))<1e-8
for hold in external:
 _,b,_=standardize(data['TCGA-LUAD'],data[hold]);pr=np.array([predict(oldfits[m],b,cols) for m,cols in models.items()]);point_old[hold]=contributions(hold,pr);pp=b[['sample','cohort','os_time','os_event']].copy()
 for k,m in enumerate(names):pp[m]=pr[k]
 oldpred.append(pp)
pd.concat(oldpred).to_csv(O/'TCGAonly_同背景同患者预测复核.tsv',sep='\t',index=False)
oldpointcsv=pd.read_csv(P/'bridge16065_各队列C.tsv',sep='\t')
for hold in external:
 for k,m in enumerate(names):assert abs(point_old[hold][k].mean()-oldpointcsv[(oldpointcsv.cohort==hold)&(oldpointcsv.model==m)].iloc[0].C)<1e-10
(O/'逐折资格及计算核验.json').write_text(json.dumps({'folds':diagnostics,'time_unit_invariance_checks':unit_checks,'TCGAonly_point_coefficients_and_C_reproduced':True,'note':'Stratum time rescaling checks numerical invariance only; origins and identity independence remain unresolved.'},ensure_ascii=False,indent=2))
ptrows=[]
for proc,sets in [('IECV',point_iecv),('TCGAonly',point_old)]:
 for n,c in sets.items():
  for k,m in enumerate(names):ptrows.append({'procedure':proc,'cohort':n,'model':m,'n':len(data[n]),'deaths':int(data[n].os_event.sum()),'comparable_pairs':len(pairs[n][0]),'C':float(c[k].mean())})
pd.DataFrame(ptrows).to_csv(O/'两程序_逐队列点估计.tsv',sep='\t',index=False)
# Full pipeline bootstrap. Source identities fixed, patients resampled within each source.
rng=np.random.default_rng(20261110);bs_new=[];bs_old=[];denrows=[];failed=[];coefficient_boot=[];expanded_checks=0
for rep in range(200):
 idx={n:rng.integers(0,len(x),len(x)) for n,x in data.items()};resampled={n:x.iloc[idx[n]].reset_index(drop=True) for n,x in data.items()};weights={n:np.bincount(idx[n],minlength=len(data[n])) for n in sources};pw={n:weights[n][pairs[n][0]]*weights[n][pairs[n][1]] for n in sources};dens=np.array([pw[n].sum() for n in sources],dtype=float);rownew=np.full((len(sources),len(models)),np.nan);rowold=np.full((len(external),len(models)),np.nan)
 try:
  for ni,hold in enumerate(sources):
   train=pd.concat([resampled[n] for n in sources if n!=hold],ignore_index=True);a,b,s=standardize(train,data[hold]);pr=[]
   for m,cols in models.items():
    f=fit(a,cols,True,f'bootstrap:{rep}:{hold}:{m}');pr.append(predict(f,b,cols))
    for term in ['E2F183_z','CYT2rank_z']:
     if term in cols:coefficient_boot.append({'replicate':rep,'held_out':hold,'model':m,'term':term,'coef_train_z':f.params_[term]})
   pr=np.array(pr);con=contributions(hold,pr);den=pw[hold].sum();rownew[ni]=con@pw[hold]/den if den else np.full(len(models),np.nan)
   if rep<3 and den:
    zz=idx[hold];explicit=np.array([concordance_index(b.os_time.to_numpy()[zz],-p[zz],b.os_event.to_numpy()[zz]) for p in pr]);assert np.max(np.abs(rownew[ni]-explicit))<1e-10;expanded_checks+=len(models)
  a,_,_=standardize(resampled['TCGA-LUAD'],data['TCGA-LUAD']);fitsold={}
  for m,cols in models.items():fitsold[m]=fit(a,cols,False,f'old_bootstrap:{rep}:{m}')
  for ni,hold in enumerate(external):
   _,b,_=standardize(resampled['TCGA-LUAD'],data[hold]);pr=np.array([predict(fitsold[m],b,cols) for m,cols in models.items()]);con=contributions(hold,pr);den=pw[hold].sum();rowold[ni]=con@pw[hold]/den if den else np.full(len(models),np.nan)
   if rep<3 and den:
    zz=idx[hold];explicit=np.array([concordance_index(b.os_time.to_numpy()[zz],-p[zz],b.os_event.to_numpy()[zz]) for p in pr]);assert np.max(np.abs(rowold[ni]-explicit))<1e-10;expanded_checks+=len(models)
 except Exception as e:
  failed.append({'replicate':rep,'error':str(e)});rownew[:]=np.nan;rowold[:]=np.nan
 bs_new.append(rownew);bs_old.append(rowold);denrows.append(dens)
 if (rep+1)%10==0:
  print('Full IECV bootstrap',rep+1,'/200; fits',fit_count,'elapsed',round(time.time()-start,1),'s',flush=True)
  np.savez_compressed(O/'IECV_bootstrap_完整流程.npz',new=np.array(bs_new),old=np.array(bs_old),pair_denominators=np.array(denrows),sources=np.array(sources),external=np.array(external),models=np.array(names))
bs_new=np.array(bs_new);bs_old=np.array(bs_old);dens=np.array(denrows);pd.DataFrame(coefficient_boot).to_csv(O/'IECV_bootstrap_生物评分系数.tsv',sep='\t',index=False)
# Summaries use only within-source pairs, never cross-source predictions.
def summary(point,boot,ns,weight):
 ii=[sources.index(n) for n in ns];ref=[float(len(pairs[n][0])) for n in ns]
 if weight=='equal_cohort':return np.mean([point[n].mean(axis=1) for n in ns],axis=0),np.mean(boot,axis=1)
 pt=sum(point[n].sum(axis=1) for n in ns)/sum(ref);dd=dens[:,ii];valid=np.isfinite(boot).all(axis=(1,2))&(dd.sum(axis=1)>0);ar=np.full((len(boot),len(models)),np.nan);ar[valid]=np.sum(boot[valid]*dd[valid,:,None],axis=1)/dd[valid].sum(axis=1)[:,None];return pt,ar
rows=[];groupstats={}
def add_metrics(proc,label,pt,ar):
 for k,m in enumerate(names):
  z=ar[:,k];n=int(np.isfinite(z).sum());lo,hi=np.nanpercentile(z,[2.5,97.5]) if n>=190 else [np.nan,np.nan];rows.append({'procedure':proc,'evaluation':label,'metric':m+'_C','estimate':pt[k],'lower95':lo,'upper95':hi,'valid_bootstrap':n,'requested':200})
 for lab,aa,bb in contrasts:
  ia=names.index(aa);ib=names.index(bb);z=ar[:,ia]-ar[:,ib];n=int(np.isfinite(z).sum());lo,hi=np.nanpercentile(z,[2.5,97.5]) if n>=190 else [np.nan,np.nan];rows.append({'procedure':proc,'evaluation':label,'metric':lab+'_deltaC','estimate':pt[ia]-pt[ib],'lower95':lo,'upper95':hi,'valid_bootstrap':n,'requested':200})
for ni,n in enumerate(sources):add_metrics('IECV',n,point_iecv[n].mean(axis=1),bs_new[:,ni,:])
for ni,n in enumerate(external):add_metrics('TCGAonly',n,point_old[n].mean(axis=1),bs_old[:,ni,:])
for label,ns in [('all_five',sources),('same_four_external',external)]:
 for weight in ['pair_weighted','equal_cohort']:
  ni=[sources.index(n) for n in ns];pt,ar=summary(point_iecv,bs_new[:,ni,:],ns,weight);key=label+'_'+weight;groupstats[('IECV',key)]=(pt,ar);add_metrics('IECV',key,pt,ar)
  if label=='same_four_external':
   pt,ar=summary(point_old,bs_old,ns,weight);groupstats[('TCGAonly',key)]=(pt,ar);add_metrics('TCGAonly',key,pt,ar)
pd.DataFrame(rows).to_csv(O/'IECV与TCGAonly_性能和增量区间.tsv',sep='\t',index=False)
change=[]
for label in external+['same_four_external_pair_weighted','same_four_external_equal_cohort']:
 if label in external:
  ia=sources.index(label);ib=external.index(label);pn=point_iecv[label].mean(axis=1);po=point_old[label].mean(axis=1);an=bs_new[:,ia,:];ao=bs_old[:,ib,:]
 else:(pn,an),(po,ao)=groupstats[('IECV',label)],groupstats[('TCGAonly',label)]
 for k,m in enumerate(names):
  zz=an[:,k]-ao[:,k];n=int(np.isfinite(zz).sum());lo,hi=np.nanpercentile(zz,[2.5,97.5]) if n>=190 else [np.nan,np.nan];change.append({'evaluation':label,'metric':m+'_new_minus_old_C','old':po[k],'new':pn[k],'change':pn[k]-po[k],'lower95':lo,'upper95':hi,'valid_bootstrap':n})
 for lab,aa,bb in contrasts:
  ia=names.index(aa);ib=names.index(bb);zz=(an[:,ia]-an[:,ib])-(ao[:,ia]-ao[:,ib]);n=int(np.isfinite(zz).sum());lo,hi=np.nanpercentile(zz,[2.5,97.5]) if n>=190 else [np.nan,np.nan];old=po[ia]-po[ib];new=pn[ia]-pn[ib];change.append({'evaluation':label,'metric':lab+'_change_in_deltaC','old':old,'new':new,'change':new-old,'lower95':lo,'upper95':hi,'valid_bootstrap':n})
pd.DataFrame(change).to_csv(O/'同患者_新旧程序配对改善.tsv',sep='\t',index=False)
(O/'运行诊断与不确定性范围.json').write_text(json.dumps({'requested_bootstrap':200,'completed':len(bs_new),'failed_replicates':failed,'warnings':warnlog,'fits_executed_including_unit_checks':fit_count,'expected_fits_without_4_unit_checks':8442,'expanded_bootstrap_model_checks':expanded_checks,'seed':20261110,'elapsed_seconds':time.time()-start,'scope':'Fixed five sources; patient bootstrap repeats all folds; development plus held-out patient uncertainty. Not future-source, feature-definition, assay or endpoint-adjudication uncertainty. Old TCGA procedure also refitted in same replicates for fair paired comparisons.'},ensure_ascii=False,indent=2))
print('DONE',round(time.time()-start,1),'seconds',flush=True);res=pd.DataFrame(rows);print(res[(res.procedure=='IECV')&res.evaluation.isin(['all_five_pair_weighted','same_four_external_pair_weighted'])].to_string(index=False),flush=True);print(pd.DataFrame(change).query("evaluation=='same_four_external_pair_weighted'").to_string(index=False),flush=True)
