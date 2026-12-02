from pathlib import Path
import json,hashlib,gzip,sys,warnings,platform
import numpy as np,pandas as pd,scipy
from scipy.stats import chi2
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test
from lifelines.utils import concordance_index
import lifelines
P=Path('work/luad_study/data');F=Path('outputs/肺腺癌研究/阶段3_冻结方案');O=Path('outputs/肺腺癌研究/阶段4_核心分析');O.mkdir(exist_ok=True)
cfg=json.loads((F/'分析配置_v1.0.json').read_text());manifest=json.loads((F/'冻结文件_SHA256.json').read_text())
for k,v in manifest.items():assert hashlib.sha256((F/k).read_bytes()).hexdigest()==v,k
for k,v in cfg['input_sha256'].items():assert hashlib.sha256(Path(k).read_bytes()).hexdigest()==v,k
print('Frozen inputs verified',flush=True)
clinical=pd.read_csv(F/'主分析纳入清单.tsv',sep='\t');background=(F/'共同基因背景_16320.txt').read_text().splitlines();markers=(F/'增殖标记_183基因.txt').read_text().splitlines()
mapping={}
with (P/'GPL570_full.txt').open() as f:
 for line in f:
  if line.startswith('!platform_table_begin'):break
 h=next(f).strip().split('\t');i=h.index('Gene Symbol')
 for line in f:
  if line.startswith('!platform_table_end'):break
  r=line.rstrip('\n').split('\t')
  if len(r)>i and r[i] and r[i]!='---' and '///' not in r[i]:mapping[r[0]]=r[i]
def aggregate(x):
 x=x.loc[x.index.isin(mapping)];return x.groupby(x.index.map(mapping)).median()
with gzip.open(P/'GSE31210_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!series_matrix_table_begin'):break
 g31210=pd.read_csv(f,sep='\t',index_col=0,comment='!')
g31210=g31210.loc[:,clinical.loc[clinical.cohort=='GSE31210','sample']]
g31210=aggregate(np.log2(g31210.clip(lower=1)))
g50081=aggregate(pd.read_pickle(P/'GSE50081_eligible_probe_matrix.pkl'))
tcga=pd.read_csv(P/'TCGA_LUAD_HiSeqV2.gz',sep='\t',index_col=0)
expr={'TCGA-LUAD':tcga,'GSE31210':g31210,'GSE50081':g50081}
scores=[]
for name,x in expr.items():
 ids=clinical.loc[clinical.cohort==name,'sample'];x=x.loc[background,ids]
 assert np.isfinite(x.to_numpy()).all(),name
 ranks=(x.rank(axis=0,method='average')-.5)/len(background)
 z=pd.DataFrame({'sample':ids.to_list(),'E2F183_raw':ranks.loc[markers].mean(axis=0).to_numpy(),'CYT2rank_raw':ranks.loc[['GZMA','PRF1']].mean(axis=0).to_numpy()});scores.append(z)
data=clinical.merge(pd.concat(scores),on='sample',validate='one_to_one');devmask=data.cohort=='TCGA-LUAD';scaling={}
for raw in ['E2F183_raw','CYT2rank_raw']:
 mu=float(data.loc[devmask,raw].mean());sd=float(data.loc[devmask,raw].std(ddof=1));assert sd>0
 scaling[raw]={'mean':mu,'sd':sd};data[raw.replace('_raw','_z')]=(data[raw]-mu)/sd
data['age']=data['age']/10
models={m:cols for m,cols in cfg['models'].items()};dev=data.loc[devmask].reset_index(drop=True);external={a:data[data.cohort==a].reset_index(drop=True) for a in cfg['external']}
(O/'评分与临床分析表.tsv').write_text(data.to_csv(sep='\t',index=False));(O/'开发评分变换.json').write_text(json.dumps(scaling,indent=2))
fits={};coef=[];fitlog=[]
def fit(d,cols):
 with warnings.catch_warnings(record=True) as ws:
  warnings.simplefilter('always');f=CoxPHFitter(penalizer=0);f.fit(d[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event',show_progress=False)
 return f,[str(w.message) for w in ws]
for m,cols in models.items():
 f,ws=fit(dev,cols);fits[m]=f;fitlog.append({'model':m,'warnings':ws});s=f.summary.copy();s.insert(0,'model',m);s.insert(1,'term',s.index);coef.append(s.reset_index(drop=True))
pd.concat(coef).to_csv(O/'开发模型系数与HR.tsv',sep='\t',index=False)
# Exact comparable pairs, including death versus censor at identical times.
def pairdata(d,pred):
 t=d.os_time.to_numpy();e=d.os_event.to_numpy();i,j=np.triu_indices(len(d),1)
 valid=((t[i]<t[j])&(e[i]==1))|((t[j]<t[i])&(e[j]==1))|((t[i]==t[j])&(e[i]!=e[j]))
 i=i[valid];j=j[valid];early=np.where((t[i]<t[j])|((t[i]==t[j])&(e[i]==1)),i,j);late=np.where(early==i,j,i)
 contrib=np.array([(p[early]>p[late]).astype(float)+.5*(p[early]==p[late]) for p in pred]);return i,j,contrib
preds={};pairsets={};point=[]
for name,d in {'TCGA-LUAD':dev,**external}.items():
 pr=np.array([fits[m].predict_log_partial_hazard(d).to_numpy() for m in models]);preds[name]=pr;i,j,con=pairdata(d,pr);pairsets[name]=(i,j,con)
 for k,m in enumerate(models):
  c=float(con[k].mean());reference=concordance_index(d.os_time,-pr[k],d.os_event);assert abs(c-reference)<1e-10
  point.append({'cohort':name,'model':m,'n':len(d),'events':int(d.os_event.sum()),'comparable_pairs':len(i),'C':c})
print('Point C indices',point,flush=True)
# Patient-level bootstrap as multinomial multiplicity weights on fixed pair arrays.
rng=np.random.default_rng(cfg['seed']);boots={a:[] for a in external};pooled=[];failed=0
for b in range(cfg['bootstrap_external']):
 nums=[];dens=[]
 for name,d in external.items():
  w=rng.multinomial(len(d),np.full(len(d),1/len(d)));i,j,con=pairsets[name];pw=w[i]*w[j];den=pw.sum()
  if den==0:boots[name].append([np.nan]*3);continue
  num=con@pw;boots[name].append((num/den).tolist());nums.append(num);dens.append(den)
 if len(dens)==len(external):pooled.append((sum(nums)/sum(dens)).tolist())
 else:pooled.append([np.nan]*3);failed+=1
rows=[]
for name,bs in {**boots,'external_within_cohort_pair_weighted':pooled}.items():
 a=np.array(bs);pd.DataFrame(a,columns=list(models)).to_csv(O/(name+'_bootstrap_C.tsv'),sep='\t',index=False)
 if name in external:
  pt=np.array([r['C'] for r in point if r['cohort']==name])
 else:
  total=sum(len(pairsets[k][0]) for k in external);pt=sum(pairsets[k][2].sum(axis=1) for k in external)/total
 for k,m in enumerate(models):
  lo,hi=np.nanpercentile(a[:,k],[2.5,97.5]);rows.append({'cohort':name,'metric':m+'_C','estimate':float(pt[k]),'lower95':float(lo),'upper95':float(hi),'valid_bootstrap':int(np.isfinite(a[:,k]).sum())})
 for label,hi,lo in [('M2-M1',2,1),('M2-M0',2,0),('M1-M0',1,0)]:
  vals=a[:,hi]-a[:,lo];l,u=np.nanpercentile(vals,[2.5,97.5]);rows.append({'cohort':name,'metric':label+'_deltaC','estimate':float(pt[hi]-pt[lo]),'lower95':float(l),'upper95':float(u),'valid_bootstrap':int(np.isfinite(vals).sum())})
pd.DataFrame(point).to_csv(O/'各队列固定模型C指数.tsv',sep='\t',index=False);pd.DataFrame(rows).to_csv(O/'外部验证_C指数与增量区间.tsv',sep='\t',index=False)
print('External bootstrap complete',flush=True)
# Model diagnostics and primary nested likelihood ratio, not external predictive tests.
ph=[]
for m,f in fits.items():
 try:
  res=proportional_hazard_test(f,dev[models[m]+['os_time','os_event']],time_transform='rank').summary
  res=res.reset_index().rename(columns={'index':'term'});res.insert(0,'model',m);ph.append(res)
 except Exception as exc:fitlog.append({'model':m,'PH_error':str(exc)})
if ph:pd.concat(ph).to_csv(O/'比例风险逐变量检验.tsv',sep='\t',index=False)
lr=2*(fits['M2'].log_likelihood_-fits['M1'].log_likelihood_);diag={'M2_vs_M1_LR':float(lr),'df':1,'p':float(chi2.sf(lr,1)),'fit_warnings':fitlog}
(O/'模型诊断.json').write_text(json.dumps(diag,ensure_ascii=False,indent=2))
# Bootstrap internal validation: refit transformations and all model coefficients.
rng=np.random.default_rng(cfg['seed']+1);internal=[]
for b in range(cfg['bootstrap_internal']):
 idx=rng.integers(0,len(dev),len(dev));train=dev.iloc[idx].reset_index(drop=True).copy();orig=dev.copy()
 for raw in scaling:
  mu=train[raw].mean();sd=train[raw].std(ddof=1);z=raw.replace('_raw','_z');train[z]=(train[raw]-mu)/sd;orig[z]=(orig[raw]-mu)/sd
 for m,cols in models.items():
  try:
   f,ws=fit(train,cols);p1=f.predict_log_partial_hazard(train);p2=f.predict_log_partial_hazard(orig)
   ct=concordance_index(train.os_time,-p1,train.os_event);co=concordance_index(orig.os_time,-p2,orig.os_event)
   internal.append({'replicate':b,'model':m,'C_bootstrap_train':ct,'C_original':co,'optimism':ct-co,'warnings':len(ws),'error':''})
  except Exception as exc:internal.append({'replicate':b,'model':m,'error':str(exc)})
 if (b+1)%25==0:print('Internal bootstrap',b+1,'of',cfg['bootstrap_internal'],flush=True)
i=pd.DataFrame(internal);i.to_csv(O/'内部验证_bootstrap明细.tsv',sep='\t',index=False);summary=[]
for m in models:
 vals=i[(i.model==m)&(i.error=='')]['optimism'];apparent=next(x['C'] for x in point if x['cohort']=='TCGA-LUAD' and x['model']==m)
 summary.append({'model':m,'apparent_C':apparent,'mean_optimism':float(vals.mean()),'optimism_corrected_C':float(apparent-vals.mean()),'successful':len(vals),'requested':cfg['bootstrap_internal']})
pd.DataFrame(summary).to_csv(O/'内部验证_乐观偏倚校正.tsv',sep='\t',index=False)
(O/'运行环境.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'lifelines':lifelines.__version__,'seed':cfg['seed'],'frozen_config_sha256':hashlib.sha256((F/'分析配置_v1.0.json').read_bytes()).hexdigest()},indent=2))
print('DONE',json.dumps({'external':rows,'internal':summary,'diagnostics':diag},ensure_ascii=False),flush=True)
