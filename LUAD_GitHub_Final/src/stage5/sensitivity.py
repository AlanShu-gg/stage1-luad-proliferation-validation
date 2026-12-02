from pathlib import Path
import pandas as pd,numpy as np,json,warnings
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
from lifelines.statistics import proportional_hazard_test
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
P=Path('work/luad_study/data');F=Path('outputs/肺腺癌研究/阶段3_冻结方案');R=Path('outputs/肺腺癌研究/阶段4_核心分析');O=Path('outputs/肺腺癌研究/阶段5_稳健性与改题评估')
base=pd.read_csv(R/'评分与临床分析表.tsv',sep='\t');c=pd.read_csv(P/'TCGA_CDR_stageI_eligible.tsv',sep='\t');background=(F/'共同基因背景_16320.txt').read_text().splitlines();genes=(F/'增殖标记_183基因.txt').read_text().splitlines()
e=pd.read_csv(P/'TCGA_LUAD_HiSeqV2.gz',sep='\t',index_col=0).loc[background,c.expression_sample];rank=(e.rank(axis=0)-.5)/len(background)
alltc=pd.DataFrame({'sample':c.expression_sample,'age':c.age_at_initial_pathologic_diagnosis/10,'male':(c.gender=='MALE').astype(int),'stage_IB':(c.ajcc_pathologic_tumor_stage=='Stage IB').astype(int),'stage':c.ajcc_pathologic_tumor_stage,'os_event':c.OS,'os_time':c['OS.time'],'E2F183_raw':rank.loc[genes].mean(axis=0).to_numpy(),'CYT2rank_raw':rank.loc[['GZMA','PRF1']].mean(axis=0).to_numpy()})
models={'M0':['age','male','stage_IB'],'M1':['age','male','stage_IB','E2F183_z'],'M2':['age','male','stage_IB','E2F183_z','CYT2rank_z']}
def fit(d,cols):
 f=CoxPHFitter();f.fit(d[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');return f
def pairs(d,pr):
 t=d.os_time.to_numpy();ev=d.os_event.to_numpy();i,j=np.triu_indices(len(d),1);v=((t[i]<t[j])&(ev[i]==1))|((t[j]<t[i])&(ev[j]==1))|((t[i]==t[j])&(ev[i]!=ev[j]));i=i[v];j=j[v];early=np.where((t[i]<t[j])|((t[i]==t[j])&(ev[i]==1)),i,j);late=np.where(early==i,j,i);return i,j,np.array([(p[early]>p[late]).astype(float)+.5*(p[early]==p[late]) for p in pr])
rows=[];diagnostics=[]
for scenario in ['age_median_imputation','all_stageI_no_substage','exclude_time_le30days']:
 ext={a:base[base.cohort==a].copy() for a in ['GSE31210','GSE50081']};mod={k:v.copy() for k,v in models.items()}
 if scenario=='age_median_imputation':
  dev=alltc[alltc.stage.isin(['Stage IA','Stage IB'])].copy();dev['age']=dev.age.fillna(dev.age.median())
 elif scenario=='all_stageI_no_substage':
  dev=alltc[alltc.age.notna()].copy();mod={k:[x for x in v if x!='stage_IB'] for k,v in mod.items()}
 else:
  dev=alltc[alltc['sample'].isin(base.loc[base.cohort=='TCGA-LUAD','sample'])&(alltc.os_time>30)].copy();ext['GSE31210']=ext['GSE31210'][ext['GSE31210'].os_time>30].copy()
 for raw in ['E2F183_raw','CYT2rank_raw']:
  mu=dev[raw].mean();sd=dev[raw].std(ddof=1);z=raw.replace('_raw','_z');dev[z]=(dev[raw]-mu)/sd
  for x in ext.values():x[z]=(x[raw]-mu)/sd
 fits={m:fit(dev,cols) for m,cols in mod.items()};diagnostics.append({'scenario':scenario,'development_n':len(dev),'development_events':int(dev.os_event.sum())})
 ps={}
 for a,x in ext.items():
  x=x.reset_index(drop=True);ext[a]=x;pr=np.array([f.predict_log_partial_hazard(x).to_numpy() for f in fits.values()]);ps[a]=pairs(x,pr)
 rng=np.random.default_rng(20261102);draws={a:[] for a in [*ext,'pooled']}
 for b in range(1000):
  nums=[];dens=[]
  for a,x in ext.items():
   w=rng.multinomial(len(x),np.full(len(x),1/len(x)));i,j,con=ps[a];pw=w[i]*w[j];num=con@pw;den=pw.sum();nums.append(num);dens.append(den);draws[a].append(num/den)
  draws['pooled'].append(sum(nums)/sum(dens))
 for a in draws:
  pt=(sum(ps[k][2].sum(axis=1) for k in ext)/sum(len(ps[k][0]) for k in ext)) if a=='pooled' else ps[a][2].mean(axis=1)
  ar=np.array(draws[a]);d21=ar[:,2]-ar[:,1];d10=ar[:,1]-ar[:,0]
  rows.append({'scenario':scenario,'cohort':a,'M0_C':pt[0],'M1_C':pt[1],'M2_C':pt[2],'M2_M1_delta':pt[2]-pt[1],'M2_M1_lo':np.percentile(d21,2.5),'M2_M1_hi':np.percentile(d21,97.5),'M1_M0_delta':pt[1]-pt[0],'M1_M0_lo':np.percentile(d10,2.5),'M1_M0_hi':np.percentile(d10,97.5)})
 print(scenario,rows[-1],flush=True)
pd.DataFrame(rows).to_csv(O/'预定敏感性分析.tsv',sep='\t',index=False);(O/'敏感性人群.json').write_text(json.dumps(diagnostics,indent=2))
# Prespecified interaction, exploratory, no replacement of primary model
main=base[base.cohort=='TCGA-LUAD'].copy();main['E2F_CYT_interaction']=main.E2F183_z*main.CYT2rank_z
f=fit(main,models['M2']+['E2F_CYT_interaction']);f.summary.to_csv(O/'预定交互探索.tsv',sep='\t')
# Residual diagnostics; raw time versus residual with rolling descriptive trend
f=fit(main,models['M2']);res=f.compute_residuals(main[models['M2']+['os_time','os_event']],kind='scaled_schoenfeld');rs=res.copy();rs['time']=main.loc[res.index,'os_time'];rs.sort_values('time',inplace=True);rs.to_csv(O/'M2_scaled_Schoenfeld.tsv',sep='\t')
fig,axs=plt.subplots(2,3,figsize=(11,6));
for ax,term in zip(axs.flat,models['M2']):
 ax.scatter(rs.time,rs[term],s=12,color='gray');ax.plot(rs.time,rs[term].rolling(15,center=True,min_periods=8).mean(),color='black');ax.axhline(0,color='gray',ls=':');ax.set_title(term);ax.set_xlabel('Days from diagnosis');ax.set_ylabel('Scaled Schoenfeld residual')
axs.flat[-1].axis('off');fig.suptitle('M2 proportional-hazards diagnostics (descriptive rolling trend)');fig.tight_layout();fig.savefig(O/'比例风险残差诊断.png',dpi=160);plt.close(fig)
print('DONE sensitivity, interaction and residual plot',flush=True)
