from pathlib import Path
import pandas as pd,numpy as np,json
from lifelines import CoxPHFitter
from lifelines.utils import concordance_index
O=Path('outputs/肺腺癌研究/阶段5_稳健性与改题评估'); P=Path('work/luad_study')
m=pd.read_csv(P/'stage5/LUAD_meta.txt',sep='\t');m=m[m.case_id!='data_type'];s=pd.read_csv(P/'stage5/LUAD_survival.txt',sep='\t');q=m.merge(s,on='case_id',how='left',validate='one_to_one');i=q[q.Stage=='Stage I'].copy();v=i[i.OS_days.gt(0)&i.OS_event.isin([0,1])].copy();i.to_csv(O/'CPTAC_原始Ⅰ期临床核查.tsv',sep='\t',index=False)
a={'meta_n':len(m),'survival_n':len(s),'stageI_n':len(i),'stageI_valid_OS_n':len(v),'stageI_deaths':int(v.OS_event.sum()),'missing_or_invalid_OS_ID':i.loc[~i.index.isin(v.index),'case_id'].tolist(),'stageI_valid_OS_followup_days_median':float(v.OS_days.median()),'expression_downloaded':False,'note':'仅临床资格审查；未评分、未验证表达匹配或与既有队列的个体独立性。'}
(O/'CPTAC_资格审查.json').write_text(json.dumps(a,ensure_ascii=False,indent=2))
c=pd.read_csv(P/'data/GSE31210_stage2_eligible_clinical.tsv',sep='\t');c['rtime']=pd.to_numeric(c['days before relapse/censor']);c['dtime']=pd.to_numeric(c['days before death/censor']);c['revent']=c.relapse.eq('relapsed').astype(int);c['dead']=c.death.eq('dead')
bad=c[(c.rtime<=0)|c.rtime.isna()|((c.revent==1)&(c.rtime>c.dtime))];comp=c[(c.revent==0)&c.dead];monthdiff=(pd.to_numeric(c['months before relapse/censor'])*30-c.rtime).abs()>1
b={'n':len(c),'recurrences':int(c.revent.sum()),'invalid_or_recurrence_after_OS_n':len(bad),'nonrecurrence_deaths':len(comp),'nonrecurrence_death_ids':comp['sample'].tolist(),'day_vs_month_inconsistent_n':int(monthdiff.sum()),'rule':'以原始days before relapse/censor为复发时间；无复发死亡在死亡日截尾；原因别Cox，不解释为复发累积发生概率，不与OS/DFS混用。月字段与天字段不符时不使用月字段。'}
(O/'复发终点核查.json').write_text(json.dumps(b,ensure_ascii=False,indent=2));c[['sample','rtime','revent','dtime','dead']].to_csv(O/'复发终点核查明细.tsv',sep='\t',index=False)
print(a);print(b)
if len(bad): raise RuntimeError('复发终点异常，不继续拟合')
base=pd.read_csv('outputs/肺腺癌研究/阶段4_核心分析/评分与临床分析表.tsv',sep='\t');d=base[base.cohort=='GSE31210'].merge(c[['sample','rtime','revent','dtime','dead']],on='sample',validate='one_to_one');d['rtime']=np.where((d.revent==0)&d.dead,np.minimum(d.rtime,d.dtime),d.rtime)
cols=['age','male','stage_IB','E2F183_z','CYT2rank_z'];f=CoxPHFitter();f.fit(d[cols+['rtime','revent']],duration_col='rtime',event_col='revent');f.summary.to_csv(O/'探索性复发原因别Cox.tsv',sep='\t');print(f.summary.loc[['E2F183_z','CYT2rank_z'],['exp(coef)','exp(coef) lower 95%','exp(coef) upper 95%','p']])
# Endpoint transfer: fixed TCGA OS coefficients, no recurrence refitting for predictions.
co=pd.read_csv('outputs/肺腺癌研究/阶段4_核心分析/开发模型系数与HR.tsv',sep='\t');pr=[]
for k in ['M0','M1','M2']:
 be=co[co.model==k].set_index('term').coef;pr.append(d[be.index].to_numpy()@be.to_numpy())
pr=np.array(pr);rng=np.random.default_rng(20261102);draw=[]
for _ in range(1000):
 z=rng.integers(0,len(d),len(d));draw.append([concordance_index(d.rtime.to_numpy()[z],-p[z],d.revent.to_numpy()[z]) for p in pr])
draw=np.array(draw);pt=np.array([concordance_index(d.rtime,-p,d.revent) for p in pr]);out=[]
for name,value,x in [('M0_C',pt[0],draw[:,0]),('M1_C',pt[1],draw[:,1]),('M2_C',pt[2],draw[:,2]),('M1-M0',pt[1]-pt[0],draw[:,1]-draw[:,0]),('M2-M1',pt[2]-pt[1],draw[:,2]-draw[:,1])]:out.append({'metric':name,'estimate':value,'lo':np.percentile(x,2.5),'hi':np.percentile(x,97.5)})
pd.DataFrame(out).to_csv(O/'探索性OS模型迁移至复发排序.tsv',sep='\t',index=False);print(out)
