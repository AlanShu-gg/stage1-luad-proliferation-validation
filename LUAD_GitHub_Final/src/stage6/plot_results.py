from pathlib import Path
import numpy as np,pandas as pd,json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from lifelines import CoxPHFitter
B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');O=Path('outputs/肺腺癌研究/阶段6_投稿前证据补强')
x=pd.read_csv(O/'固定M1_临床与增殖贡献诊断.tsv',sep='\t').query("version=='bridge16065' and cohort!='TCGA-LUAD'");z=pd.read_csv(O/'队列等权与逐一去除敏感性.tsv',sep='\t').query("version=='bridge16065' and metric=='E2F-v-clinical_deltaC'")
fig,axs=plt.subplots(1,2,figsize=(12.8,5.5));ax=axs[0];ys=np.arange(len(x))
for k,(c,lab,mark) in enumerate([('clinical_part_C','Clinical component of M1','s'),('E2F_part_C_descriptive','E2F component of M1','^'),('combined_C','Combined frozen M1','o')]):ax.plot(x[c],ys+(k-1)*.15,mark,ms=6,color='black',mfc='white' if k<2 else 'black',label=lab)
ax.axvline(.5,color='gray',ls='--',lw=1);ax.set_yticks(ys,x.cohort);ax.invert_yaxis();ax.set_xlim(.4,.75);ax.set_xlabel('Harrell C (descriptive decomposition)');ax.set_title('A. Frozen M1 components; no local updating',fontsize=10);ax.grid(axis='x',alpha=.15)
ax=axs[1];labs=[]
for i,r in enumerate(z.itertuples()):
 lab=r.summary.replace('all_pair_weighted','All: pair weighted').replace('all_equal_cohort','All: equal cohort').replace('leave_out_','Omit ');labs.append(lab);ax.errorbar(r.estimate,i,xerr=[[r.estimate-r.lower95],[r.upper95-r.estimate]],fmt='o',color='black',ms=5,capsize=3)
ax.axvline(0,color='gray',ls='--',lw=1);ax.set_yticks(range(len(z)),labs);ax.invert_yaxis();ax.set_xlabel('E2F added to clinical: paired change in C');ax.set_title('B. Weight and leave-one-cohort-out sensitivity',fontsize=10);ax.grid(axis='x',alpha=.15)
fig.suptitle('Transport diagnostics: exploratory 16,065-gene bridge version',fontsize=12);fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=3,fontsize=8,frameon=False);fig.tight_layout(rect=[0,.10,1,.96]);fig.savefig(O/'跨队列迁移与权重敏感性.png',dpi=180);plt.close(fig)
# Scaled Schoenfeld residual descriptive plot, transformed failure time matches primary PH test.
d=pd.read_csv(B/'original16320_评分临床.tsv',sep='\t');d=d[d.cohort=='TCGA-LUAD'].reset_index(drop=True);cols=['age','male','stage_IB','E2F183_z','CYT2rank_z'];f=CoxPHFitter();f.fit(d[cols+['os_time','os_event']],duration_col='os_time',event_col='os_event');r=f.compute_residuals(d[cols+['os_time','os_event']],kind='scaled_schoenfeld');r['time']=d.loc[r.index,'os_time'];S=1.;km={}
for t in np.unique(d.os_time):km[t]=1-S;S*=1-d.loc[d.os_time==t,'os_event'].sum()/(d.os_time>=t).sum()
r['KM_left_1minusS']=r.time.map(km);r=r.sort_values(['KM_left_1minusS','time']);r.to_csv(O/'M2_KM变换_缩放Schoenfeld残差.tsv',sep='\t',index=False);fig,axs=plt.subplots(2,3,figsize=(11.5,6))
for ax,c in zip(axs.flat,cols):
 ax.scatter(r.KM_left_1minusS,r[c],s=14,color='gray',alpha=.75);ax.plot(r.KM_left_1minusS,r[c].rolling(15,center=True,min_periods=8).mean(),color='black');ax.axhline(0,color='gray',ls=':');ax.set_title(c);ax.set_xlabel('1 - KM survival just before failure');ax.set_ylabel('Scaled Schoenfeld residual')
axs.flat[-1].axis('off');fig.suptitle('TCGA M2: descriptive PH diagnostics; rolling trend has no confidence band');fig.tight_layout();fig.savefig(O/'M2_KM变换_PH诊断.png',dpi=170);plt.close(fig)
print('Two diagnostic figures saved')
