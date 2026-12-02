from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('outputs/肺腺癌研究/阶段6补充_分期内验证与复发筛查');B=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');s=pd.read_csv(O/'亚分期固定模型_排序比较.tsv',sep='\t');r=pd.read_csv(O/'记录复发_固定OS模型终点迁移.tsv',sep='\t');fig,axs=plt.subplots(1,2,figsize=(12,5.6));choices=[('original16320','IA','Original: stage IA'),('original16320','IB','Original: stage IB'),('bridge16065','IA','Bridge: stage IA'),('bridge16065','IB','Bridge: stage IB')]
for k,(metric,lab,marker) in enumerate([('E2F-v-clinical_deltaC','E2F added to clinical','o'),('immune-v-E2F_deltaC','CYT added to clinical + E2F','s')]):
 for i,(version,stage,label) in enumerate(choices):
  a=s[(s.version==version)&(s.stage==stage)&(s.cohort=='pair_weighted')&(s.metric==metric)].iloc[0];axs[0].errorbar(a.estimate,i+(k-.5)*.18,xerr=[[a.estimate-a.lower95],[a.upper95-a.estimate]],fmt=marker,color='black',mfc='white' if k else 'black',capsize=3,label=lab if i==0 else None)
 for i,name in enumerate(['GSE31210','GSE50081']):
  a=r[(r.cohort==name)&(r.metric==metric)].iloc[0];axs[1].errorbar(a.estimate,i+(k-.5)*.18,xerr=[[a.estimate-a.lower95],[a.upper95-a.estimate]],fmt=marker,color='black',mfc='white' if k else 'black',capsize=3)
axs[0].set_yticks(range(4),[c[2] for c in choices]);axs[0].set_title('A. Within-substage OS ranking (fixed models)',fontsize=10);axs[1].set_yticks(range(2),['GSE31210: 162 / 34 recurrences','GSE50081: 90 / 22 recurrences']);axs[1].set_title('B. Frozen OS predictions: recorded-recurrence transfer',fontsize=10)
for ax in axs:
 ax.axvline(0,color='gray',ls='--');ax.invert_yaxis();ax.set_xlabel('Paired change in Harrell C (95% conditional interval)');ax.grid(axis='x',alpha=.15)
fig.suptitle('Posthoc additions: subgroup interpretation and endpoint transport',fontsize=12);fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,fontsize=8);fig.tight_layout(rect=[0,.08,1,.96]);fig.savefig(O/'分期内与记录复发_补充结果.png',dpi=180);plt.close(fig)
# Conditional versus joint resampling: same frozen point estimates, different uncertainty targets.
a=pd.read_csv(B/'original16320_比较结果与区间.tsv',sep='\t');b=pd.read_csv(O/'联合开发外部不确定性_结果.tsv',sep='\t');fig,ax=plt.subplots(figsize=(9,4.8));choices=[('E2F-v-clinical_deltaC','E2F vs clinical'),('immune-v-E2F_deltaC','CYT added to E2F'),('E2F-v-CCP30_deltaC','E2F vs CCP30 rank'),('E2F-v-CCP31mean_deltaC','E2F vs CCP31 mean')]
for i,(metric,label) in enumerate(choices):
 x=a[(a.cohort=='all_external')&(a.metric==metric)].iloc[0];y=b[(b.cohort=='pair_weighted')&(b.metric==metric)].iloc[0];assert abs(x.estimate-y.frozen_estimate)<1e-10
 ax.errorbar(x.estimate,i-.10,xerr=[[x.estimate-x.lower95],[x.upper95-x.estimate]],fmt='s',mfc='white',color='black',capsize=3,label='Fixed development model; 1,000 external resamples' if i==0 else None)
 ax.errorbar(y.frozen_estimate,i+.10,xerr=[[y.frozen_estimate-y.joint_lower95],[y.joint_upper95-y.frozen_estimate]],fmt='o',color='black',capsize=3,label='Development + external resampling; 500 joint replicates' if i==0 else None)
ax.set_yticks(range(4),[c[1] for c in choices]);ax.invert_yaxis();ax.axvline(0,color='gray',ls='--');ax.grid(axis='x',alpha=.15);ax.set_xlabel('Paired change in C; original 16,320-gene version, three external sources');ax.set_title('Development uncertainty widens the exploratory interval');fig.legend(loc='lower center',ncol=1,frameon=False,fontsize=8);fig.tight_layout(rect=[0,.13,1,1]);fig.savefig(O/'开发不确定性_区间对照.png',dpi=180);plt.close(fig);print('Figures saved')
