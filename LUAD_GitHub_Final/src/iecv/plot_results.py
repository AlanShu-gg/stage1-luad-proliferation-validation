from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
O=Path('outputs/肺腺癌研究/阶段6最终补强_IECV');r=pd.read_csv(O/'IECV与TCGAonly_性能和增量区间.tsv',sep='\t');c=pd.read_csv(O/'同患者_新旧程序配对改善.tsv',sep='\t')
def error(ax,x,y,lo,hi,marker='o',openmark=False,label=None):
 if np.isfinite([x,lo,hi]).all():ax.errorbar(x,y,xerr=[[x-lo],[hi-x]],fmt=marker,color='black',mfc='white' if openmark else 'black',ms=5,capsize=2,label=label)
# Same target patients, new and original learning procedures both refit in bootstrap.
fig,axs=plt.subplots(1,2,figsize=(12.4,6));evals=['GSE31210','GSE37745','GSE50081','GSE72094','same_four_external_pair_weighted']
for k,proc in enumerate(['TCGAonly','IECV']):
 for i,n in enumerate(evals):
  a=r[(r.procedure==proc)&(r.evaluation==n)&(r.metric=='M1_E2F_C')].iloc[0];error(axs[0],a.estimate,i+(k-.5)*.18,a.lower95,a.upper95,marker='s' if k==0 else 'o',openmark=k==0,label=proc if i==0 else None)
axs[0].set_yticks(range(len(evals)),['GSE31210','GSE37745','GSE50081','GSE72094','Same four: pair weighted']);axs[0].set_xlabel('Clinical + E2F: held-out Harrell C');axs[0].set_title('A. Same four target sources; full-pipeline intervals',fontsize=10);axs[0].axvline(.5,color='gray',ls='--')
mods=['M0','M1_E2F','M2_E2F_CYT','B_CCP30rank','J_CCP30rank_E2F','B_CCP31mean','J_CCP31mean_E2F']
for i,m in enumerate(mods):
 a=c[(c.evaluation=='same_four_external_pair_weighted')&(c.metric==m+'_new_minus_old_C')].iloc[0];error(axs[1],a.change,i,a.lower95,a.upper95)
axs[1].set_yticks(range(len(mods)),['Clinical','Clinical + E2F','Clinical + E2F + CYT','Clinical + CCP30 rank','Clinical + CCP30 + E2F','Clinical + CCP31 mean','Clinical + CCP31 + E2F']);axs[1].set_xlabel('IECV minus TCGA-only: paired change in C');axs[1].set_title('B. Pooled within-source pairs; same 573 patients',fontsize=10);axs[1].axvline(0,color='gray',ls='--')
for ax in axs:ax.invert_yaxis();ax.grid(axis='x',alpha=.15)
fig.suptitle('IECV versus TCGA-only learning: 200 complete patient bootstrap replicates',fontsize=12);fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,fontsize=8);fig.tight_layout(rect=[0,.07,1,.96]);fig.savefig(O/'相同患者_新旧程序改善.png',dpi=180);plt.close(fig)
# Biological increments within IECV, including the held-out TCGA fold as a separate source.
evals=['GSE31210','GSE37745','GSE50081','GSE72094','TCGA-LUAD','all_five_pair_weighted'];fig,axs=plt.subplots(1,2,figsize=(12.4,6.2));specs=[[('E2F-v-clinical_deltaC','E2F added to clinical','o',False),('immune-v-E2F_deltaC','CYT added to clinical + E2F','s',True)],[('E2F-v-CCP30_deltaC','E2F versus CCP30 rank','o',False),('addE2F-to-CCP30_deltaC','E2F added to clinical + CCP30','s',True)]]
for ax,items in zip(axs,specs):
 for k,(metric,lab,mark,op) in enumerate(items):
  for i,n in enumerate(evals):
   a=r[(r.procedure=='IECV')&(r.evaluation==n)&(r.metric==metric)].iloc[0];error(ax,a.estimate,i+(k-.5)*.18,a.lower95,a.upper95,mark,op,lab if i==0 else None)
 ax.set_yticks(range(len(evals)),['GSE31210','GSE37745','GSE50081','GSE72094','TCGA-LUAD held out','All five: pair weighted']);ax.invert_yaxis();ax.axvline(0,color='gray',ls='--');ax.grid(axis='x',alpha=.15);ax.set_xlabel('Paired change in held-out Harrell C');ax.legend(fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.13),frameon=False)
axs[0].set_title('A. Clinical and biological increments',fontsize=10);axs[1].set_title('B. Established proliferation benchmark',fontsize=10);fig.suptitle('IECV biological information: five sources, 830 patients, 208 deaths',fontsize=12);fig.tight_layout(rect=[0,.07,1,.96]);fig.savefig(O/'IECV_生物学增量与基准.png',dpi=180);plt.close(fig);print('Figures saved')
