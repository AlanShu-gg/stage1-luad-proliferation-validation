from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize

out=Path('outputs/肺腺癌研究/阶段8_四项补充分析')
f=out/'Figures';f.mkdir(exist_ok=True)
blue,orange,green,purple='#0072B2','#D55E00','#00856A','#7851A9'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'path'})
def data(name):return pd.read_csv(out/(name+'.tsv'),sep='\t')
def save(fig,name):
    for ext in ['png','tiff','svg']:
        extra={'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {}
        fig.savefig(f/f'{name}.{ext}',dpi=300,facecolor='white',**extra)
    plt.close(fig)
r=data('patient_rank_changes');q=data('rank_summary')
fig,axs=plt.subplots(1,2,figsize=(8.5,4.25),layout='constrained')
for (name,z),color in zip(r.groupby('contrast'),[green,blue,orange]):
    x=np.sort(np.abs(z.delta)*100)
    axs[0].step(x,np.arange(1,len(x)+1)/len(x)*100,where='post',label=name,color=color,lw=2)
axs[0].axvline(10,color='gray',ls='--');axs[0].set(xlabel='Absolute change in percentile points',ylabel='Cumulative share of patients (%)',title='A  Fold-held-out ranking changes')
axs[0].legend(frameon=False,fontsize=8,loc='lower right')
z=q.query("contrast=='E2F vs clinical'")
y=np.arange(len(z));stable=100*z.supported/z.n;unstable=100*(z.moved-z.supported)/z.n
axs[1].barh(y,stable,color=blue,label='≥80% bootstrap support')
axs[1].barh(y,unstable,left=stable,color='#89BBD8',label='<80% support')
axs[1].barh(y,100-stable-unstable,left=stable+unstable,color='#E7EDF3',label='Shift <10 points')
axs[1].set(yticks=y,yticklabels=z.cohort,xlim=(0,100),xlabel='Patients within source (%)',title='B  E2F versus clinical')
axs[1].invert_yaxis();axs[1].legend(loc='upper center',bbox_to_anchor=(.5,-.17),frameon=False,fontsize=8)
save(fig,'Figure5_patient_rank_stability')

z=data('score_overlap_iecv');q=data('overlap_paired_intervals');q=q[q.cohort.str.startswith('All five')]
fig,axs=plt.subplots(1,2,figsize=(8.5,4.1),gridspec_kw={'width_ratios':[1.1,1]},layout='constrained')
y=np.arange(len(z));a=z.rho_nonoverlap_CCP30;b=z.rho_E2F_CCP30
axs[0].hlines(y,a,b,color='#BAC5CF',lw=2);axs[0].scatter(b,y,label='Full E2F',color=blue,s=49)
axs[0].scatter(a,y,label='E2F excluding shared genes',color=green,marker='s',s=43)
axs[0].set(yticks=y,yticklabels=z.cohort,xlim=(.935,.99),xlabel='Spearman correlation with CCP30',title='A  Removing 15 shared genes')
axs[0].invert_yaxis();axs[0].legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.15),fontsize=8)
axs[1].axvline(0,color='gray',ls='--')
labs=['Reduced E2F\nvs clinical','Reduced E2F\nvs full E2F','Reduced E2F added\nto CCP30 model']
for i,(_,v) in enumerate(q.iterrows()):
    axs[1].hlines(i,v.lower95_conditional,v.upper95_conditional,color=[green,blue,purple][i],lw=3)
    axs[1].scatter(v.delta_C,i,color=[green,blue,purple][i],s=43)
axs[1].set(yticks=range(3),yticklabels=labs,xlabel='Paired change in Harrell C',title='B  Five-source IECV')
axs[1].invert_yaxis()
save(fig,'Figure6_E2F_CCP_overlap')

t=data('time_effect_curves');tests=data('time_effect_tests').set_index('cohort')
fig,axs=plt.subplots(1,len(t.cohort.unique()),figsize=(8.5,3.55),sharey=True,layout='constrained')
for (cohort,z),ax,c in zip(t.groupby('cohort'),axs,[green,purple,blue]):
    ax.fill_between(z.year,z.lower,z.upper,color=c,alpha=.21);ax.plot(z.year,z.hr,color=c,lw=2)
    ax.axhline(1,color='gray',ls='--');ax.set(xticks=[1,2,3],xlabel='Years',title=cohort)
    ax.text(.05,.95,f'Interaction P = {tests.loc[cohort,"p_lr"]:.2f}',transform=ax.transAxes,va='top',fontsize=8)
    ax.set_ylim(.65,2.55)
axs[0].set_ylabel('Hazard ratio per SD of E2F')
save(fig,'FigureS3_time_varying_E2F')

z=data('single_cell_donor_category')
cats=z.groupby('category').E2F_rank.median().sort_values().index.tolist()
fig,axs=plt.subplots(1,2,figsize=(8.5,4.8),gridspec_kw={'width_ratios':[1.35,1]},layout='constrained')
for i,cat in enumerate(cats):
    g=z[z.category==cat]
    axs[0].scatter(g.E2F_rank,i+np.linspace(-.16,.16,len(g)),s=22,alpha=.76,color=blue if 'epithelial' in cat.lower() else green)
    axs[0].plot([g.E2F_rank.median()]*2,[i-.27,i+.27],color='#243C53',lw=2)
axs[0].set(yticks=range(len(cats)),yticklabels=[f'{c} ({z[z.category==c].donor.nunique()})' for c in cats],xlabel='E2F pseudobulk rank score',title='A  E2F across patient pseudobulks')
for i,cat in enumerate(cats):
    g=z[z.category==cat]
    for j,gene in enumerate(['GZMA','PRF1']):
        det=g[gene+'_fraction'].median();v=g[gene+'_logCPM'].median()
        axs[1].scatter(j,i,s=34+390*det,c=[v],cmap='magma_r',norm=Normalize(0,8),edgecolors='#8593A0',linewidth=.4)
axs[1].set(xticks=[0,1],xticklabels=['GZMA','PRF1'],yticks=range(len(cats)),yticklabels=[],xlim=(-.6,1.6),title='B  Cytotoxic transcripts')
for ax in axs:ax.set_ylim(-.6,len(cats)-.4)
sm=plt.cm.ScalarMappable(norm=Normalize(0,8),cmap='magma_r')
fig.colorbar(sm,ax=axs[1],label='Median log(1 + CPM)',shrink=.72)
for val in [.10,.30,.60]:axs[1].scatter([],[],s=34+390*val,color='#A6AEBA',label=f'{val:.0%}')
axs[1].legend(loc='upper center',bbox_to_anchor=(.5,-.15),ncol=3,frameon=False,fontsize=8,title='Median detection')
save(fig,'FigureS4_single_cell_localization')
