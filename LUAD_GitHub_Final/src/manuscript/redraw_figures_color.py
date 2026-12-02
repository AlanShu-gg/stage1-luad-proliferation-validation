"""Redraw submission figures from the archived estimates and confidence limits."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import FancyBboxPatch

parser = argparse.ArgumentParser()
parser.add_argument('data', type=Path)
parser.add_argument('output', type=Path)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
blue, orange, green, purple, ink = '#0072B2', '#D55E00', '#00856A', '#7851A9', '#172D45'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,
 'axes.labelsize':9,'text.color':ink,'axes.labelcolor':ink,'axes.spines.top':False,
 'axes.spines.right':False,'axes.edgecolor':'#A7B5C3','svg.fonttype':'path'})
def read(pattern):
    return pd.read_csv(next(args.data.glob(pattern)), sep='\t')
def select(frame, **fields):
    for col, value in fields.items():
        frame = frame.loc[frame[col] == value]
    assert len(frame) == 1, fields
    return frame.iloc[0]
def save(fig, name):
    for ext in ('png','tiff','svg'):
        kw = {'pil_kwargs':{'compression':'tiff_lzw'}} if ext == 'tiff' else {}
        fig.savefig(args.output / f'{name}.{ext}', dpi=300, facecolor='white', **kw)
    plt.close(fig)
def panel(ax, title, label, ref=0, axis='y'):
    ax.set_title(title, loc='left', fontweight='bold', pad=10)
    ax.grid(axis=axis, color='#E3EAF0', lw=.7)
    ax.set_axisbelow(True)
    if axis == 'y':
        ax.axhline(ref, color='#6E8193', linestyle='--', linewidth=.8)
        ax.set_ylabel(label)
    else:
        ax.axvline(ref, color='#6E8193', linestyle='--', linewidth=.8)
        ax.set_xlabel(label)
def vertical(ax, x, row, color, marker='o', value='estimate', label=None, bar=False):
    y = row[value]
    ax.vlines(x, row.lower95, row.upper95, colors=color, linewidth=1.35, zorder=3)
    ax.scatter(x, y, c=color, marker=marker, s=25, zorder=4, label=label)
    if bar:
        ax.bar(x,y,width=.23,color=color,alpha=.28,zorder=2)
def horizontal(ax, y, lo, hi, color, lw=2):
    ax.hlines(y,lo,hi,color=color,lw=lw)
    ax.vlines([lo,hi],y-.045,y+.045,color=color,lw=1)

fig,ax = plt.subplots(figsize=(8,5.3))
ax.set(xlim=(0,1),ylim=(0,1)); ax.axis('off')
cohorts=[('TCGA-LUAD','257 / 64',blue),('GSE31210','162 / 16',green),
 ('GSE50081','92 / 31',green),('GSE37745','70 / 46',purple),('GSE72094','249 / 51',purple)]
def box(x,y,w,h,title,body,color):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.009,rounding_size=.018',
                                 fc=color+'15',ec=color,lw=1.15))
    ax.text(x+.015,y+h-.028,title,color=color,va='top',weight='bold',fontsize=9.7)
    ax.text(x+.015,y+h-.087,body,va='top',fontsize=8.3,linespacing=1.45)
ax.text(.02,.955,'Study design and cohort roles',fontsize=16,weight='bold')
ax.text(.02,.898,'Native stage IA or IB lung adenocarcinoma  •  Patients / OS deaths',fontsize=9)
for i,(n,count,col) in enumerate(cohorts):
    box(.02+i*.194,.68,.177,.15,n,count,col)
box(.02,.308,.46,.28,'A   Original locked validation',
    'TCGA development → GSE31210 and GSE50081\nM0: age, sex and substage\nM1: M0 + E2F    M2: M1 + GZMA–PRF1\nPrimary contrast: M2 − M1\n16,320 genes in the ranking background',blue)
box(.52,.308,.447,.28,'B   Exploratory extensions',
    'Add GSE37745 and GSE72094\nBenchmark against CCP scores\nEvaluate development uncertainty\n16,065-gene bridge for five-source analysis',purple)
for x in (.25,.74):
    ax.annotate('',(x,.603),(x,.67),arrowprops={'arrowstyle':'-|>','color':'#8296A8','lw':1.2})
box(.02,.055,.947,.165,'C   Five-source internal–external cross-validation',
    '830 patients / 208 deaths   •   Hold out each source in turn\nTraining-only scaling and source-stratified Cox models   •   200 full-procedure bootstraps',green)
for x in (.25,.74):
    ax.annotate('',(x,.232),(x,.295),arrowprops={'arrowstyle':'-|>','color':'#8296A8','lw':1.2})
fig.subplots_adjust(left=.025,right=.98,bottom=.02,top=.98)
save(fig,'Figure1_study_design')

r = read('TableS1_*')
names = ['GSE31210','GSE50081',next(n for n in r.cohort.unique() if n not in ('GSE31210','GSE50081'))]
labels = ['GSE31210\n162 / 16','GSE50081\n92 / 31','Two sources\n254 / 47']
fig,axes=plt.subplots(2,1,figsize=(7.6,6.3),layout='constrained')
for k,(metric,label,color,mark) in enumerate([('M0_C','Clinical',purple,'o'),('M1_C','+ E2F',blue,'s'),('M2_C','+ E2F + CYT',orange,'^')]):
    for i,name in enumerate(names):
        vertical(axes[0],i+(k-1)*.21,select(r,cohort=name,metric=metric),color,mark,label=label if i==0 else None)
for k,(metric,label,color) in enumerate([('M1-M0_deltaC','E2F added to clinical',blue),('M2-M1_deltaC','CYT added to clinical + E2F',orange)]):
    for i,name in enumerate(names):
        vertical(axes[1],i+(k-.5)*.27,select(r,cohort=name,metric=metric),color,'o' if k==0 else 's',label=label if i==0 else None,bar=True)
panel(axes[0],'A   Discrimination of fixed models','Harrell C',.5)
panel(axes[1],'B   Paired increments in discrimination','Change in Harrell C')
for ax in axes:
    ax.set_xticks(range(3),labels); ax.set_xlim(-.5,2.5); ax.margins(y=.21)
    ax.legend(loc='upper right',ncol=2,frameon=False,fontsize=8)
save(fig,'Figure2_original_external_validation')

a,b = read('TableS6_*'),read('TableS19_*')
choices=[('E2F-v-clinical_deltaC','E2F added to clinical'),('immune-v-E2F_deltaC','CYT added to clinical + E2F'),
 ('E2F-v-CCP30_deltaC','E2F versus CCP30 rank'),('E2F-v-CCP31mean_deltaC','E2F versus CCP31 mean')]
fig,ax=plt.subplots(figsize=(7.8,3.75))
panel(ax,'Three external sources  •  324 patients / 93 deaths','Paired change in Harrell C',axis='x')
for i,(metric,label) in enumerate(choices):
    conditional=select(a,cohort='all_external',metric=metric)
    joint=select(b,cohort='pair_weighted',metric=metric)
    assert np.isclose(conditional.estimate,joint.frozen_estimate)
    horizontal(ax,i+.12,joint.joint_lower95,joint.joint_upper95,purple,3)
    horizontal(ax,i-.12,conditional.lower95,conditional.upper95,green,3)
    ax.scatter([conditional.estimate,joint.frozen_estimate],[i-.12,i+.12],c=[green,purple],s=22,zorder=4)
ax.set_yticks(range(4),[l for _,l in choices]);ax.invert_yaxis()
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([],[],color=green,lw=3,label='External only (1,000)'),
                   Line2D([],[],color=purple,lw=3,label='Development + external (500)')],
          frameon=False,loc='upper left',bbox_to_anchor=(-.035,-.20),ncol=2)
fig.subplots_adjust(left=.35,right=.975,top=.88,bottom=.27)
save(fig,'Figure3_development_uncertainty_and_benchmark')

r,c=read('TableS20_*'),read('TableS21_*')
sources=['GSE31210','GSE37745','GSE50081','GSE72094','same_four_external_pair_weighted']
fig,axes=plt.subplots(2,1,figsize=(7.8,6.2),layout='constrained')
shades=[blue,green,orange,purple,ink]
panel(axes[0],'A   Clinical + E2F on the same target sources','Held-out Harrell C',.5)
for name,color in zip(sources,shades):
    old,new=[select(r,procedure=p,evaluation=name,metric='M1_E2F_C') for p in ['TCGAonly','IECV']]
    axes[0].plot([0,1],[old.estimate,new.estimate],color=color,lw=1.55,marker='o',ms=4,
                 label=name if name.startswith('GSE') else 'Four-source summary')
axes[0].set_xticks([0,1],['TCGA only','IECV']);axes[0].set_xlim(-.12,1.55)
axes[0].legend(loc='center right',frameon=False,fontsize=7.5)
panel(axes[1],'B   Paired procedure comparison in 573 patients','IECV minus TCGA only (change in C)',axis='x')
models=['M0','M1_E2F','M2_E2F_CYT','B_CCP30rank','B_CCP31mean']
for i,model in enumerate(models):
    row=select(c,evaluation=sources[-1],metric=model+'_new_minus_old_C')
    color=blue if i==1 else green
    axes[1].barh(i,row.change,height=.46,color=color,alpha=.36)
    horizontal(axes[1],i,row.lower95,row.upper95,color)
    axes[1].scatter(row.change,i,c=color,s=20,zorder=4)
axes[1].set_yticks(range(5),['Clinical','Clinical + E2F','Clinical + E2F + CYT','Clinical + CCP30 rank','Clinical + CCP31 mean'])
axes[1].invert_yaxis()
save(fig,'Figure4_IECV_transportability')

cols=[('E2F-v-clinical_deltaC','E2F added\nto clinical'),('immune-v-E2F_deltaC','CYT added\nto E2F model'),
 ('E2F-v-CCP30_deltaC','E2F versus\nCCP30 rank'),('addE2F-to-CCP30_deltaC','E2F added\nto CCP30 model')]
names=sources[:4]+['TCGA-LUAD','all_five_pair_weighted']
cells=[[select(r,procedure='IECV',evaluation=n,metric=m) for m,_ in cols] for n in names]
values=np.array([[v.estimate for v in row] for row in cells])
lim=max(abs(values.min()),abs(values.max()))
fig,ax=plt.subplots(figsize=(8,4.65),layout='constrained')
im=ax.imshow(values,cmap='PuOr',norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim),aspect='auto',alpha=.48)
ax.set_xticks(range(4),[l for _,l in cols]);ax.xaxis.tick_top()
ax.set_yticks(range(6),names[:4]+['TCGA held out','Five-source summary'])
for i,row in enumerate(cells):
    for j,v in enumerate(row):
        ax.text(j,i-.12,f'{v.estimate:+.3f}',ha='center',va='center',fontweight='bold',fontsize=9)
        ax.text(j,i+.15,f'[{v.lower95:+.3f}, {v.upper95:+.3f}]',ha='center',va='center',fontsize=7.3)
for side in ax.spines.values():side.set_visible(False)
ax.set_xticks(np.arange(-.5,4),minor=True);ax.set_yticks(np.arange(-.5,6),minor=True)
ax.grid(which='minor',color='white',linewidth=1.5);ax.tick_params(which='both',length=0,pad=7)
ax.axhline(4.5,color=ink,lw=1.1)
fig.colorbar(im,ax=ax,orientation='horizontal',shrink=.66,pad=.05,aspect=30,label='Paired change in held-out Harrell C')
save(fig,'FigureS1_IECV_biological_increments')

a,b=read('TableS16_*'),read('TableS18_*')
fig,axes=plt.subplots(1,2,figsize=(8,4.55),sharey=True,layout='constrained')
contrasts=[('E2F-v-clinical_deltaC','E2F added to clinical',blue,'o'),
 ('immune-v-E2F_deltaC','CYT added to E2F model',orange,'s')]
for k,(metric,label,color,mark) in enumerate(contrasts):
    for i,version in enumerate(['original16320','bridge16065']):
        points=[]
        for j,stage in enumerate(['IA','IB']):
            row=select(a,version=version,stage=stage,cohort='pair_weighted',metric=metric)
            x=j+(i-.5)*.22+(k-.5)*.075
            vertical(axes[0],x,row,color,mark if i==0 else ('^' if k==0 else 'D'));points.append((x,row.estimate))
        axes[0].plot(*zip(*points),color=color,linestyle='-' if i==0 else ':',lw=1.3)
    for i,name in enumerate(['GSE31210','GSE50081']):
        vertical(axes[1],i+(k-.5)*.17,select(b,cohort=name,metric=metric),color,mark,label=label if i==0 else None)
panel(axes[0],'A   Overall survival by native substage','Paired change in Harrell C')
panel(axes[1],'B   Recorded recurrence','')
axes[0].set_xticks([0,1],['IA','IB']);axes[0].set_xlim(-.4,1.4)
axes[1].set_xticks([0,1],['GSE31210\n34 / 162 recurrences','GSE50081\n22 / 90 recurrences']);axes[1].set_xlim(-.42,1.42)
axes[0].legend(handles=[Line2D([],[],color=ink,lw=1.3,label='Original background'),
 Line2D([],[],color=ink,lw=1.3,ls=':',label='Bridge background')],loc='upper right',frameon=False,fontsize=7.5)
axes[1].legend(loc='upper right',frameon=False,fontsize=7.5)
axes[0].set_ylim(-.135,.333)
save(fig,'FigureS2_substage_and_recorded_recurrence')
