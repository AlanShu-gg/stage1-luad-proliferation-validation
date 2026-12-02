from pathlib import Path
import pandas as pd,numpy as np,json,gzip,hashlib,xml.etree.ElementTree as ET
P=Path('work/luad_study/data');W=Path('work/luad_study/stage5b');O=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');F=Path('outputs/肺腺癌研究/阶段3_冻结方案');R=Path('outputs/肺腺癌研究/阶段4_核心分析')
bg=(F/'共同基因背景_16320.txt').read_text().splitlines();eg=(F/'增殖标记_183基因.txt').read_text().splitlines();orig=(O/'CCP31_原始基因清单.txt').read_text().splitlines();aliases={'CDC2':'CDK1','C18orf24':'SKA1','ORC6L':'ORC6'}
r=ET.parse(W/'CCP_alias_NCBI_gene.xml').getroot();confirmed={x.findtext('.//Gene-ref_locus'):[a.text for a in x.findall('.//Gene-ref_syn_E')] for x in r.findall('Entrezgene')}
for a,b in aliases.items():assert a in confirmed[b]
ccp=[aliases.get(g,g) for g in orig];ccprank=[g for g in ccp if g in bg];assert len(ccprank)==30 and set(ccp)-set(ccprank)=={'ORC6'}
base=pd.read_csv(R/'评分与临床分析表.tsv',sep='\t');clinical={k:d.copy() for k,d in base.groupby('cohort')}
for name in ['GSE37745','GSE72094']:
 c=pd.read_csv(O/f'{name}_纳入临床.tsv',sep='\t');d=c[['sample','age','male','stage_IB','os_time','os_event']].copy();d['age']/=10;d['cohort']=name;clinical[name]=d
mp={}
with (P/'GPL570_full.txt').open() as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 h=next(f).strip().split('\t');ix=h.index('Gene Symbol')
 for l in f:
  if l.startswith('!platform_table_end'):break
  a=l.rstrip('\n').split('\t')
  if len(a)>ix and a[ix] and a[ix]!='---' and '///' not in a[ix]:mp[a[0]]=a[ix]
with gzip.open(P/'GSE31210_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):break
 x=pd.read_csv(f,sep='\t',index_col=0,comment='!');x=x.loc[:,clinical['GSE31210']['sample']];x=np.log2(x.clip(lower=1))
probes={'GSE31210':x,'GSE50081':pd.read_pickle(P/'GSE50081_eligible_probe_matrix.pkl'),'GSE37745':pd.read_pickle(W/'GSE37745_probe.pkl')}
expr={};means={}
for name,x in probes.items():
 y=x.loc[x.index.isin(mp)];expr[name]=y.groupby(y.index.map(mp)).median();means[name]=y.groupby(y.index.map({p:aliases.get(g,g) for p,g in mp.items()})).mean()
expr['TCGA-LUAD']=pd.read_csv(P/'TCGA_LUAD_HiSeqV2.gz',sep='\t',index_col=0).loc[:,clinical['TCGA-LUAD']['sample']];means['TCGA-LUAD']=expr['TCGA-LUAD'].groupby([aliases.get(g,g) for g in expr['TCGA-LUAD'].index]).mean()
expr['GSE72094']=pd.read_pickle(W/'GSE72094_gene_median.pkl')
# custom platform annotation for full CCP mean-expression research implementation
mp2={}
with (P/'GPL15048_full.txt').open() as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 h=next(f).strip().split('\t');ix=h.index('GeneSymbol')
 for l in f:
  if l.startswith('!platform_table_end'):break
  a=l.rstrip().split('\t')
  if len(a)>ix and a[ix] and a[ix]!='---' and '///' not in a[ix]:mp2[a[0]]=aliases.get(a[ix],a[ix])
x=pd.read_pickle(W/'GSE72094_probe.pkl');y=x.loc[x.index.isin(mp2)];means['GSE72094']=y.groupby(y.index.map(mp2)).mean()
bridge=sorted(set(bg)&set(expr['GSE72094'].index));assert len(bridge)==16065 and set(eg).issubset(bridge) and set(ccprank).issubset(bridge)
(O/'桥接背景_16065.txt').write_text('\n'.join(bridge)+'\n');(O/'CCP30_共同背景秩标记.txt').write_text('\n'.join(ccprank)+'\n');pd.DataFrame({'original_symbol':orig,'verified_expression_symbol':ccp,'included_rank_common30':[g in ccprank for g in ccp]}).to_csv(O/'CCP31_映射与覆盖.tsv',sep='\t',index=False)
# Freeze feature specification before inspecting any new score-outcome performance.
spec={'title':'Ⅰ期肺腺癌增殖评分的跨队列预后价值及细胞毒性免疫信息的增量评估','original_background_n':len(bg),'bridge_background_n':len(bridge),'bridge_E2F_n':len(eg),'rank_CCP_n':len(ccprank),'mean_expression_CCP_n':31,'aliases':aliases,'original_CCP_source':'Cuzick 2011, PMC3091030, Table 1; Wistuba 2013 PMC3834029 mean expression methods','benchmark_status':'posthoc research reimplementation, not original commercial assay; CCP rank has 30/31 genes','selection':'all qualified new cohorts reported; no score/outcome selection'}
(O/'拟合前特征锁定.json').write_text(json.dumps(spec,ensure_ascii=False,indent=2))
for name,x in expr.items():
 x=x.loc[:,clinical[name]['sample']];expr[name]=x;assert np.isfinite(x.to_numpy()).all();assert set(ccp).issubset(means[name].index),(name,set(ccp)-set(means[name].index))
 x.to_pickle(W/f'{name}_gene_median.pkl')
# Expression near-duplication screen uses one deterministic common background and no outcome data.
rankmat={}
for name,x in expr.items():
 a=x.loc[bridge].rank(axis=0).to_numpy();a-=a.mean(axis=0);a/=np.sqrt((a*a).sum(axis=0));rankmat[name]=a
screen=[]
for new in ['GSE37745','GSE72094']:
 for old in ['TCGA-LUAD','GSE31210','GSE50081']+(['GSE37745'] if new=='GSE72094' else []):
  a=rankmat[new].T@rankmat[old];i,j=np.unravel_index(a.argmax(),a.shape);screen.append({'new':new,'reference':old,'max_rank_correlation':float(a[i,j]),'new_sample':expr[new].columns[i],'reference_sample':expr[old].columns[j],'pairs_ge_0_995':int((a>=.995).sum())})
 hashes=[hashlib.sha256(x.to_numpy(dtype='float64').tobytes()).hexdigest() for _,x in expr[new].items()];assert len(hashes)==len(set(hashes)),new
pd.DataFrame(screen).to_csv(O/'新增队列表达近重复筛查.tsv',sep='\t',index=False)
for version,background,names in [('original16320',bg,['TCGA-LUAD','GSE31210','GSE50081','GSE37745']),('bridge16065',bridge,list(expr))]:
 ds=[]
 for name in names:
  x=expr[name];r=(x.loc[background].rank(axis=0)-.5)/len(background);d=clinical[name].copy().set_index('sample');d['E2F183_raw']=r.loc[eg].mean(axis=0);d['CYT2rank_raw']=r.loc[['GZMA','PRF1']].mean(axis=0);d['CCP30rank_raw']=r.loc[ccprank].mean(axis=0);d['CCP31mean_raw']=means[name].loc[ccp,d.index].mean(axis=0);ds.append(d.reset_index())
 data=pd.concat(ds,ignore_index=True);sc={}
 for raw in ['E2F183_raw','CYT2rank_raw','CCP30rank_raw','CCP31mean_raw']:
  v=data.loc[data.cohort=='TCGA-LUAD',raw];mu=v.mean();sd=v.std(ddof=1);data[raw.replace('_raw','_z')]=(data[raw]-mu)/sd;sc[raw]={'mean':mu,'sd':sd}
 if version=='original16320':
  a=data[data.cohort.isin(base.cohort.unique())].merge(base[['sample','E2F183_z','CYT2rank_z']],on='sample',suffixes=('_new','_old'))
  assert np.max(np.abs(a.E2F183_z_new-a.E2F183_z_old))<1e-10;assert np.max(np.abs(a.CYT2rank_z_new-a.CYT2rank_z_old))<1e-10
 data.to_csv(O/f'{version}_评分临床.tsv',sep='\t',index=False);(O/f'{version}_开发标准化.json').write_text(json.dumps(sc,indent=2))
print('DONE features',json.dumps(spec,ensure_ascii=False),flush=True);print(pd.DataFrame(screen).to_string(index=False),flush=True)
