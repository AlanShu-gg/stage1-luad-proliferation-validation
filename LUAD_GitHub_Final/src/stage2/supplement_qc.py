import json,csv,gzip,hashlib,io
from pathlib import Path
import pandas as pd,numpy as np
P=Path('work/luad_study/data');O=Path('outputs/肺腺癌研究');E=P/'ebi_GSE50081';N=P/'ncbi_GSE50081'
cl=pd.read_csv(P/'GSE50081_stage2_eligible_clinical.tsv',sep='\t');series={};missing=[];sources={};crosscheck=[]
for s in cl['sample']:
 ep=E/(s+'_sample_table.txt');npth=N/(s+'.txt')
 def read(path,ncbi=False):
  t=path.read_text()
  if ncbi:t=t.split('!sample_table_begin',1)[1].split('!sample_table_end',1)[0].strip()
  return pd.read_csv(io.StringIO(t),sep='\t',index_col=0)['VALUE']
 if ep.exists():v=read(ep);sources[s]='EMBL-EBI'
 elif npth.exists():v=read(npth,True);sources[s]='NCBI'
 else:missing.append(s);continue
 if len(v)!=54675 or v.index.duplicated().any() or pd.to_numeric(v,errors='coerce').isna().any():raise ValueError('bad sample '+s)
 series[s]=v.astype(float)
 if ep.exists() and npth.exists():crosscheck.append(float(np.max(np.abs(v-read(npth,True)))))
if missing:raise RuntimeError('Still missing '+str(len(missing))+' samples')
a=pd.DataFrame(series);a.to_pickle(P/'GSE50081_eligible_probe_matrix.pkl')
# parse platform's unambiguous mappings only
mapping={}
with (P/'GPL570_full.txt').open() as f:
 for l in f:
  if l.startswith('!platform_table_begin'):break
 h=next(f).strip().split('\t');i=h.index('Gene Symbol')
 for l in f:
  if l.startswith('!platform_table_end'):break
  r=l.rstrip('\n').split('\t')
  if len(r)>i and r[i] and r[i]!='---' and '///' not in r[i]:mapping[r[0]]=r[i]
with gzip.open(P/'GSE31210_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):break
 b=pd.read_csv(f,sep='\t',index_col=0,comment='!')
sel=pd.read_csv(P/'GSE31210_stage2_eligible_clinical.tsv',sep='\t')['sample'];b=b.loc[:,sel];b.index=b.index.astype(str)
# GPL570 MAS5 GSE31210 linear intensities are log2-transformed for expression QC only.
if float(np.nanpercentile(b.to_numpy(dtype=float),99))>50:
 b=np.log2(b.clip(lower=1))
# aggregate mapped probes to genes, no biological scores computed
ag=a.loc[a.index.isin(mapping)].groupby(a.index[a.index.isin(mapping)].map(mapping)).median()
bg=b.loc[b.index.isin(mapping)].groupby(b.index[b.index.isin(mapping)].map(mapping)).median()
tc=pd.read_csv(P/'TCGA_LUAD_HiSeqV2.gz',sep='\t',index_col=0)
cc=pd.read_csv(P/'TCGA_CDR_stageI_eligible.tsv',sep='\t');tc=tc.loc[:,cc.expression_sample]
common=sorted(set(ag.index)&set(bg.index)&set(tc.index));genes=json.loads((P/'e2f.json').read_text())['HALLMARK_E2F_TARGETS']['geneSymbols'];covered=sorted(set(genes)&set(common))
(P/'stage2_common_direct_symbols.txt').write_text('\n'.join(common)+'\n');(P/'stage2_E2F_direct_common.txt').write_text('\n'.join(covered)+'\n')
# expression-similarity QC only, per-sample gene ranks on fixed shared background
mats={}
for name,m in [('TCGA',tc),('GSE31210',bg),('GSE50081',ag)]:
 x=m.loc[common].rank(axis=0).to_numpy(dtype=float);x-=x.mean(axis=0);x/=np.sqrt((x*x).sum(axis=0));mats[name]=(x,list(m.columns))
pairs=[]
for n1,n2 in [('TCGA','GSE31210'),('TCGA','GSE50081'),('GSE31210','GSE50081')]:
 x,ids=mats[n1];y,jds=mats[n2];r=x.T@y;i,j=np.unravel_index(np.argmax(r),r.shape)
 pairs.append({'cohort1':n1,'cohort2':n2,'max_rank_correlation':float(r[i,j]),'sample1':ids[i],'sample2':jds[j],'pairs_ge_0_995':int((r>=.995).sum())})
# exact expression vectors duplicate check within 50081
hashes=[hashlib.sha256(a[s].to_numpy(dtype='float64').tobytes()).hexdigest() for s in a]
summary={'GSE50081':{'samples':a.shape[1],'probe_rows':a.shape[0],'deaths':int((cl.status=='dead').sum()),'sources':{k:int(v) for k,v in pd.Series(sources).value_counts().items()},'cross_source_compared_samples':len(crosscheck),'maximum_cross_source_absolute_difference':max(crosscheck) if crosscheck else None,'within_matrix_identical_vectors':len(hashes)-len(set(hashes))},'common_genes':len(common),'E2F_common_direct_symbols':len(covered),'E2F_total':len(genes),'immune_common':[g for g in ['GZMA','PRF1'] if g in common],'expression_similarity_screen':pairs,'warning':'0.995 is a QC flag, not a validated patient identity threshold; absence of flags does not prove independent patients. Unresolved old symbols excluded consistently, not forced to map. No scores or survival models fitted.'}
(O/'阶段2补齐_表达与重叠筛查.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print(json.dumps(summary,ensure_ascii=False,indent=2))
