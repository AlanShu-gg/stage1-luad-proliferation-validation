from pathlib import Path
import pandas as pd,numpy as np,gzip,json,re,html,hashlib
P=Path('work/luad_study/data');W=Path('work/luad_study/stage5b');O=Path('outputs/肺腺癌研究/阶段5补强_基准与新增验证');F=Path('outputs/肺腺癌研究/阶段3_冻结方案')
bg=(F/'共同基因背景_16320.txt').read_text().splitlines();eg=(F/'增殖标记_183基因.txt').read_text().splitlines()
part=(W/'CCP2011_gene_table.html').read_text();genes=[html.unescape(re.sub('<[^>]*>','',x)).strip() for x in re.findall(r'<td[^>]*>(.*?)</td>',part,re.S)];genes=[g for g in genes if g];assert len(genes)==31 and len(set(genes))==31
(O/'CCP31_原始基因清单.txt').write_text('\n'.join(genes)+'\n');print('CCP absent direct background',set(genes)-set(bg),flush=True)
# Annotation and expression only; no model fitting or outcome associations.
def annotation(path):
 mp={}
 with path.open() as f:
  for l in f:
   if l.startswith('!platform_table_begin'):break
  h=next(f).strip().split('\t');print(path.name,'columns',h[:20],flush=True)
  sym=next((x for x in ['Gene Symbol','Gene symbol','GENE_SYMBOL','GeneSymbol'] if x in h),None)
  if not sym:raise ValueError('no symbol column')
  ix=h.index(sym)
  for l in f:
   if l.startswith('!platform_table_end'):break
   x=l.rstrip('\r\n').split('\t')
   if len(x)>ix and x[ix] and x[ix]!='---' and '///' not in x[ix]:mp[x[0]]=x[ix]
 return mp
mp570=annotation(P/'GPL570_full.txt');mp150=annotation(P/'GPL15048_full.txt')
# GSE37745 full GEO sample tables downloaded from the original GEO SOFT endpoint.
c=pd.DataFrame(json.loads((W/'GSE37745_clinical.json').read_text()));c['patient_id']=c.title.str.extract(r'Patient (\d+)')[0];c['os_time']=pd.to_numeric(c['days to determined death status'],errors='coerce');c['os_event']=c.dead.map({'yes':1,'no':0});c['age']=pd.to_numeric(c.age,errors='coerce');c['male']=c.gender.map({'male':1,'female':0});c['stage_IB']=c['tumor stage'].map({'1a':0,'1b':1})
q=c[(c.histology=='adeno')&c.stage_IB.notna()&c.os_time.gt(0)&c.os_event.notna()&c.age.notna()&c.male.notna()].copy();assert q.patient_id.notna().all() and q.patient_id.is_unique
q.to_csv(O/'GSE37745_纳入临床.tsv',sep='\t',index=False);ids=set(q['sample']);tables={};sid=None;inside=False
with (W/'GSE37745_meta.txt').open() as f:
 for l in f:
  if l.startswith('^SAMPLE'):sid=l.strip().split(' = ')[1]
  elif l.startswith('!Sample_data_processing') and sid in ids:print(sid,l.strip(),flush=True) if sid==q.iloc[0]['sample'] else None
  elif l.startswith('!sample_table_begin'):
   h=next(f).strip().split('\t');inside=True
   if sid in ids:tables[sid]={}
  elif l.startswith('!sample_table_end'):inside=False
  elif inside and sid in ids:
   x=l.rstrip().split('\t');tables[sid][x[0]]=float(x[1])
x=pd.DataFrame(tables);assert x.shape==(54675,len(q)) and x.notna().all().all();x.to_pickle(W/'GSE37745_probe.pkl')
for name,z,mp in [('GSE37745',x,mp570)]:
 y=z.loc[z.index.isin(mp)];y=y.groupby(y.index.map(mp)).median();y.to_pickle(W/f'{name}_gene_median.pkl');print(name,'n',len(q),'events',q.os_event.sum(),'range',z.min().min(),z.max().max(),'missing_bg',len(set(bg)-set(y.index)),flush=True)
# New custom-platform matrix, metadata already obtained in stage2.
c=pd.read_csv(P/'GSE72094_stage2_eligible_clinical.tsv',sep='\t');c['os_time']=pd.to_numeric(c.survival_time_in_days,errors='coerce');c['os_event']=c.vital_status.map({'Dead':1,'Alive':0});c['age']=pd.to_numeric(c.age_at_diagnosis,errors='coerce');c['male']=c.gender.map({'M':1,'F':0});c['stage_IB']=c.Stage.map({'1A':0,'1B':1});q=c[c.stage_IB.notna()&c.os_time.gt(0)&c.os_event.notna()&c.age.notna()&c.male.notna()].copy();assert q.patient_id.is_unique
q.to_csv(O/'GSE72094_纳入临床.tsv',sep='\t',index=False)
with gzip.open(P/'GSE72094_series_matrix.txt.gz','rt') as f:
 for l in f:
  if l.startswith('!series_matrix_table_begin'):break
 x=pd.read_csv(f,sep='\t',index_col=0,comment='!')
x.index=x.index.astype(str);x=x.loc[:,q['sample']];assert x.notna().all().all();x.to_pickle(W/'GSE72094_probe.pkl');y=x.loc[x.index.isin(mp150)];y=y.groupby(y.index.map(mp150)).median();y.to_pickle(W/'GSE72094_gene_median.pkl')
miss=sorted(set(bg)-set(y.index));(O/'GSE72094_冻结背景缺失.txt').write_text('\n'.join(miss)+'\n');print('GSE72094 n',len(q),'events',q.os_event.sum(),'range',x.min().min(),x.max().max(),'genes',len(y),'missingbackground',len(miss),'missingE2F',set(eg)-set(y.index),'missingCYT',set(['GZMA','PRF1'])-set(y.index),flush=True)
