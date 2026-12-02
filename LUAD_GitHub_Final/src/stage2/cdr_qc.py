import pandas as pd,json,hashlib,gzip,csv
from pathlib import Path
P=Path('work/luad_study/data');O=Path('outputs/肺腺癌研究')
c=pd.read_excel(P/'TCGA-CDR-SupplementalTableS1.xlsx',sheet_name='TCGA-CDR');c=c[c['type']=='LUAD'].copy()
with gzip.open(P/'TCGA_LUAD_HiSeqV2.gz','rt') as f: cols=next(f).strip().split('\t')[1:]
# primary tumour sample suffix 01; subject keyed at first 12 chars
ids={s[:12]:s for s in cols if s[13:15]=='01'}
c=c[c.bcr_patient_barcode.isin(ids)];c=c[c.ajcc_pathologic_tumor_stage.isin(['Stage I','Stage IA','Stage IB'])].copy()
base=len(c);c=c[c.OS.isin([0,1]) & (pd.to_numeric(c['OS.time'],errors='coerce')>0)];c['expression_sample']=c.bcr_patient_barcode.map(ids)
c.to_csv(P/'TCGA_CDR_stageI_eligible.tsv',sep='\t',index=False)
summary={'tcga_cdr':{'stageI_matched_before_time_filter':base,'valid_n':len(c),'deaths':int(c.OS.sum()),'stage_counts':c.ajcc_pathologic_tumor_stage.value_counts().to_dict(),'missing_age':int(c.age_at_initial_pathologic_diagnosis.isna().sum()),'margin_counts':c.margin_status.fillna('NA').value_counts().to_dict(),'residual_counts':c.residual_tumor.fillna('NA').value_counts().to_dict(),'time_origin':'diagnosis, not surgery','md5':hashlib.md5((P/'TCGA-CDR-SupplementalTableS1.xlsx').read_bytes()).hexdigest()}}
# read full matrix to verify gzip integrity, row widths, duplicate probes, and eligible columns (no score calculation)
elig=pd.read_csv(P/'GSE31210_stage2_eligible_clinical.tsv',sep='\t')['sample'].tolist()
probes=set();row_count=0;bad=0;header=None
with gzip.open(P/'GSE31210_series_matrix.txt.gz','rt') as f:
 for line in f:
  if line.startswith('!series_matrix_table_begin'):
   header=next(csv.reader([next(f)],delimiter='\t'));break
 for line in f:
  if line.startswith('!series_matrix_table_end'):break
  parts=line.rstrip('\n').split('\t');row_count+=1;bad+=len(parts)!=len(header);probes.add(parts[0].strip('"'))
 for _ in f:pass
summary['gse31210_matrix']={'columns':len(header)-1,'probe_rows':row_count,'unique_probes':len(probes),'bad_width_rows':bad,'eligible_clinical_matched':len(set(elig)&set(header)),'gzip_integrity':'full read passed','sha256':hashlib.sha256((P/'GSE31210_series_matrix.txt.gz').read_bytes()).hexdigest()}
(O/'阶段2_CDR与表达匹配核查.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2));print(json.dumps(summary,ensure_ascii=False,indent=2))
