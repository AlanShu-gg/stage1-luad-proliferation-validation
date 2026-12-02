from pathlib import Path
import json,hashlib
import pandas as pd
P=Path('work/luad_study/data');O=Path('outputs/肺腺癌研究')
e=pd.read_csv(P/'TCGA_LUAD_HiSeqV2.gz',sep='\t',index_col=0)
c=pd.read_csv(P/'TCGA_LUAD_clinicalMatrix.tsv',sep='\t')
print('expression',e.shape,'clinical',c.shape)
print('vital fields',[x for x in c if any(y in x for y in ['vital','gender','stage'])]);print(c[['sampleID','sample_type','pathologic_stage','vital_status']].head().to_string(index=False))
g=json.loads((P/'e2f.json').read_text())['HALLMARK_E2F_TARGETS']['geneSymbols']
# Xena HiSeqV2 uses Hugo gene symbols; verify rather than assume.
print('gene labels',list(e.index[:8]));keys=set(map(str,e.index));present=[x for x in g if x in keys]
qc={'expression_genes':e.shape[0],'expression_samples':e.shape[1],'e2f_total':len(g),'e2f_present':len(present),'e2f_missing':sorted(set(g)-keys),'immune_present':[x for x in ['GZMA','PRF1'] if x in keys], 'matrix_sha256':hashlib.sha256((P/'TCGA_LUAD_HiSeqV2.gz').read_bytes()).hexdigest()}
r=c[c['sampleID'].isin(e.columns)].copy();print('sample types',r['sample_type'].value_counts().to_dict());print('stage',r['pathologic_stage'].value_counts().to_dict())
r=r[(r['sample_type']=='Primary Tumor') & r['pathologic_stage'].isin(['Stage I','Stage IA','Stage IB'])].copy()
print('matched stageI',len(r),'unique',r['_PATIENT'].nunique());print('status',r['vital_status'].value_counts().to_dict())
# Do not silently derive a publication endpoint from incomplete clinicalMatrix.
cols=['sampleID','_PATIENT','pathologic_stage','vital_status','days_to_death','days_to_last_followup','age_at_initial_pathologic_diagnosis','gender']
r[cols].to_csv(P/'TCGA_stageI_clinical_preliminary.tsv',sep='\t',index=False)
qc['matched_primary_stageI_records']=len(r);qc['matched_primary_stageI_patients']=r['_PATIENT'].nunique();qc['vital_status_counts']=r['vital_status'].value_counts().to_dict();qc['status']='coverage QC only; survival endpoint requires curated outcome confirmation; no model fitted'
(O/'TCGA表达覆盖核查.json').write_text(json.dumps(qc,ensure_ascii=False,indent=2));print(json.dumps(qc,ensure_ascii=False,indent=2))
