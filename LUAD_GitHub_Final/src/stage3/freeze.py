import pandas as pd,json,hashlib,shutil,datetime
from pathlib import Path
P=Path('work/luad_study/data');O=Path('outputs/肺腺癌研究/阶段3_冻结方案');O.mkdir(exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
c=pd.read_csv(P/'TCGA_CDR_stageI_eligible.tsv',sep='\t');c=c[c.ajcc_pathologic_tumor_stage.isin(['Stage IA','Stage IB']) & c.age_at_initial_pathologic_diagnosis.notna() & c.gender.isin(['MALE','FEMALE'])].copy()
r=pd.DataFrame({'cohort':'TCGA-LUAD','sample':c.expression_sample,'patient':c.bcr_patient_barcode,'age':c.age_at_initial_pathologic_diagnosis,'male':(c.gender=='MALE').astype(int),'stage_IB':(c.ajcc_pathologic_tumor_stage=='Stage IB').astype(int),'os_event':c.OS.astype(int),'os_time':c['OS.time'],'time_unit':'days','origin':'diagnosis'})
tables=[r]
for a in ['GSE31210','GSE50081']:
 x=pd.read_csv(P/(a+'_stage2_eligible_clinical.tsv'),sep='\t')
 if a=='GSE31210':age='age (years)';sex='gender';st='pathological stage';event='death';t='days before death/censor'
 else:age='age';sex='Sex';st='Stage';event='status';t='survival time'
 z=pd.DataFrame({'cohort':a,'sample':x['sample'],'patient':x['sample'],'age':pd.to_numeric(x[age]),'male':x[sex].str.lower().isin(['male','m']).astype(int),'stage_IB':x[st].isin(['IB','1B']).astype(int),'os_event':(x[event]=='dead').astype(int),'os_time':pd.to_numeric(x[t]),'time_unit':'days' if a=='GSE31210' else 'native_unconfirmed','origin':'source_recorded_not_harmonized'})
 assert z[['age','male','stage_IB','os_event','os_time']].notna().all().all()
 assert z.os_time.gt(0).all() and not z['sample'].duplicated().any();tables.append(z)
allr=pd.concat(tables,ignore_index=True);allr.to_csv(O/'主分析纳入清单.tsv',sep='\t',index=False)
for source,name in [('stage2_common_direct_symbols.txt','共同基因背景_16320.txt'),('stage2_E2F_direct_common.txt','增殖标记_183基因.txt')]:shutil.copyfile(P/source,O/name)
(O/'免疫标记_2基因.txt').write_text('GZMA\nPRF1\n')
config={'version':'1.0','status':'frozen_before_scoring_or_fitting','date_local':'2026-11-02','timezone':'Asia/Shanghai','seed':20261102,'study':'stage I LUAD prognosis; original cohort stage definitions','development':'TCGA-LUAD','external':['GSE31210','GSE50081'],'clinical_predictors':['age per 10 years','male','stage IB'],'models':{'M0':['age','male','stage_IB'],'M1':['age','male','stage_IB','E2F183_z'],'M2':['age','male','stage_IB','E2F183_z','CYT2rank_z']},'score_formula':'mean((average_tie_gene_rank-0.5)/16320) within each sample over the fixed marker list; z scaling uses development mean and sample SD only','expression_rule':'GSE31210 log2(max(MAS5,1)); GSE50081 log2 RMA as supplied; TCGA log2 RSEM as supplied; drop ambiguous probes, median of probes per gene; no cross-cohort ComBat','primary_estimand':'external risk ranking increment M2-M1; report both cohorts and within-cohort comparable-pair weighted summary (no cross-cohort pairs)','bootstrap_external':1000,'bootstrap_internal':200,'inference':'paired models on same resampled subjects; external intervals conditional on frozen fitted model','cox':'unpenalized, Efron ties; no variable selection; failure recorded, no opportunistic model substitution','interaction':'secondary M2 plus E2F183_z*CYT2rank_z','timepoint_external_validation':'excluded from phase4; GSE50081 units and external origins not harmonized','missing_primary':'complete clinical cases; no gene-level imputation, nonfinite expression triggers stop and audit','sensitivity':['TCGA stage IA/IB, age median imputation based on training data, same variables','exclude observed <=30 days in cohorts with confirmed day units; not in GSE50081','source-risk sensitivity if adding excluded patients in later separately documented analyses'],'scope':'phase3 only; no scores or models executed'}
config['cohort_counts']={a:{'n':len(x),'events':int(x.os_event.sum())} for a,x in allr.groupby('cohort')}
inputs=[P/'TCGA_LUAD_HiSeqV2.gz',P/'TCGA-CDR-SupplementalTableS1.xlsx',P/'GSE31210_series_matrix.txt.gz',P/'GSE50081_eligible_probe_matrix.pkl',P/'GPL570_full.txt',P/'e2f.json',P/'TCGA_CDR_stageI_eligible.tsv',P/'GSE31210_stage2_eligible_clinical.tsv',P/'GSE50081_stage2_eligible_clinical.tsv']
config['input_sha256']={str(p):sha(p) for p in inputs}
(O/'分析配置_v1.0.json').write_text(json.dumps(config,ensure_ascii=False,indent=2))
print(json.dumps(config['cohort_counts'],ensure_ascii=False));print('Ontario sources in primary',int(c.bcr_patient_barcode.str.split('-').str[1].isin(['75','80']).sum()))
