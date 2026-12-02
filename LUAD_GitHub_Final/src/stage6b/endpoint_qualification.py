from pathlib import Path
import pandas as pd,numpy as np,json
O=Path('outputs/肺腺癌研究/阶段6补充_分期内验证与复发筛查');W=Path('work/luad_study/stage6b');P=Path('work/luad_study/data')
rows=[];d={}
for line in (W/'GSE8894_samples_brief.txt').open():
 if line.startswith('^SAMPLE'):
  if d:rows.append(d)
  d={'sample':line.strip().split(' = ',1)[1]}
 elif line.startswith('!Sample_characteristics_ch1 = '):
  z=line.strip().split(' = ',1)[1];k,_,v=z.partition(': ');d[k]=v
if d:rows.append(d)
g=pd.DataFrame(rows);g.to_csv(O/'GSE8894_原始元数据审查.tsv',sep='\t',index=False);st=[c for c in g if 'stage' in c.lower()];a={'GSE8894':{'sample_n':len(g),'adenocarcinoma_n':int(g['cell type'].eq('Adenocarcinoma').sum()),'stage_fields':st,'fields':list(g.columns),'decision':'No direct stage information in original GEO sample metadata. Do not infer stage I or download expression for stage-I validation. RFS label not automatically a recurrence-specific endpoint.'}}
c=pd.read_csv(P/'GSE50081_stage2_eligible_clinical.tsv',sep='\t');c['rflag']=c.recurrence.map({'Y':1,'N':0});c['rtime']=pd.to_numeric(c['disease-free survival time'],errors='coerce');c['ostime']=pd.to_numeric(c['survival time'],errors='coerce');c['dead']=c.status.eq('dead').astype(int);c['rounding_interval_match']=c.rtime.sub(c.ostime).abs().le(.00550001);c['recurrence_after_os_beyond_rounding']=c.rtime.gt(c.ostime+.00550001);valid=c.rflag.notna()&c.rtime.gt(0);v=c[valid].copy();n=v[v.rflag==0];c.to_csv(O/'GSE50081_复发字段逐例核查.tsv',sep='\t',index=False)
# Original fields have 3 decimal digits for disease-free time vs 2 for OS; check overlapping rounding intervals: 0.005 (OS) + 0.0005 (disease-free time). No second rounding of stored values.
bad=v[v.recurrence_after_os_beyond_rounding];nomatch=n[~n.rounding_interval_match];assert not len(bad) and not len(nomatch),(bad['sample'].tolist(),nomatch['sample'].tolist());assert v['sample'].is_unique
v['recurrence_event']=v.rflag.astype(int);v['competing_death']=(v.rflag.eq(0)&v.dead.eq(1)).astype(int);v['analysis_time']=v.rtime;v.to_csv(O/'GSE50081_记录复发_合格清单.tsv',sep='\t',index=False)
a['GSE50081']={'original_stageI_n':len(c),'included_n':len(v),'recorded_recurrences':int(v.recurrence_event.sum()),'nonrecurrence_deaths':int(v.competing_death.sum()),'unknown_recurrence_excluded':int(c.rflag.isna().sum()),'unknown_ids':c.loc[c.rflag.isna(),'sample'].tolist(),'known_nonrecurrence_time_matches_rounded_OS':int(n.rounding_interval_match.sum()),'time_conflicts_beyond_rounding':len(bad),'time_unit':'native source unit unconfirmed; within-cohort ordering only','rule':'Original Y/N recurrence flag and original disease-free survival time; unknown U excluded. Original three-decimal time retained. Nonrecurrence deaths leave risk set as competing events, censored for cause-specific Cox and descriptive Harrell C. Do not call this original DFS composite or recurrence probability validation. No pooling of absolute time or probabilities with GSE31210.','qualified_scope':'Conditional research analysis of recorded recurrence risk ordering using frozen OS predictions. Independent source from GSE31210, but patients already used in OS validation; no new overall patients and not a locked recurrence-specific prediction model. Original clinical adjudication and full recurrence definitions not recovered; endpoint semantics limit strength.'}
(O/'复发候选资格与分析规则_拟合前.json').write_text(json.dumps(a,ensure_ascii=False,indent=2));print(json.dumps(a,ensure_ascii=False,indent=2))
