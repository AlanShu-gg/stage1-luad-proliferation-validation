import csv,requests,concurrent.futures,json
from pathlib import Path
P=Path('work/luad_study/data/ncbi_GSE50081');P.mkdir(exist_ok=True)
E=Path('work/luad_study/data/ebi_GSE50081')
ids=[r['sample'] for r in csv.DictReader(open('work/luad_study/data/GSE50081_stage2_eligible_clinical.tsv'),delimiter='\t') if not (E/(r['sample']+'_sample_table.txt')).exists()]
def get(s):
 t=P/(s+'.txt')
 try:
  r=requests.get(f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={s}&targ=self&form=text&view=data',timeout=(10,25));r.raise_for_status()
  if '!sample_table_end' not in r.text or '!sample_table_begin' not in r.text:raise ValueError('incomplete table')
  t.write_text(r.text);return s,'ok'
 except Exception as e:return s,str(e)
a=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for i,r in enumerate(ex.map(get,ids)):
  a.append(r)
  if (i+1)%10==0:print('NCBI',i+1,'of',len(ids),flush=True)
Path('work/luad_study/logs/ncbi_samples.json').write_text(json.dumps(a));print('NCBI successes',sum(x[1]=='ok' for x in a),flush=True)
