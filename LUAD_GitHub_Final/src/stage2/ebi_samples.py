import csv,requests,concurrent.futures,json,time
from pathlib import Path
P=Path('work/luad_study/data/ebi_GSE50081');P.mkdir(exist_ok=True)
with open('work/luad_study/data/GSE50081_stage2_eligible_clinical.tsv') as f:ids=[r['sample'] for r in csv.DictReader(f,delimiter='\t')]
def get(s):
 target=P/(s+'_sample_table.txt');url='https://ftp.ebi.ac.uk/biostudies/fire/E-GEOD-/081/E-GEOD-50081/Files/'+target.name
 if target.exists():return s,'cached'
 for attempt in range(2):
  try:
   r=requests.get(url,timeout=(10,25));r.raise_for_status()
   if b'ID_REF' not in r.content[:1000]:raise ValueError('unexpected header')
   target.write_bytes(r.content);return s,'ok'
  except Exception as e:last=str(e)
 return s,last
result=[]
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as ex:
 for i,r in enumerate(ex.map(get,ids)):
  result.append(r)
  if (i+1)%10==0:print('completed',i+1,'of',len(ids),flush=True)
Path('work/luad_study/logs/ebi_samples.json').write_text(json.dumps(result,indent=2));print('downloaded',sum(r[1] in ['ok','cached'] for r in result),'of',len(ids),flush=True)
