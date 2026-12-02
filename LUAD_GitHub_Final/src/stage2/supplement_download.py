import requests,concurrent.futures,json,time,hashlib
from pathlib import Path
P=Path('work/luad_study/data')
jobs=[('GSE50081_series_matrix.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50081/matrix/GSE50081_series_matrix.txt.gz'),('GSE72094_series_matrix.txt.gz','https://ftp.ncbi.nlm.nih.gov/geo/series/GSE72nnn/GSE72094/matrix/GSE72094_series_matrix.txt.gz'),('GPL15048_full.txt','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL15048&targ=self&form=text&view=full')]
def f(job):
 name,url=job;target=P/name;last='';start=time.time()
 for attempt in range(3):
  try:
   r=requests.get(url,timeout=(12,25),stream=True);r.raise_for_status()
   with open(str(target)+'.part','wb') as out:
    for b in r.iter_content(1024*512):
     out.write(b)
     if time.time()-start>160:raise TimeoutError('total 160s budget')
   Path(str(target)+'.part').replace(target)
   return {'file':name,'url':url,'bytes':target.stat().st_size,'sha256':hashlib.sha256(target.read_bytes()).hexdigest(),'status':'ok'}
  except Exception as e:
   last=str(e)
   if time.time()-start>160:break
 return {'file':name,'status':'failed','message':last}
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 for r in ex.map(f,jobs):
  print(json.dumps(r),flush=True)
  with open('work/luad_study/logs/stage2_supplement_downloads.jsonl','a') as out:out.write(json.dumps(r)+'\n')
