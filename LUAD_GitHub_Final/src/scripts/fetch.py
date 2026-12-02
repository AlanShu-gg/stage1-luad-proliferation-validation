import requests,concurrent.futures,time,json,hashlib
from pathlib import Path
P=Path('work/luad_study/data');P.mkdir(exist_ok=True,parents=True)
def fetch(job):
 name,url=job;f=P/name
 if f.exists() and f.stat().st_size>1000:return {'file':name,'status':'cached','bytes':f.stat().st_size}
 t=time.time()
 try:
  r=requests.get(url,timeout=(15,25),stream=True);r.raise_for_status()
  with open(str(f)+'.part','wb') as out:
   for b in r.iter_content(262144):
    out.write(b)
    if time.time()-t>120:raise TimeoutError('bounded download exceeded 120 s; partial preserved')
  Path(str(f)+'.part').replace(f)
  return {'file':name,'url':url,'status':'ok','bytes':f.stat().st_size,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
 except Exception as e:return {'file':name,'url':url,'status':'error','message':str(e)}
jobs=[(a+'_samples.txt',f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={a}&targ=gsm&form=text&view=brief') for a in ['GSE68465','GSE50081','GSE30219']]
jobs += [(a+'_series_matrix.txt.gz',f'https://ftp.ncbi.nlm.nih.gov/geo/series/{a[:-3]}nnn/{a}/matrix/{a}_series_matrix.txt.gz') for a in ['GSE31210','GSE72094']]
jobs += [('e2f.json','https://www.gsea-msigdb.org/gsea/msigdb/human/download_geneset.jsp?geneSetName=HALLMARK_E2F_TARGETS&fileType=json')]
with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
 for res in ex.map(fetch,jobs):
  print(json.dumps(res),flush=True)
  with open('work/luad_study/logs/downloads.jsonl','a') as f:f.write(json.dumps(res)+'\n')
