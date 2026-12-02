import requests,concurrent.futures,time,json
from pathlib import Path
P=Path('work/luad_study/data')
def f(acc):
 url=f'https://ftp.ncbi.nlm.nih.gov/geo/series/{acc[:-3]}nnn/{acc}/matrix/{acc}_series_matrix.txt.gz'
 t=time.time();target=P/(acc+'_series_matrix.txt.gz')
 try:
  r=requests.get(url,timeout=(12,20),stream=True);r.raise_for_status()
  with open(str(target)+'.part','wb') as w:
   for b in r.iter_content(262144):
    w.write(b)
    if time.time()-t>100:raise TimeoutError('100s limit')
  Path(str(target)+'.part').replace(target);return [acc,'ok',target.stat().st_size]
 except Exception as e:return [acc,'failed',str(e)]
with concurrent.futures.ThreadPoolExecutor(max_workers=3) as ex:
 for r in ex.map(f,['GSE50081','GSE31210','GSE72094']):print(json.dumps(r),flush=True)
