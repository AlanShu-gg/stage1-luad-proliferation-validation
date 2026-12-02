"""Retrieve optional public expression inputs; verify recorded SHA-256 before use."""
from pathlib import Path
import argparse,json,urllib.request,hashlib,shutil,csv
from run import ROOT,WORK,prepare

def fetch(path,url,expected=None):
 path.parent.mkdir(parents=True,exist_ok=True)
 if path.exists() and (not expected or hashlib.file_digest(path.open('rb'),'sha256').hexdigest()==expected):return
 temp=path.with_suffix(path.suffix+'.download')
 print('Downloading:',url,flush=True)
 with urllib.request.urlopen(url,timeout=120) as response,temp.open('wb') as out:shutil.copyfileobj(response,out,1024*1024)
 actual=hashlib.file_digest(temp.open('rb'),'sha256').hexdigest()
 if expected and actual!=expected:raise RuntimeError('Public source differs from archived version: '+str(path)+'; downloaded file retained as '+temp.name)
 temp.replace(path)
def main():
 parser=argparse.ArgumentParser();parser.add_argument('dataset',choices=['list','bulk','single-cell']);args=parser.parse_args();prepare()
 items=json.loads((ROOT/'data/external_inputs.json').read_text())
 if args.dataset=='list':
  for row in items:print(row['path'],row.get('url') or 'REBUILD: '+row['rebuild'],sep='\t')
  return
 for row in items:
  if not row['url']:continue
  is_sc=row['path'].endswith('sc_counts.gz')
  if (args.dataset=='single-cell')==is_sc:fetch(WORK/row['path'],row['url'],row['sha256'])
 if args.dataset=='bulk':
  cl=WORK/'work/luad_study/data/GSE50081_stage2_eligible_clinical.tsv'
  with cl.open() as f:samples=[r['sample'] for r in csv.DictReader(f,delimiter='\t')]
  for sample in samples:
   url=f'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={sample}&targ=self&form=text&view=full'
   fetch(WORK/'work/luad_study/data/ncbi_GSE50081'/(sample+'.txt'),url)
  print('Run stage2/supplement_qc.py to rebuild the GSE50081 probe matrix, then follow README preprocessing order.')
if __name__=='__main__':main()
