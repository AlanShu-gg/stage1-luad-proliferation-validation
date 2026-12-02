"""Verify distributed files, data archives, scientific source syntax and upload limits."""
from pathlib import Path
import csv,hashlib,json,zipfile,ast
ROOT=Path(__file__).resolve().parent

def main():
 manifest=ROOT/'FILE_MANIFEST.tsv'
 if manifest.exists():
  with manifest.open() as f:
   for row in csv.DictReader(f,delimiter='\t'):
    path=ROOT/row['path']
    assert path.is_file() and hashlib.file_digest(path.open('rb'),'sha256').hexdigest()==row['sha256'],row['path']
 archives={}
 for f in (ROOT/'data').glob('*.zip'):
  with zipfile.ZipFile(f) as z:
   assert z.testzip() is None
   mapping=json.loads(z.read('paths.json'))
   for name,item in mapping.items():
    assert not Path(name).is_absolute() and '..' not in Path(name).parts
    payload=z.read('objects/'+item['object'])
    assert len(payload)==item['bytes'] and hashlib.sha256(payload).hexdigest()==item['object'],name
   archives[f.name]={'logical_paths':len(mapping),'unique_objects':len({x['object'] for x in mapping.values()})}
 for f in (ROOT/'src').rglob('*.py'):ast.parse(f.read_text())
 for f in ROOT.glob('*.py'):ast.parse(f.read_text())
 files=[f for f in ROOT.rglob('*') if f.is_file() and not any(x in {'.runtime','results','.venv','__pycache__','.git'} for x in f.relative_to(ROOT).parts)]
 assert len(files)<=80,len(files)
 assert max(f.stat().st_size for f in files)<25_000_000
 print(json.dumps({'release_files':len(files),'release_bytes':sum(f.stat().st_size for f in files),'max_file_bytes':max(f.stat().st_size for f in files),'archives':archives,'integrity':'passed'},indent=2))
if __name__=='__main__':main()
