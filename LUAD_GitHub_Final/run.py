"""Portable entry point; original scientific scripts run in an isolated workspace."""
from pathlib import Path
import argparse,zipfile,json,hashlib,shutil,os,runpy
ROOT=Path(__file__).resolve().parent
WORK=ROOT/'.runtime'
def prepare():
 WORK.mkdir(exist_ok=True)
 for archive in ['analysis_inputs.zip','reference_results.zip']:
  with zipfile.ZipFile(ROOT/'data'/archive) as z:
   paths=json.loads(z.read('paths.json'))
   for name,item in paths.items():
    dest=(WORK/name).resolve()
    if not dest.is_relative_to(WORK):raise ValueError('Unsafe archive path')
    payload=z.read('objects/'+item['object'])
    assert hashlib.sha256(payload).hexdigest()==item['object']
    dest.parent.mkdir(parents=True,exist_ok=True)
    # Keep rerun outputs; only initialize missing paths.
    if not dest.exists():dest.write_bytes(payload)
 shutil.copytree(ROOT/'src',WORK/'work/luad_study',dirs_exist_ok=True)
 return WORK

def main():
 parser=argparse.ArgumentParser();parser.add_argument('command',choices=['prepare','core','iecv-point','iecv-full','script','figures']);parser.add_argument('script',nargs='?');args=parser.parse_args();work=prepare();os.chdir(work)
 if args.command=='prepare':print('Prepared:',work);return
 if args.command=='core':runpy.run_path(str(ROOT/'validate_core.py'),run_name='__main__');return
 if args.command.startswith('iecv-'):
  path=work/'work/luad_study/iecv/analyze.py'
  if args.command=='iecv-full':runpy.run_path(str(path),run_name='__main__')
  else:
   code=path.read_text();boundary='# Full pipeline bootstrap.';assert boundary in code
   exec(compile(code[:code.index(boundary)],str(path),'exec'),{'__name__':'__main__','__file__':str(path)})
  return
 if args.command=='script':
  if not args.script:parser.error('Provide a path relative to src, e.g. stage6/ph_diagnostics.py')
  script=(work/'work/luad_study'/args.script).resolve()
  if not script.is_relative_to(work/'work/luad_study') or not script.is_file():raise ValueError('Unknown script')
  runpy.run_path(str(script),run_name='__main__');return
 # Full figure generation from the supplied, unaltered numerical results.
 import subprocess,sys
 target=ROOT/'results/figures';target.mkdir(parents=True,exist_ok=True)
 subprocess.run([sys.executable,'work/luad_study/manuscript/redraw_figures_color.py','outputs/肺腺癌研究/阶段7_英文稿件与主图表/Supplementary_data',str(target)],check=True)
 subprocess.run([sys.executable,'work/luad_study/stage8/plot_extensions.py'],check=True)
 for f in (work/'outputs/肺腺癌研究/阶段8_四项补充分析').rglob('Figure*'):
  if f.suffix in ['.png','.svg','.tiff','.pdf']:shutil.copy2(f,target/f.name)
 print('Figure outputs:',target)
if __name__=='__main__':main()
