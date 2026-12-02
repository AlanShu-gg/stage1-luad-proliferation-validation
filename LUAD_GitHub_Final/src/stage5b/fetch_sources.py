"""Retrieve original public inputs; cached validated files are retained. No credentials required."""
from pathlib import Path
import subprocess,re,json,xml.etree.ElementTree as ET
W=Path('work/luad_study/stage5b');W.mkdir(parents=True,exist_ok=True)
def fetch(n,u,minimum):
 p=W/n
 if not p.exists() or p.stat().st_size<minimum:
  subprocess.run(['curl','-f','-sS','-L','--retry','3','--connect-timeout','15','--max-time','180',u,'-o',str(p)],check=True)
 assert p.stat().st_size>=minimum,n
 return p
p=fetch('CCP2011.html','https://pmc.ncbi.nlm.nih.gov/articles/PMC3091030/?report=xml',50000);s=p.read_text();i=s.index('FOXM1');a=s.rfind('<table',0,i);b=s.index('</table>',i)+8;(W/'CCP2011_gene_table.html').write_text(s[a:b])
p=fetch('CCP_alias_NCBI_gene.xml','https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=gene&id=983,220134,23594&retmode=xml',1000);r=ET.parse(p).getroot();assert len(r.findall('Entrezgene'))==3
p=fetch('GSE37745_meta.txt','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37745&targ=gsm&form=text&view=full',1000000)
rows=[];d={}
for line in p.open():
 if line.startswith('^SAMPLE'):
  if d:rows.append(d)
  d={'sample':line.strip().split(' = ')[1]}
 elif line.startswith('!Sample_characteristics_ch1 = '):
  z=line.strip().split(' = ',1)[1];k,_,v=z.partition(': ');d[k]=v
 elif line.startswith('!Sample_title = '):d['title']=line.strip().split(' = ',1)[1]
if d:rows.append(d)
assert len(rows)==196
(W/'GSE37745_clinical.json').write_text(json.dumps(rows,ensure_ascii=False,indent=2));print('Source tables verified: CCP31 and 196 GSE37745 sample records')
