from pathlib import Path
import gzip
import numpy as np
import pandas as pd
from openpyxl.reader.excel import ExcelReader
w=Path('work/luad_study/stage8')
r=Path('outputs/肺腺癌研究')
o=r/'阶段8_四项补充分析'
s=r/'阶段7_英文稿件与主图表/Supplementary_data'
markers=set((s/'E2F183_genes.txt').read_text().split())
a=pd.read_csv(w/'sc_annotation.gz',sep='\t').query("Sample_Origin=='tLung'").set_index('Index')
rdr=ExcelReader(w/'sc_samples.xlsx')
# The source workbook has a malformed custom property unrelated to worksheet values.
rdr.read_custom=lambda:None
rdr.read()
sample=pd.DataFrame(list(rdr.wb.active.values)[3:],columns=list(rdr.wb.active.values)[2])
sample=sample[sample['Tissue origins']=='tLung'].set_index('Samples')
a['donor']=a.Sample.map(sample['Patient id'])
a['stage']=a.Sample.map(sample.Stages)
assert a.donor.notna().all() and a.index.is_unique
a['category']=a.Cell_type
# Separate original malignant calls from other epithelial cells when documented.
ep=a.Cell_type.eq('Epithelial cells')
print(a.loc[ep,'Cell_subtype'].value_counts(),flush=True)
print(sample[['Patient id','Stages']],flush=True)
a.loc[ep & a.Cell_subtype.eq('tS2'),'category']='Epithelial tS2'
a.loc[ep & ~a.Cell_subtype.eq('tS2'),'category']='Other epithelial'
for label in a.loc[ep,'Cell_subtype'].dropna().unique():
    if label.lower() in {'tumor','tumour','malignant','tumor cells','cancer'}:
        a.loc[ep & a.Cell_subtype.eq(label),'category']='Malignant epithelial'
g=a.groupby(['donor','category'],sort=True)
groups=g.size().rename('n_cells').reset_index().query('n_cells>=30').reset_index(drop=True)
lookup={(row.donor,row.category):i for i,row in groups.iterrows()}
a['bucket']=[lookup.get((d,c),-1) for d,c in zip(a.donor,a.category)]
genes=[];matrix=[];detected={}
with gzip.open(w/'sc_counts.gz','rb') as stream:
    header=stream.readline().decode().rstrip().split('\t')[1:]
    assert len(set(header))==len(header)
    mapping=a.bucket.reindex(header).fillna(-1).to_numpy(dtype=int)
    ix=np.flatnonzero(mapping>=0)
    bins=mapping[ix]
    assert len(ix)==groups.n_cells.sum()
    for line in stream:
        name,counts=line.split(b'\t',1)
        gene=name.decode()
        x=np.fromstring(counts,dtype=np.int64,sep='\t')
        assert len(x)==len(header)
        v=x[ix]
        genes.append(gene);matrix.append(np.bincount(bins,weights=v,minlength=len(groups)))
        if gene in {'GZMA','PRF1'}:detected[gene]=np.bincount(bins,weights=(v>0),minlength=len(groups))
        if len(genes)%5000==0:print(len(genes),flush=True)
m=pd.DataFrame(np.array(matrix),index=genes).groupby(level=0).sum()
# Rank on all genes with positive counts in at least one eligible donor-category pseudobulk.
m=m.loc[m.sum(axis=1)>0]
retained=sorted(markers.intersection(m.index))
assert len(retained)>=140 and len(detected)==2
groups['stage']=groups.donor.map(a.drop_duplicates('donor').set_index('donor').stage)
groups['library_umi']=m.sum().to_numpy()
groups['E2F_rank']=(m.rank().loc[retained].mean().to_numpy()-.5)/len(m)
for gene in ['GZMA','PRF1']:
    groups[gene+'_logCPM']=np.log1p(1e6*m.loc[gene].to_numpy()/groups.library_umi)
    groups[gene+'_fraction']=detected[gene]/groups.n_cells
groups.to_csv(o/'single_cell_donor_category.tsv',sep='\t',index=False)
groups.groupby('category').agg(donors=('donor','nunique'),cells=('n_cells','sum'),E2F=('E2F_rank','median'),
    GZMA=('GZMA_logCPM','median'),PRF1=('PRF1_logCPM','median'),
    GZMA_detection=('GZMA_fraction','median'),PRF1_detection=('PRF1_fraction','median')).to_csv(o/'single_cell_summary.tsv',sep='\t')
(o/'single_cell_coverage.txt').write_text(f'Donors: {groups.donor.nunique()}\nCells in retained groups: {groups.n_cells.sum()}\nBackground genes: {len(m)}\nE2F markers: {len(retained)}\n')
pd.Series(retained).to_csv(o/'single_cell_E2F_markers.txt',index=False,header=False)
