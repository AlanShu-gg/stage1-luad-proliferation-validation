# Public data and source processing

Bulk sources: TCGA-LUAD, TCGA Clinical Data Resource, UCSC Xena and GEO GSE31210, GSE50081, GSE37745 and GSE72094. Expression files are supplied/preprocessed source matrices; they are not uniformly reprocessed from original assay reads. Native IA/IB labels and source-specific survival clocks remain as analyzed. GSE50081 follow-up units remain incompletely established; no harmonized fixed-horizon risk claim is made.

Download URLs, exact original SHA-256 values and cache reconstruction paths are in `data/external_inputs.json`. `download_data.py bulk` obtains source matrices and eligible public GSE50081 sample tables. GSE50081 probe caches are rebuilt by `stage2/supplement_qc.py`; original scoring uses median aggregation of unambiguous probes. TCGA uses supplied log-transformed RSEM data, GSE31210 linear MAS5 is log2-transformed, GSE50081/GSE37745 processed RMA values are retained, and GSE72094 retains source IRON/RNA-quality processing. CCP mean-expression implementations differ from median rank-score aggregation; the original code preserves both.

Single-cell data are public quantified UMI counts, author annotation and the sample-feature workbook from GSE131907: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907 . GEO states that original sequencing reads are controlled-access at EGA. This repository does not contain or download those controlled reads. The filename `raw_UMI_matrix` refers to the public processed count matrix, not FASTQ/BAM data.

Bulk source pages:
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE31210
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE50081
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE37745
- https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE72094
- https://xenabrowser.net/datapages/
- https://gdc.cancer.gov/about-data/publications/pancanatlas

Clinical records and study/sample identifiers derive from deidentified public releases. Source inputs retain their originating repository terms and required citations. Do not infer permission to redistribute controlled sequencing reads or change source provenance. No private clinical records, account credentials or login tokens are included.
