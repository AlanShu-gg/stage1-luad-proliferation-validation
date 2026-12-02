# Cross-cohort validation of proliferation scores in stage I lung adenocarcinoma

This repository provides the code and compact public-data inputs for a study of 830 patients with native stage IA/IB lung adenocarcinoma and 208 deaths. It evaluates fixed E2F and cytotoxic rank scores beyond age, sex and substage; benchmarks established cell-cycle progression scores; and evaluates transportability using five-source internal–external cross-validation (IECV).

## Repository layout

- `src/`: readable scientific source code for preprocessing, fixed-model analysis, sensitivity analyses, benchmarking, IECV and plotting. No generated figures or historical manuscript drafts are stored here.
- `data/scores_original.tsv` and `scores_bridge.tsv`: directly inspectable patient-level model inputs. Age is expressed per decade; event 1 denotes a recorded death and event 0 censoring. `os_time` retains source-specific follow-up units and origins. Gene scores are fixed rank implementations; consult the archived definitions for the 16,320- and 16,065-gene backgrounds.
- `data/analysis_inputs.zip`: compact clinical/eligibility, gene-definition, purity and annotation inputs.
- `data/reference_results.zip`: frozen plans and original numerical results used by analyses and plotting. Identical files are stored once; `paths.json` maps every historical logical path to a SHA-256 object. This is a data distribution format, not a source-code archive.
- `data/external_inputs.json`: exact original checksums, public download URLs and cache reconstruction recipes for omitted large inputs.
- `run.py`: portable workspace initializer and analysis launcher.
- `validate_core.py`: executable point-estimate verification of primary and benchmark models.
- `download_data.py`: optional retrieval of public expression inputs; never downloads controlled-access sequencing reads.
- `docs/`: complete original-file audit, code dependencies, source-processing instructions and verification scope.
- `validation/`: results of packaging-time checks. These checks are distinct from the original research results.

The release file count and the number of logical files reconstructed from the data archives are reported separately. Archives preserve source-required paths and remove byte-level duplicates; they do not imply a complete new raw-data replication.

## Environment

Use Python 3.12; the historical record used Python 3.12.14. The following commands configure a new environment (Windows uses `.venv\Scripts\activate`):

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python run.py prepare
python verify_package.py
```

Exact recorded versions are in `requirements.txt` and `environment_snapshot.json`. `requests` is used only by historical download helpers and was not pinned in the original environment. Some helpers call `curl`. Installation on a completely fresh computer has not been tested in this packaging session.

`prepare` reconstructs an ignored `.runtime/` workspace, keeping the published data archives unchanged. All source scripts run with that workspace as their working directory, so no user-specific absolute paths are required. Re-running analyses may overwrite generated files inside `.runtime/`; source archives and original study folders are never overwritten. Remove `.runtime/` to start again from the archived inputs and results.

## Fast verification of the main findings

```bash
python run.py core
python run.py iecv-point
```

`core` refits the three original fixed Cox models from supplied score/clinical tables, checks their coefficients against the archived values, reproduces the original two-external-cohort C values, and verifies all fixed benchmark coefficients on both score backgrounds. It does not recompute expression ranks or confidence intervals.

Expected two-source pair-weighted C: clinical 0.549711, clinical plus E2F 0.644489, and clinical plus E2F plus cytotoxic markers 0.623902. `iecv-point` runs the original source-stratified point-estimate fitting procedure, training-only standardization, held-out predictions and same-target comparator checks; it stops immediately before the bootstrap section. Expected five-source C is 0.525577 for clinical variables and 0.576478 after E2F is added.

Outputs from `core` go to `results/core`; original-script outputs go to `.runtime/outputs/`. Read the archived supplement tables for the original confidence intervals. Point-only checks do not revalidate interval coverage.

## Full statistical reruns from frozen score tables

```bash
python run.py iecv-full
python run.py script stage5b/analyze_benchmark.py
python run.py script stage6/benchmark_internal.py
python run.py script stage6/ph_diagnostics.py
python run.py script stage6/transport.py
python run.py script stage6b/joint_uncertainty.py
python run.py script stage6b/substage.py
python run.py script stage6b/recurrence.py
```

These are the original scientific scripts, not rewritten statistical procedures. The IECV script repeats 200 full patient bootstraps with the original seed, fitting and pair-weighting rules. Other bootstrap counts and seeds remain in their respective scripts. Runtime can be substantial. Optional smoking, raw-expression and source-endpoint checks may require inputs described below. `docs/CODE_DEPENDENCIES.tsv` lists each retained script and its file dependencies. The frozen historical analysis plan is preserved as evidence; do not regenerate it and describe it as the original plan.

## Expression preprocessing and optional supplementary analyses

Large public matrices, full platform tables and expression pickle caches are deliberately externalized. They are unnecessary for reproducing the core model point estimates from supplied scores. Rebuilding scores from expression is a separate, optional reproducibility layer:

```bash
python download_data.py list
python download_data.py bulk
python run.py script stage2/supplement_qc.py
python run.py script stage4/analyze.py
python run.py script stage5b/prepare.py
python run.py script stage5b/build_scores.py
python run.py script stage5b/analyze_benchmark.py
```

The bulk download includes GPL570/GPL15048, original TCGA/GEO expression sources and eligible GSE50081 public sample tables. GSE50081 processing must precede stage4. Source-provided normalization, median/mean probe summarization, fixed backgrounds and eligible sample filters are retained. The frozen configuration checks raw-file hashes; if a repository has revised a file, the downloader stops on a checksum mismatch rather than claiming an identical input. Some regenerated pickle byte hashes may depend on Python/pandas serialization versions. Such failures require investigation, not changing the archived hash to force a pass.

After expression processing creates the five gene-level caches, run `stage8/bulk.py` followed by `stage8/extra_bulk.py`. These regenerate ranking resampling, nonoverlap and purity/time-dependence analyses. `extra_bulk.py` reuses definitions from `bulk.py`; keep them together. The time-unit update performed by `extra_bulk.py` is part of the final sequence.

For the single-cell component:

```bash
python download_data.py single-cell
python run.py script stage8/single_cell.py
```

The annotation and donor/sample workbook are included. The public quantified UMI matrix is downloaded from GSE131907. Although the public filename says `raw_UMI`, it is a processed count matrix; it is not the controlled-access sequencing reads. Single-cell localization is descriptive and includes source donors beyond stage I.

See `docs/DATA_SOURCES.md` for source links, processing details and restrictions. Full raw-expression reconstruction and the complete single-cell count pass were not repeated during packaging.

## Figures

```bash
python run.py figures
```

This regenerates six main and four supplementary figures from the original numerical outputs, using the retained original plotting scripts. It does not rerun the statistical models. Figures are written under `results/figures`, which is ignored by Git. The four extension plots retain their source filenames; the mapping to main Figures 5–6 and Supplementary Figures S3–S4 is given in `docs/REPRODUCIBILITY.md`. No duplicate PNG/TIFF/SVG output sets are committed.

## Interpretation and public use

The project evaluates prognostic ranking, not validated treatment selection or absolute-risk calibration. Original and exploratory contrasts remain distinguished in the archived definitions. Clinical fields are deidentified public study records; original study/sample identifiers are retained for provenance. Source data retain their original repository terms and citations. No additional reuse rights to third-party material are asserted here. Authorship, code licensing and manuscript-specific declarations should be finalized by the authors before public release.

The repository is a local release candidate. No upload is performed by any script in this package.
