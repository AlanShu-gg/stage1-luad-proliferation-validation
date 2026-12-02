[Uploading README.md…]()
# Stage I LUAD Proliferation Score Validation

Code and public-data analysis resources for **cross-cohort validation and benchmarking of proliferation scores in stage I lung adenocarcinoma (LUAD)**.

The study evaluates whether fixed transcriptomic proliferation and cytotoxic marker scores provide prognostic information beyond age, sex and anatomical substage. It includes **830 patients and 208 deaths across five cohorts**, combining fixed-model external validation, established-score benchmarking and internal–external cross-validation (IECV).

## Study overview

- **Population:** lung adenocarcinoma with source-recorded stage IA or IB.
- **Bulk cohorts:** TCGA-LUAD, GSE31210, GSE50081, GSE37745 and GSE72094.
- **Proliferation:** a fixed 183-gene E2F rank implementation.
- **Cytotoxic markers:** a GZMA–PRF1 rank score.
- **Benchmarks:** research implementations of cell cycle progression scores.
- **Validation:** original TCGA-developed models evaluated in external cohorts, followed by exploratory five-source IECV.
- **Supporting analyses:** sensitivity and substage analyses, recorded-recurrence assessment, patient-ranking stability, shared-gene removal, purity adjustment, time-varying associations and descriptive single-cell localization using GSE131907.

Proliferation improved risk ranking beyond clinical variables in the original external evaluation and five-source IECV. Benchmarking and overlap analyses characterize the shared prognostic information across proliferation scores. The tested cytotoxic score did not provide consistent additional discrimination.

## Project files

The executable project is located in [`LUAD_GitHub_Final/`](./LUAD_GitHub_Final/).

```text
LUAD_GitHub_Final/
├── README.md                 Detailed analysis and reproduction guide
├── requirements.txt          Recorded Python dependencies
├── environment_snapshot.json Historical environment record
├── run.py                    Portable analysis and plotting launcher
├── validate_core.py          Primary and benchmark model checks
├── download_data.py          Optional public-data retrieval
├── verify_package.py         File and archive integrity checks
├── src/                      Preprocessing, statistical and plotting code
├── data/                     Compact model inputs and reference-data archives
├── docs/                     Data sources, dependency maps and file audit
└── validation/               Recorded reproduction checks
```

The two data archives retain necessary analysis inputs and numerical reference results, with identical content stored once. Large public expression matrices are retrieved separately using the source links and checksums provided in the project. Source code remains directly readable under `src/`.

## Quick start

Use **Python 3.12**. Run the following commands from a terminal:

```bash
git clone https://github.com/AlanShu-gg/stage1-luad-proliferation-validation.git
cd stage1-luad-proliferation-validation/LUAD_GitHub_Final

python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt

python run.py prepare
python verify_package.py
python run.py core
python run.py iecv-point
```

On Windows, activate the environment using `.venv\Scripts\activate` instead of the `source` command.

The launcher reconstructs an isolated `.runtime/` workspace, preserving the distributed archives. Core verification outputs are written to `results/core/`; original scientific scripts write to `.runtime/outputs/`.

## Reproduce figures

From `LUAD_GitHub_Final/`:

```bash
python run.py figures
```

This generates the **six main and four supplementary figures** from the archived numerical results. Outputs are saved under `results/figures/`.

## Full analyses and public inputs

The complete instructions are in the [project README](./LUAD_GitHub_Final/README.md), including preprocessing order, optional raw-expression reconstruction, benchmark reruns and the single-cell workflow.

```bash
# Original 200-replicate IECV procedure; substantially slower than point checks
python run.py iecv-full

# List external public inputs and reconstruction recipes
python download_data.py list

# Optional public bulk-expression inputs
python download_data.py bulk

# Optional public quantified single-cell UMI matrix
python download_data.py single-cell
```

Run these commands inside `LUAD_GitHub_Final/`. Follow the project README before running expression-dependent scripts; downloading inputs alone does not complete preprocessing.

See [data sources and processing](./LUAD_GitHub_Final/docs/DATA_SOURCES.md) and [reproducibility scope](./LUAD_GitHub_Final/docs/REPRODUCIBILITY.md). GSE131907 sequencing reads are controlled-access; this repository uses the publicly released quantified count matrix and annotations, not controlled-access reads.

## Verification

The release includes successful checks of original fixed-model coefficients, benchmark coefficients, original external C estimates, **63 IECV point estimates**, and generation of all ten study figures. The full bootstrap intervals, source-to-score reconstruction and complete single-cell count pass were not all repeated during repository preparation. Their original procedures and archived results are retained. A clean installation on another machine was not tested in that session.

The analysis concerns prognostic ranking. It does not establish a clinically deployed risk calculator or treatment-selection rule. Historical stage labels and survival time origins retain their source definitions.

## Data use and citation

Study/sample identifiers are retained from deidentified public releases for traceability. Reuse must follow the original repositories’ terms and cite the source studies. No additional rights to third-party material are granted by this repository.

When publication details are available, cite the associated manuscript together with the original data sources. No publication DOI or archive DOI is assigned in this README.
