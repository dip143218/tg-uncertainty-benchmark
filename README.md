# Tg Uncertainty Benchmark

This repository contains code, compact results, selected figures, sample inputs, and a manuscript draft for a benchmark of glass-transition temperature (Tg) estimation and uncertainty methods.

## Repository contents

- `rq1_synthetic/`: synthetic benchmark scripts and compact summary/sample CSV files.
- `md_lammps/`: LAMMPS inputs, Python helpers, a reference structure, and a small sample CSV. Full simulation output is excluded.
- `option_b/`: frozen Option B design, campaign/analysis scripts, Windows command files, and selected returned summaries.
- `ml_conformal/`: ML notebooks, compact results and the returned Option B summary/prediction files. Large frozen models and `conformal_state.npz` are excluded.
- `manuscript/`: manuscript draft in Markdown and DOCX, audit and inventory notes, number check, and linked main/supplementary figures.

## Manuscript status

The manuscript is a draft. It lists Morsalin Hossain Dip, Department of Materials and Metallurgical Engineering, Chittagong University of Engineering & Technology, and ORCID 0009-0000-5224-0696. Funding, competing-interest and ethics statements, software/environment records, final reference details, and any additional authors still need author review. The study tables (Tables 1–17) are included in the manuscript; separate `tables/T1–T7` CSV files were not present in the source snapshot.

## Data and code availability

The GitHub repository is currently private. The software is licensed under MIT. After the code release is made public through Zenodo, its versioned DOI will be added here. A separate Zenodo dataset deposit is planned for frozen models, conformal state and raw simulation curves/logs; its DOI and reuse license are pending. These large and raw files are intentionally excluded from GitHub. Do not cite the placeholder DOI text as a published record.

## Setup

Python 3.11 is a reasonable starting environment. Install dependencies with:

```bash
python -m pip install -r requirements.txt
```

LAMMPS is an external program and is not installed by `requirements.txt`. Review each script's command-line help and subfolder README before running a simulation or analysis. The Option B `.cmd` files are Windows-specific.

## Reproducibility

RQ1 scripts provide self-tests and run instructions in the original project README, which should be reviewed before interpreting results. This repository preparation only organized and copied available files; the project scripts and simulations were not run as part of this packaging.

## Citation

Citation metadata is in `CITATION.cff`. The Zenodo DOI will be added after the versioned code record is published.

## License

The MIT License in `LICENSE` applies to software source code and scripts. It does not grant reuse rights for manuscript text, figures, datasets, or other research materials. Confirm coauthor and institutional permissions and select a dataset/materials license before public release.
