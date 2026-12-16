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

This public GitHub repository contains the software source, compact results, figures, and manuscript files listed above. The v1.0.0 software release is archived on Zenodo at [10.5281/zenodo.25253335](https://doi.org/10.5281/zenodo.25253335). The MIT License applies to software source code and scripts.

A separate Zenodo dataset deposit is being prepared for the frozen models, conformal state, raw simulation curves, and LAMMPS outputs. That dataset record has not yet been published, so its DOI and reuse license are pending. Large model and raw output files are intentionally excluded from this GitHub repository.

## Setup

Python 3.11 is a reasonable starting environment. Install dependencies with:

```bash
python -m pip install -r requirements.txt
```

LAMMPS is an external program and is not installed by `requirements.txt`. Review each script's command-line help and subfolder README before running a simulation or analysis. The Option B `.cmd` files are Windows-specific.

## Reproducibility

RQ1 scripts provide self-tests and run instructions in the original project README, which should be reviewed before interpreting results. This repository preparation only organized and copied available files; the project scripts and simulations were not run as part of this packaging.

## Citation

Citation metadata is in `CITATION.cff`. Cite the versioned software record with DOI [10.5281/zenodo.25253335](https://doi.org/10.5281/zenodo.25253335).

## License

The MIT License in `LICENSE` applies to software source code and scripts. It does not grant reuse rights for manuscript text, figures, datasets, or other research materials. Confirm coauthor and institutional permissions and select a dataset/materials license before public release.
