# Tg Uncertainty Benchmark

This repository organizes the available code, compact results, selected figures, and sample inputs for a benchmark of glass-transition temperature (Tg) estimation and uncertainty methods.

## Repository contents

- `rq1_synthetic/`: synthetic benchmark scripts and compact summary/sample CSV files.
- `md_lammps/`: LAMMPS inputs, Python helpers, a reference structure, and one small density-versus-temperature sample. Full simulation output is not included.
- `option_b/`: frozen Option B design, campaign/analysis scripts, Windows command files, and selected returned summaries.
- `ml_conformal/`: available ML notebooks and compact result artifacts. The 62 MB Random Forest model files and `conformal_state.npz` are not included.
- `manuscript/`: manuscript draft v1, DOCX, number check, figure inventory, audit/changelog, missing-items note, and available figures.

## Manuscript and table status

The source folder contains `Manuscript_Tg_Uncertainty.md` and `.docx`, marked as draft v1 with author and submission details still to be completed. The manuscript contains the study tables inline (Tables 1–17); separate `tables/T1–T7` CSV files and a standalone `tables/` directory were not present. The figure inventory also lists several figure assets that were not found under their expected filenames, so check the Markdown image links and complete the figure set before release.

`Manuscript_Audit_and_Changelog.md` and `MISSING_FILES_AND_DECISIONS.md` record unresolved items that block submission, including author/funding/ethics details, software and LAMMPS environment records, final references, license, repository/DOI, and several figure/table confirmations. The named `PHASE13_CHANGELOG.md` and `ml_returned/ML_OPTIONB_RESULTS/` directory were not found in this source snapshot.

Large or raw files are intentionally excluded from this GitHub-ready copy: Random Forest joblib models, conformal state, replica-level LAMMPS directories, raw Option B data, large all-curves files, archives, and caches. Prepare a separate dataset deposit for those files if they are to be shared.

## Setup

Python 3.11 is a reasonable starting environment. Install dependencies with:

```bash
python -m pip install -r requirements.txt
```

LAMMPS is an external program and is not installed by `requirements.txt`. Review each script's command-line help and the subfolder README before running a simulation or analysis. The Option B `.cmd` files are Windows-specific.

## Reproducibility

RQ1 scripts provide self-tests and run instructions in the original project README, which should be reviewed before interpreting results. This packaging step only copied and organized files; the project scripts and simulations were not run as part of preparing this folder.

## Data and code availability

Code release DOI: to be added after publishing a versioned GitHub release through Zenodo.

Dataset DOI: to be added after publishing the separate Zenodo dataset record and linking it to the code record.

## Citation

Citation metadata is in `CITATION.cff`; replace its author placeholders before release.

## License

The MIT License in `LICENSE` applies to the software source code and scripts. It does not grant reuse rights for manuscript text, figures, datasets, or other research materials unless a file states otherwise. Confirm coauthor and institutional permissions for those materials before making the repository public.

