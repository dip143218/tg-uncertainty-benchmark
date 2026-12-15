# Manuscript audit and changelog (Final_Manuscript, 2026-12-15)

## 1. What was done and not done
- Drafted the full manuscript (about 16,000 words; 17 tables; 11 main and 5 supplementary figures) from existing audited files only.
- **No** new simulation, bootstrap, estimator run, ML training, recalibration or change of frozen configuration. Held-out Option B data were only read. Notebook 2 (Option B ML) ran only on Kaggle, by you; it was not re-run or tested here.
- All earlier phase folders are untouched. Everything new is in `Final_Manuscript/`.

## 2. Source of each Results subsection
| Section | Authoritative source |
|---|---|
| 4.1 RQ1 | `Phase3_RQ1_Methods/tables/T1-T7` (final CSVs) |
| 4.2-4.3 Flex20, Stiff20 | `Phase8_Research_Completion/working_copies/RQ2_Results_Flex20_Stiff20_harmonised_p8.md`, table blocks copied verbatim (not re-derived here) |
| 4.4 Option B classical | `Phase13_ML_OptionB/returned/optionB_out/` (`subset_results_primary.csv`, `coverage_summary.csv`, `OptionB_Results_Summary.txt`, `decision.txt`) |
| 4.5-4.6 ML | `Phase12_ML_Audit/returned/ML_RESULTS/` (`metrics_long.csv`, `logo_metrics.csv`, `success_criteria.json`, `FROZEN_CONFIG.json`) |
| 4.7 Option B ML | `Phase13_ML_OptionB/ml_returned/ML_OPTIONB_RESULTS/` |

## 3. Number checks actually run
`Manuscript_Number_Check.csv` (34 rows; run by code that recomputes each value from the final CSV/JSON and searches the manuscript text for the quoted string). All 34 passed. Covered: RQ1 coverage range at N = 3, 5, 10, 20; mean-error and RMSE ranges; coverage without kink-30; Option B classical coverage by N and the gap bound; verdict string; Test C coverage (S0, S1; RF, XGB); Test A and B S0 coverage floors; leave-one-generator-out kink row; Option B ML coverage and Wilson bound; ML-to-classical width ratios; S0/S1 offsets; MAE gains (RF S0, XGB S0, N = 5, 10).

Earlier in this task, by ad hoc code: ML interval narrowness (18 to 29 %), B2 coverage range, kink-30 rows, noise-check RMSE values, change-point width at N = 10.

**Not re-derived:** Flex20 and Stiff20 numbers (Tables 4 to 12, Section 4.2 to 4.3, Table S8 values) were taken from the verified Phase 8 draft, and checked there against `kg_rate_analysis.py` outputs in earlier phases; they were not recomputed in this task.

## 4. Provenance hashes (first 16 hex of SHA-256)
tg_benchmark.py 0ab5d4989463d456; tg_benchmark_v02.py 73a202384062c17c; kg_rate_analysis.py 3a2e7aacb12f4c55; all_curves_optionB.csv c294e9e5224f1f62; FROZEN_CONFIG.json 448c4171304e7c05; metrics_long.csv 7eba960d1fac2e84; success_criteria.json 355116a3f88e77ab; logo_metrics.csv 09ff92f1cf2f51d6; subset_results_primary.csv 6ab01e0d89113d18; coverage_summary.csv 200ccd228ea9cfd0; optionB_ml_summary.csv 1c69f62b122ae03e; optionB_ml_subset_predictions.csv 74b9c090ad115797. (All as recorded in `_build/source_hashes.csv`.)

## 5. Corrections made during drafting (found by verification against files)
- Option B gap sentence rewritten with explicit per-estimator gaps.
- ML success rules (i) to (iii) restated exactly as in `ML_Research_Plan.md` / `success_criteria.json`.
- B2 coverage corrected to 0.9475 to 1.0; change-point bootstrap width at N = 10 corrected to 9.1 K.
- Over-coverage explanation softened to "most likely ... not tested".
- Table 14/15 numbering aligned with text order.
- Unverified author initials and titles removed from the reference list; placeholders "[to complete]" used.
- Restricted words (significant, bias, plateau, replicated, amorphous, crystallisation-absent) appear only in negations; "mean error" used instead of bias.

## 6. Unresolved issues (details in `MISSING_FILES_AND_DECISIONS.md`)
1. Author identity, affiliation and ORCID are supplied in the title metadata; GitHub repository is established and software code is MIT licensed. Additional authors/corresponding author, funding, competing interests, ethics, Zenodo DOIs and data/materials license remain to be confirmed.
2. Software versions (NumPy/SciPy/pandas, Kaggle libraries), RQ1 hardware, LAMMPS build, MPI/RAM: not recorded in any file; not invented.
3. References: five papers read only as abstracts; several author lists, titles and volumes incomplete; two arXiv-only references (no journal version verified); literature on chain stiffness vs Tg and on ML for Tg not yet covered.
4. Option B result is descriptive: Flex20 at 1e-3 only, against each estimator's own large-ensemble reference, not the true Tg; no claim of better ML uncertainty for MD; no combined Flex20/Stiff20 verdict; not a replication.
5. S0 ML intervals are far narrower than S1 but wrong-located for MD curves; S1 coverage of 1.000 is from very wide intervals (22 to 29 times the bootstrap width), so it is uninformative.
6. DOCX was produced by pandoc and then styled (Arial 10.5, tables 8 pt with borders, images fitted to 6.5 in). Rendered to PDF (30 pages) and checked visually on sample pages (title/abstract, tables, figures); not every page was inspected, and table column widths are automatic.
7. The main text has 11 figures; Figures 4, 6, 7 could move to the supplement at journal stage.

## 7. Files
`Manuscript_Tg_Uncertainty.docx`, `Manuscript_Tg_Uncertainty.md`, `Figure_Table_Inventory.md`, `MISSING_FILES_AND_DECISIONS.md`, `Manuscript_Number_Check.csv`, and `figures/`. Separate standalone table CSVs and the `_build/` working directory were not part of the package.

