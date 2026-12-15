# Figure and table inventory and plan

All figures are matplotlib/Python (no Origin). Original source figures are untouched; copies are in `figures/`.

## Main-text figures

| No. | File in `figures/` | Content | Source / origin | Status |
|---|---|---|---|---|
| 1 | Fig1_RQ1_coverage_and_error_vs_replicas.png | RQ1 coverage and RMSE vs N | Phase5 figure from `v02_out` raw files | existing, verified in Phase 8 |
| 2 | Fig2_flex20_four_rates.png | Flex20 Tg by rate and estimator; shift | `fig_kg_flex20_four_rates.png` | existing; legend matches image (checked here) |
| 3 | Fig3_flex20_window_two_rates.png | Flex20 window sensitivity | `fig_kg_flex20_window_two_rates.png` | existing; legend matches image (checked here) |
| 4 | Fig4_stiff20_curves.png | Stiff20 curves | `Stiff20_Figures/Fig1_stiff20_curves.png` | existing |
| 5 | Fig5_stiff20_rate_effect.png | Stiff20 rate effect, Flex20 comparison | `Stiff20_Figures/Fig2_rate_effect.png` | existing |
| 6 | Fig6_stiff20_window_sensitivity.png | Window range, Stiff20 vs Flex20 | `Stiff20_Figures/Fig3_window_sensitivity.png` | existing |
| 7 | Fig7_window_shift_heatmaps.png | Shift per window and estimator | `Stiff20_Figures/Fig4_window_shift_heatmaps.png` | existing |
| 8 | Fig8_R1_R5_summary.png | Outcome of R1 to R5 | `Stiff20_Figures/Fig5_R1_R5_summary.png` | existing |
| 9 | Fig9_ML_synthetic_coverage_width_error.png | ML coverage, width, MAE on synthetic data | `metrics_long.csv`, `paired_testA.csv` via `tables/TML1, TML2` | **new**, drawn from existing outputs |
| 10 | Fig10_ML_distribution_shift.png | Coverage by true-Tg bin, leave-one-generator-out, noise-score comparison | `metrics_long.csv`, `logo_metrics.csv`, `d4_feature_ranges.csv`, `optionB_ml_summary.csv` | **new** |
| 11 | Fig11_optionB_classical_vs_ML.png | Option B: coverage, width, subset Tg, classical vs ML on matched subsets | `subset_results_primary.csv`, `optionB_ml_summary.csv`, `optionB_ml_subset_predictions.csv` | **new** |

## Supplementary figures

| No. | File | Content | Origin |
|---|---|---|---|
| S1 | FigS1_RQ1_coverage_by_condition.png | RQ1 coverage by generator and width | existing |
| S2 | FigS2_RQ1_error_vs_width.png | RQ1 mean error and RMSE vs width | existing |
| S3 | FigS3_stiff20_screening.png | Stiff20 screening values | existing |
| S4 | FigS4_exploratory_single_run_window_range.png | Single-run window range [Exploratory] | existing |
| S5 | FigS5_synthetic_generators_example.png | Five generators and one illustrative data set (fixed seed, not a reported scan) | **new**, from the frozen generator functions; no estimator run |

Duplicate working copies (`FigML1-3_*.png`) were removed; the same images are Figures 9 to 11.

## Tables

| No. | Content | Source |
|---|---|---|
| 1 | Components of the study and when fixed | text |
| 2 | RQ1 scans | Phase 3 methods |
| 3 | RQ1 coverage, width, RMSE, mean error | `Phase3_RQ1_Methods/tables/T1, T5` |
| 4 to 7 | Flex20: Tg by rate; shifts; variation sources; window ranges | Results p8 (copied verbatim) |
| 8 to 11 | Stiff20: same four | Results p8 (copied verbatim) |
| 12 | Criteria R1 to R5 | Results p8 (copied verbatim) |
| 13 | Option B classical | `tables/TOB1` from `subset_results_primary.csv`, `coverage_summary.csv` |
| 14 | ML coverage (width) by test, model, N | `tables/TML1` from `metrics_long.csv` |
| 15 | Test A: ML vs bootstrap vs conformal-classical | `tables/TML2` from `metrics_long.csv` |
| 16 | Leave-one-generator-out | `tables/TML3` from `logo_metrics.csv` |
| 17 | Option B ML | `tables/TOB2` = `optionB_ml_summary.csv` |

Plan coverage vs the task: synthetic generators and representative curves (S5), classical estimator performance and coverage (Fig 1, Table 3, S1, S2), cooling-rate and stiffness effects (Figs 2 to 8), ML calibration and uncertainty comparisons (Fig 9, Tables 14, 15), distribution shift (Fig 10, Table 16), Option B classical-vs-ML matched subsets (Fig 11, Tables 13, 17).
