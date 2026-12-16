# Do replica-bootstrap intervals for the glass transition temperature cover the truth? A synthetic benchmark, coarse-grained simulations and a conformal machine-learning extension

*Manuscript draft v1, 2026-12-15. Author: Morsalin Hossain Dip; Department of Materials and Metallurgical Engineering, Chittagong University of Engineering & Technology; ORCID: [0009-0000-5224-0696](https://orcid.org/0009-0000-5224-0696). Funding, competing interests, ethics, corresponding author and any additional authors require author confirmation.*

## Abstract

**Background.** Glass transition temperatures (Tg) from simulated density-temperature curves are usually reported with an interval built from a few replicas, yet the interval's coverage of the true Tg is rarely tested, because the true Tg of a simulated melt is not known.

**Methods.** We (i) built a synthetic benchmark of density-temperature curves with a known Tg (five generators, four Tg estimators, 3 to 20 replicas) and measured how often a nominal 95 % replica-bootstrap interval contains it (RQ1); (ii) cooled two coarse-grained bead-spring melts (Flex20: 36 runs; Stiff20: 30 runs) at three or four rates and quantified how Tg moves with cooling rate, estimator and fit window (RQ2); (iii) ran a frozen leave-subset-out calibration campaign of 100 new Flex20 replicas at one rate (Option B); and (iv) trained random-forest and XGBoost models on synthetic curves, wrapped them in split-conformal intervals, tested them under prior shift and held-out generators, and applied the frozen models to the Option B curves (RQ3).

**Results.** On synthetic curves the nominal 95 % bootstrap interval covered the known Tg in 0.61 to 0.68 of 400 data sets at N = 3 replicas and 0.775 to 0.7825 at N = 20 (four estimators; none reached 0.95). On Flex20, the shift of Tg over one decade of cooling rate (0.008 to 0.013 in Lennard-Jones units) was smaller than the spread between estimators (0.031 to 0.035) and than the effect of the fit window (up to 0.079). Stiff20 agreed with Flex20 on the sign of the rate shift and on the window-versus-shift criterion, disagreed on one pre-set criterion and was inconclusive on two. In Option B, the coverage of each estimator's own large-ensemble Tg was 0.725 to 0.765 (N = 3), 0.790 to 0.800 (N = 5) and 0.830 to 0.900 (N = 10); by the frozen descriptive rule the synthetic under-coverage does not transfer to the MD curves as a distinct effect (verdict: DOES NOT TRANSFER). Conformal intervals of models calibrated on the matching prior reached 0.940 to 0.958 coverage, but coverage was about 1.0 on RQ1-like data (over-coverage), 0.22 to 0.41 under a shifted Tg-position prior, and 0.73 to 0.90 for a held-out generator at worst. On the MD curves the machine-learning intervals were 7 to 29 times wider than the classical bootstrap intervals and covered the reference in every subset, which is uninformative; agreement with classical estimators is not accuracy, because the true MD Tg is unknown.

**Conclusions.** Replica-bootstrap intervals for Tg should be read as lower bounds on uncertainty; the choice of estimator and fit window can matter more than a decade of cooling rate; and conformal machine-learning intervals trained on synthetic curves do not, in our tests, provide more informative uncertainty for MD curves.

**Keywords:** glass transition temperature; uncertainty quantification; bootstrap coverage; molecular dynamics; Kremer-Grest model; conformal prediction; random forest; XGBoost

---

## 1. Introduction

The glass transition temperature Tg of a simulated polymer is not a sharp physical constant. In a cooling run it is read from a crossover in the density-temperature curve, and the value depends on how the crossover is located, on which part of the curve is fitted, on the cooling rate and on the noise of the simulation. Simulations also run at cooling rates many orders of magnitude above laboratory rates; [Patrone et al. (2016)](https://doi.org/10.1016/j.polymer.2016.01.074) quote about 10 K per minute for experiment and about 10^9 K per minute for their atomistic simulations and state that they do not address the resulting shift. A single number without an interval is therefore of limited use, and published practice increasingly attaches an interval to it.

Several lines of work address this. [Patrone et al. (2016)](https://doi.org/10.1016/j.polymer.2016.01.074), which we read in full, set out a verification framework for Tg of simulated cross-linked epoxies: a hyperbola fitted to density against temperature, noise propagated through synthetic data sets drawn from the fit residuals, a between-simulation ("dark") contribution estimated with a mixed-effects model, and a pooling analysis on random subsets of simulations. They state that an uncertainty based only on noise propagation within one simulation can be too optimistic, and they frame the work as verification, since the true Tg of a simulated system is not available. [Suter et al. (2025)](https://doi.org/10.1021/acs.jctc.4c01364) used ensembles of 20 replicas for six epoxy resins and a percentile bootstrap over replicas, and report that the interval narrows roughly as N^-0.5 and that at least ten replicas are needed for an interval narrower than 20 K (read through a fetch tool's account of the open full text; the exact numbers should be checked against the paper). [Shireen (2026)](https://doi.org/10.1063/5.0333932) infers Tg for a coarse-grained poly(tetramethylene oxide) melt with a Bayesian logistic-crossover model (read through a fetch tool's account, first part of the paper only). The dependence of Tg on the fitted range has been noted for bilinear fits ([Lin et al. 2021](https://doi.org/10.1038/s41524-021-00647-w), through a fetch tool's account), and [Carmona Esteva et al. (2024)](https://doi.org/10.1063/5.0207835) (not read in full) propose choosing the fit ranges automatically with a normality test on the residuals. The bootstrap itself goes back to [Efron (1979)](https://doi.org/10.1214/aos/1176344552) (not read in full), and [Grossfield et al. (2019)](https://doi.org/10.33011/livecoms.1.1.5067) caution about its use for simulation data.

In the sources we read, we did not find a test of how often such a nominal interval contains a *known* Tg. This statement concerns the sources read and not the literature as a whole, and we make no claim of priority: the closest works, [Patrone et al. (2016)](https://doi.org/10.1016/j.polymer.2016.01.074) and [Carmona Esteva et al. (2024)](https://doi.org/10.1063/5.0207835), differ in aim, and the second was read as an abstract only. Our aim is to measure the coverage of replica-bootstrap intervals where the truth is known by construction, to see how the same quantities behave on simulated curves where it is not, and to ask whether a conformal machine-learning wrapper offers a better-calibrated alternative.

This paper combines five parts that were planned and frozen at different times (Section 3.1 lists what was fixed when): a synthetic benchmark (RQ1); a two-model simulation study of cooling rate, estimator and fit window (RQ2); a held-out calibration campaign of 100 new replicas (Option B); a machine-learning and conformal extension on synthetic data (RQ3); and the application of the frozen machine-learning models to the Option B curves. Tg of the simulated models is given in Lennard-Jones (LJ) reduced units and has no kelvin value; the synthetic benchmark is in kelvin and g cm^-3. We never mix the two.

## 2. Research questions and hypotheses

**RQ1 (synthetic benchmark).** When the true Tg is known, how often does a nominal 95 % replica-bootstrap interval for Tg contain it, how does this depend on the number of replicas N and on the estimator, and how large are the point errors? *Pre-set thresholds [Planned]:* coverage below 0.90 is called under-coverage and above 0.99 over-coverage; a difference between estimators is called a result only if it holds for at least three of the five generators. No directional hypothesis beyond these thresholds is claimed.

**RQ2 (simulated melts).** For the Flex20 and Stiff20 melts, how large is the movement of Tg with cooling rate compared with the choice of estimator, the choice of fit window and replica-to-replica noise? Is the pattern found on Flex20 (F1 to F5 in Section 3.3) seen again on Stiff20, judged by five criteria R1 to R5 written before the Stiff20 runs? We call these *agreement criteria*; we do not describe the outcome as a replication.

**RQ2-B (Option B, calibration on MD curves).** Does the under-coverage seen on synthetic curves reappear when replica subsets of simulated Flex20 curves are tested against a large-ensemble reference? *Frozen descriptive rule [Planned, descriptive]:* the gap between the coverage of a plain-mean toy reference and the observed coverage is at least 0.10 at N = 5 and N = 10 for at least three of four estimators ("transfers"), below 0.05 for at least three of four at both N ("does not transfer"), otherwise "mixed". No p-values.

**RQ3 (machine learning with conformal intervals).** Fixed in `ML_Research_Plan.md` before implementation:
- *H1 [Planned]:* marginal coverage at each N within 0.93 to 0.97 on a fresh in-design test (Test B); under exchangeability this mainly checks the implementation.
- *H2 [Planned]:* conformal intervals around each classical estimator, calibrated the same way, reach about the same coverage as the machine-learning ones, so that the models differ only in width and error. A difference is claimed only if it exceeds the Wilson 95 % interval and 10 % in mean width.
- *H3 [Planned]:* leave-one-generator-out and Tg-position-shifted tests give lower coverage than the in-design test for at least one model trained on the benchmark prior (S0); whether a widened prior (S1) restores it is reported as observed.
- *H4 [Planned, descriptive]:* a classifier separates synthetic from MD feature vectors better than chance (AUC above 0.5); the consequence for Option B coverage is not predicted.

## 3. Materials and methods

### 3.1 Design, labels and what was fixed when

All analyses carry one of six labels: **[Planned]** (fixed in writing before the data it applies to were analysed), **[Planned, descriptive]** (fixed in advance, reported without a decision rule), **[Exploratory]** (defined or added after other results were seen), **[Screening, post hoc]** (a check of the simulated state made after the Tg analyses), **[Check]** (robustness, reproducibility or bookkeeping) and **[Deviation]** (a departure from what was written in advance). Every interval is a *nominal* 95 % interval. The true Tg of a simulated melt is unknown, so for MD curves we report spread, dependence and agreement, never mean error or accuracy ("mean error" is the term used for the average signed error on synthetic curves).

| Component | Content | Fixed when | Status |
|---|---|---|---|
| RQ1 synthetic benchmark | five generators, four retained estimators, N = 3, 5, 10, 20, nominal 95 % replica bootstrap (B = 100) | v0.1 before the sweeps; v0.2 extension written before the extended results were read | [Planned]; kink-30 breakdown [Exploratory] |
| RQ2 Flex20 | 36 runs, rates 1e-3 to 1e-4, four estimators, 12 fit windows | rates 1e-3, 5e-4 and the window design before the runs; rates 2e-4, 1e-4 after the first results | [Planned] / [Exploratory] as labelled |
| RQ2 Stiff20 | 30 runs, rates 1e-3, 2e-4, 1e-4; criteria R1 to R5 | before any Stiff20 run | [Planned] |
| Option B | 100 new Flex20 replicas, seeds 101 to 200, rate 1e-3; leave-subset-out coverage; decision rule | design, analysis code and rule frozen before the runs; held-out data analysed once | [Planned, descriptive] |
| RQ3 machine learning | RF and XGBoost, regimes S0 and S1, split conformal, tests A, B, C, leave-one-generator-out, MD diagnostics | `ML_Research_Plan.md` before implementation | [Planned], with [Deviation] items listed in Section 3.6 |
| Option B ML | frozen models applied once to the Option B curves | decisions written before the held-out curves were read | [Planned, descriptive] |

*Table 1. Components of the study and when each was fixed.*

### 3.2 Synthetic benchmark (RQ1) [Planned]

**Curves.** Each data set covers a 300 K window whose lower end T_min is drawn uniformly between 250 and 350 K (whole kelvin), with densities on a regular grid of spacing ΔT = 10 K (31 temperatures) or 20 K (16 temperatures). The true Tg lies at T_min + u × 300 K with u uniform on [0.35, 0.65]. Two straight lines cross at Tg at ρ_0 = 1.05 g cm^-3, with liquid-side slope −5.0 × 10^-4 and glass-side slope −2.0 × 10^-4 g cm^-3 K^-1; the true Tg is the crossing of these asymptotes (for the relaxation generator, the limiting fictive temperature, which the construction places at the same crossing, and for the kink generator, the position of the kink). This definition is a convention.

**Generators.** Five generators produce the noise-free curve ρ(T) with x = T − Tg and a width W of 5, 15 or 30 K: *hyperbolic* (ρ = ρ_0 − (α_R − b/2)x − (b/2)√(x² + h²), b = α_R − α_G, h = W/2), *logistic* (logistic blend of the two lines, scale W/4.39), *Gompertz* (asymmetric blend, scale W/3), *kink with curved glass* (sharp kink at Tg and a quadratic term on the glass side, κ = (W/50)α_G/150; W is a curvature level, not a transition width) and *relaxation kinetics* (a fictive temperature relaxing in 1 K steps with τ = exp(−(T − Tg)/s), s = W/3). At W = 30 K the kink generator has κ = 8.0 × 10^-7 g cm^-3 K^-2, so the glass-side slope changes sign 125 K below Tg, which happens within the window in 77.8 % of draws [Check]. Figure S5 shows the generators and one illustrative data set.

**Noise and replicas.** A data set consists of N replica curves; each is the noise-free curve plus a whole-replica vertical offset (normal, SD 0.5σ) plus independent normal noise (SD σ) at every temperature. In coverage scans σ = 0.003 g cm^-3 (the first point sweep used 0.001, 0.003 and 0.008). N = 3, 5, 10 and 20. An estimator always receives the mean of the N replica curves. A temperature-scaled noise variant, SD = σ(T/T_mid)^1.25, was used only in a paired check; the exponent follows [Patrone and Dienstfrey (2018)](https://arxiv.org/abs/1801.02483) (arXiv version; published DOI not verified), and the scale is ours.

**Interval and coverage.** For each estimator the N replicas are resampled with replacement, the mean curve and the estimator are recomputed, and this is repeated B = 100 times. The interval is the 2.5th to 97.5th percentile of the finite estimates (undefined if fewer than 50 are finite; none was undefined in the 9,600 coverage intervals). A data set is covered if the closed interval contains the true Tg. With N = 3 there are only 10 distinct resamples, so the interval is coarse. Wilson 95 % intervals are given for coverage values.

**Scans (Table 2).** Five scans were run; every data set is analysed by all estimators, so rows for different estimators are not independent.

| Scan | Conditions | Data sets per condition | N | Data sets | Bootstrap |
|---|---|---|---|---|---|
| v0.1 point sweep | 5 generators × W 5, 15, 30 K × σ 0.001, 0.003, 0.008 × ΔT 10, 20 K = 90 | 100 | 5 | 9,000 | none |
| v0.1 coverage | 5 generators × W 5, 30 K, σ 0.003, ΔT 10 K = 10 | 40 | 5 | 400 | B = 100 (from the project README; not stored in the file) |
| v0.2 replica point scan | 5 generators × W 5, 15, 30 K, σ 0.003, ΔT 10 K = 15 | 100 | 3, 5, 10, 20 | 6,000 | none |
| v0.2 replica coverage scan | 5 generators × W 5, 30 K, σ 0.003, ΔT 10 K = 10 | 40 | 3, 5, 10, 20 | 1,600 (400 per N) | B = 100 |
| v0.2 noise check | 45 conditions, homoscedastic and temperature-scaled noise | 100 | 5 | 4,500 | none |

*Table 2. Scans of the RQ1 benchmark (counts recomputed from the raw files).*

Each data set draws from its own random generator seeded with (base seed, data-set index, W, 10^4σ, ΔT, sum of character codes of the generator name[, N]), so replica counts are independent samples. The frozen scripts are `tg_benchmark.py` (SHA-256 prefix 0ab5d4989463d456) and `tg_benchmark_v02.py` (73a202384062c17c).

**Retained estimators and [Deviation].** Six estimators were implemented; two of our own design (`bilinear_auto`, `changepoint_bic`) behaved erratically on the first simulated curves and were dropped from the manuscript (`bilinear_auto` failed on 4 of 10 Flex20 runs at 1e-3 and 5 of 10 at 5e-4; `changepoint_bic` returned 0.64 and 0.63 against 0.38 to 0.42 for the retained four). Removing estimators after seeing results can make the retained set look more consistent than the full set; every coverage and error value in this paper refers to the four retained estimators unless stated. The largest coverage of any of the six, pooled over conditions, is 0.8975 (`bilinear_auto`, N = 20); no retained estimator exceeds 0.8150.

**Post hoc breakdown [Exploratory].** After the pooled coverage was read, coverage was broken down by generator and width and pooled again without the kink generator at W = 30 K, which stood out.

### 3.3 Molecular-dynamics simulations (RQ2) [Planned unless stated]

**Model.** Kremer-Grest-type bead-spring melts ([Kremer and Grest 1990](https://doi.org/10.1063/1.458541), not read in full; the journal lists one correction notice, 1991) in LJ reduced units: 100 chains of 20 beads (2,000 beads), Lennard-Jones 12-6 interaction with cut-off 2.5σ shifted to zero, FENE bonds (spring constant 30, maximum extension 1.5, bonded pairs excluded from the pair interaction), time step 0.005τ. **Flex20**: bending coefficient kbend = 0. **Stiff20**: cosine angle potential with kbend = 1.5. The simulations used LAMMPS ([Thompson et al. 2022](https://doi.org/10.1016/j.cpc.2021.108171), not read in full), version 30 Mar 2026 according to the first line of every run log (36 of 36 Flex20 and 30 of 30 Stiff20 logs), on the authors' Windows laptop.

**Protocol.** Random-walk chains (bond length 0.97, number density 0.85, periodic cubic box) are built by `kg_run.py`; a seed fixes the chain construction, initial velocities and thermostat noise. Stages: push-off (5,000 steps, soft potential ramped 1 to 60, Langevin thermostat at T = 1.2), 10,000 steps NVT at T = 1.2 (Nose-Hoover), 40,000 steps NPT at T = 1.2 and P = 0, then cooling at P = 0 with the target temperature ramped linearly from 1.2 to 0.2. The number of cooling steps is round(1/(rate × 0.005)): 200,000, 400,000, 1,000,000 and 2,000,000 at rates 1e-3, 5e-4, 2e-4 and 1e-4. Density and measured temperature were averaged over windows of 500 steps (2.5τ). Flex20: seeds 1 to 10 at the first three rates and 1 to 6 at 1e-4 (36 runs). Stiff20: seeds 1 to 10 at 1e-3, 2e-4 and 1e-4 (30 runs). Seeds were not checked for identical starting melts across rates, and no seed pairing is used.

**Curve preparation [Exploratory choice].** Each run was averaged to 400 points (k = 1, 2, 5, 10 consecutive windows at the four rates) so that all rates share the same temperature step; fitting without this averaging changed the mean-curve Tg by at most 0.0011 (Flex20) and 0.00055 (Stiff20) [Check]. The mean curve of a rate is the point-by-point mean over replicas. Inside the estimators, temperature is multiplied by 300 and the result divided by 300, because the estimators and their bounds were written for kelvin-scale curves.

**Fit windows [Planned].** A window keeps points whose measured temperature lies between a cold-end limit (none, 0.25, 0.30) and a hot-end limit (none, 1.1, 1.0, 0.9): 12 windows, one of which is the full curve. Separately, the bilinear estimator was run with outer fractions 0.10 to 0.40 (default 0.25). Windows are fixed in absolute temperature and were not adapted to the higher Tg of Stiff20.

**Screening.** *Flex20:* largest step of the 9-point rolling mean of density in every run (a crude screen that can exclude only jumps larger than about 0.026) [Check], and a structure screen on the end-of-cooling snapshot of every run (nematic alignment of bonds and end-to-end vectors, local alignment, Steinhardt q6 fraction and highest g(r) peak beyond the first shell, against absolute limits), made after all Tg analyses with PASS/FAIL output only [Screening, post hoc]. *Stiff20:* criteria C1 to C3 (bookkeeping, a density-smoothness statistic D with limits of twice the largest D of the Flex20 runs at that rate, and the structure limits with rise limits relative to the T = 1.2 snapshot of the same run) written before the runs [Planned; Check]. The limits are conventions placed between four glass snapshots and artificial ordered controls, not literature values; a pass means that these checks found nothing, not that the system is free of order.

**Stiff20 plan and agreement criteria.** The Flex20 findings F1 to F5 were written into the Stiff20 plan before its runs: (F1) Tg at 1e-4 is lower than at 1e-3 for all four estimators; (F2) the estimator range is 2.5 to 4.3 times the shift; (F3) the 12-window range exceeds the shift; (F4) the window sensitivity does not differ between the rates by the pre-set rule; (F5) the sign of the shift is positive in 48 of 48 estimator-window cells. Criteria R1 to R5 (Table 12) were fixed before any Stiff20 Tg was computed, each reported as agree, disagree or inconclusive, with no combined verdict.

### 3.4 Classical Tg estimators and uncertainty on MD curves

Four estimators, all our own implementations in `tg_benchmark.py`, return one Tg per curve and no uncertainty: **bilinear (outer 25 %)** (lines fitted to the lowest and highest 25 % of the points, Tg at the crossing); **change-point (1)** (continuous two-segment line, break position searched on 120 candidates and refined); **hyperbola** (two asymptotes joined by a hyperbola, Tg at its centre; a form used by [Patrone et al. 2016](https://doi.org/10.1016/j.polymer.2016.01.074) and tutorials of that group ([Patrone et al. 2017](https://arxiv.org/abs/1712.01900), arXiv version, read in part); our implementation has not been compared line by line with theirs, in particular their weight exponent); **logistic** (two lines blended by a logistic weight, Tg at its midpoint). An estimate is a failure if the fit raises an error, is not finite or lies outside the temperatures of the fitted curve; failures are counted, never replaced. Two of the four have the functional form of one generator each (hyperbola, logistic), so the corresponding results are partly a test of a correctly specified model.

On MD curves, Tg is estimated on the mean curve of the replicas. Intervals are nominal 95 % percentile intervals from 300 replica-bootstrap resamples (replicas drawn with replacement within a rate; 1,000 resamples for single-run quantities and differences between rates; independent resampling between rates). They describe replica-to-replica variation only. Quantities: *shift* = Tg(1e-3) − Tg(slower rate); *slope* against log10(rate) (a summary of three or four points, not a fit of a law); *estimator range*; *replica half-width*; *window range* (largest minus smallest mean-curve Tg over the 12 windows) with a pre-set rule that a difference between rates is reported only if the nominal interval of the difference excludes zero. No p-values and no multiplicity correction are used.

### 3.5 Option B: held-out calibration campaign on Flex20 [Planned, descriptive]

**Campaign.** 100 new Flex20 replicas (seeds 101 to 200) at rate 1e-3 with the unchanged input and scripts (frozen file hashes recorded in `frozen_check.txt`: "frozen files ok"), run on the authors' laptop (Python 3.14.10, NumPy 2.5.5, SciPy 1.18.1, pandas 3.1.2, LAMMPS 30 Mar 2026) between 2026-12-14 20:49 and 2026-12-15 02:29. All 100 runs exited normally with 400 points each and passed the basic check and the structure screen (S1 to S4, end snapshot only); no run was flagged. The combined curve file has raw SHA-256 prefix c294e9e5224f1f62 (a53ac573a83b3454 after line-ending normalisation).

**Design.** For N = 3, 5, 10, a random subset of N replicas is the test set and the remaining 100 − N replicas form the reference. The estimator is applied to the mean curve of the test set and its replica-bootstrap interval (B = 300) is computed; the interval is *covered* if it contains the estimator's Tg on the mean curve of the reference. There are M = 200 subsets per N in the primary design (subset stream `default_rng([20261215, N, 1])`) and 100 in a fixed-split design; 600 primary test sets in all. The coverage is therefore that of *the estimator's own large-ensemble Tg*, not of a true Tg. A plain-mean toy reference (same N, same reference size) serves as the comparator, and the decision rule of Section 2 was fixed before the runs. Wilson intervals with a conservative effective sample size are reported but not used in the rule. The analysis script (`optionB_analyze.py`, prefix 3750689192af63ab; design `optionB_design.py`, aad34decaba6affb) ran once, in 40.2 min.

### 3.6 Machine learning and conformal uncertainty (RQ3)

**Targets and features.** The target is the normalised Tg position τ = (Tg − T_min)/T_range, so a prediction is converted back to temperature with the window of each curve. Features (F1): the N-replica mean curve min-max normalised and resampled to 32 points, N, and a noise score (standard deviation of the second differences of the normalised curve). Models: random forest ([Breiman 2001](https://doi.org/10.1023/A:1010933404324), not read in full) and XGBoost ([Chen and Guestrin 2016](https://doi.org/10.1145/2939672.2939785), not read in full; the records checked gave the first author's family name only).

**Training regimes.** *S0* uses the benchmark prior (Tg position u in [0.35, 0.65], glass-to-liquid slope ratio 0.4 as in the benchmark); *S1* widens it (u in [0.10, 0.90], slope ratio 0.15 to 0.85). Training and calibration used a broad grid of conditions (σ up to 0.008 g cm^-3, ΔT 10 or 20 K, widths 5, 15, 30 K), wider than the RQ1 coverage conditions (σ = 0.003, ΔT = 10 K).

**Splits.** By base seed so that no replica or point is shared: train 11001 (10,000 data sets per N, N = 3, 5, 10, 20), calibration 11002 and validation 11003 and Tests B (11004) and C (11005) (2,000 per N each), and Test A (400 per N), the regenerated RQ1 coverage sets for paired comparison with the stored bootstrap intervals. Regeneration of Test A reproduced the true Tg to 3.4 × 10^-13 K; however, estimates equalled the stored ones within 10^-6 K for only 54.6 % of finite pairs (maximum difference 7.7 × 10^-3 K); we suspect library versions but did not test this [Check].

**Hyper-parameters.** RF: leaf size in {5, 10, 20} and 300 trees (selected: leaf 5, max_features 0.33, a grid edge for both S0 and S1); XGBoost with early stopping on the validation set (S0: depth 3, learning rate 0.05, best iteration 1514; S1: depth 5, learning rate 0.1, best iteration 564). Learning curves were flat. **[Deviation]** The plan specified an RF grid of leaf sizes {1, 3, 5} and 500 trees; matched (condition-specific) calibration, an F2 feature set and kink exclusion were planned but not implemented; and no S0-prior broad-grid test set exists. Notebook 1 cells 5 to 9 were re-run several times in one kernel, so the notebook is not a clean sequential pass (outputs identical).

**Conformal step.** Split conformal prediction ([Lei et al. 2018](https://doi.org/10.1080/01621459.2017.1307116), not read in full; [Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101), not read in full) with the absolute residual |τ − prediction| on the calibration set, Mondrian by N, level 0.95, clipped to [0,1] (method C1). Conformalised quantile regression ([Romano et al. 2019](https://arxiv.org/abs/1905.03222), arXiv version, not read in full) was run as an [Exploratory] variant (C2). Conformal coverage is marginal and holds under exchangeability of calibration and test data; the finite-sample impossibility of distribution-free conditional coverage is discussed by [Barber et al. (2020/2021)](https://doi.org/10.1093/imaiai/iaaa017) (not read in full), and methods for covariate shift exist ([Tibshirani et al. 2019](https://arxiv.org/abs/1904.06019), arXiv version, not read in full) but were not used.

**Baselines.** B1: the stored RQ1 replica-bootstrap interval; B2: the same conformal step applied around each classical estimator; CONST: a constant prediction with the same conformal step. Uncalibrated variants U1 (RF spread) and U2 serve as references.

**Tests.** Test A (RQ1-like data, S0 models), Test B (in-design fresh draws, S0), Test C (matched prior for S1; shifted prior for S0), leave-one-generator-out (LOGO; all N, held-out generator) and a breakdown by true-τ bin. Pre-set success rules [Planned], evaluated for each model: (i) Test B coverage within 0.93 to 0.97 at every N; (ii) no generator slice of Test B below 0.85; (iii) mean absolute error (MAE) on Test A at least 10 % lower than that of the best classical estimator at N = 5 and N = 10 (otherwise the machine-learning claim is dropped and only the conformal step around classical estimators is reported as useful). Failure of any rule is reported as observed.

**MD diagnostics (development data only, no accuracy claim).** D1: a classifier separating synthetic from MD feature vectors (AUC against a permutation null; the vectors share runs); D2: nearest-neighbour percentile of MD vectors within synthetic training data; D3: model predictions on the Flex20 and Stiff20 curves against estimator values; D4: feature ranges, including the noise score; D5: leave-one-run-out spread of S1 predictions.

**Software.** Models were trained on Kaggle in Notebook 1 (run by the authors; returned as `ML_RESULTS_RETURN.zip`). Frozen-configuration hash (`FROZEN_CONFIG.json`) 448c4171304e7c05; selected-models hash 8021c48ef6eb64e6. The library versions and hardware used on Kaggle were not recorded in the files we hold.

### 3.7 Application of the frozen models to Option B (Notebook 2) [Planned, descriptive]

Notebook 2 applied the four frozen models (RF and XGBoost, S0 and S1) and their frozen conformal quantiles, unchanged, to the Option B curves, using the *same* 600 subset indices as the classical analysis (the stream `default_rng([20261215, N, 1])`; the 600 ML test indices were checked to be identical to the classical ones). For each subset the model predicts τ from the test mean curve, the interval is the C1 interval, and the reference is the model's own prediction on the mean curve of the complement (N feature set to the largest trained value, 20). Intervals and coverage are in LJ units, each curve using its own temperature window (about 0.97 LJ wide, from the ratio of the reported width in LJ and as a fraction of the window). No noise-conditional recalibration was added, because it would have been tuned after the audit and would need new frozen models.

**Integrity checks before the held-out curves were read.** All eight model files (RF and XGBoost, S0 and S1, plus quantile files) matched the audited hashes except the conformal-state container (`conformal_state.npz`), whose byte hash differs from the audited one by 20 bytes of container metadata; the 16 conformal quantiles recomputed from its saved residuals equal the audited values (maximum difference 5.55 × 10^-17), and the XGBoost best iterations (1514, 564) match. `FROZEN_CONFIG.json`, supplied afterwards, is byte-identical to the audited one (448c4171304e7c05). A log line of Notebook 2 stated that the configuration hash was equal; that line was a logging error, since the file was not among the Kaggle inputs and the hash was not checked there. Byte-level verification of the supplied file subsequently closed the gap, and the line is recorded here as a **[Deviation]** in the notebook's reporting, not in the result.

### 3.8 Data and reproducibility

All analyses of this paper use existing outputs; the writing of this manuscript involved no new simulation, no retraining, no recalibration and no access to held-out data beyond the returned Option B outputs. Figures are drawn with Python and matplotlib. Software versions for the RQ1 and Flex20/Stiff20 analyses (NumPy, SciPy, pandas) and the RQ1 hardware are not recorded and are to be supplied by the authors; the Python version recorded for the RQ1 session is 3.13.18.


## 4. Results

Each subsection names its authoritative source files (all in the project folder; see `Manuscript_Audit_and_Changelog.md` for the number checks). Tg of the MD models is in LJ reduced units; Tg, errors and widths of synthetic and ML-on-synthetic results are in kelvin unless stated.

### 4.1 RQ1: coverage and error of the replica bootstrap on synthetic curves [Planned]

*Source: `v02_out/replica_coverage_raw.csv` and `replica_point_raw.csv`, recomputed in `Phase3_RQ1_Methods/tables/T1, T3, T4, T5`.*

The nominal 95 % replica-bootstrap interval did not reach 0.95 for any retained estimator at any N (Table 3, Figure 1a). Pooled over the ten coverage conditions, coverage was 0.61 to 0.68 at N = 3, 0.72 to 0.7875 at N = 5, 0.7525 to 0.815 at N = 10 and 0.775 to 0.7825 at N = 20 (400 data sets per cell; the standard error of each value is about 0.02). Coverage rose from N = 3 to N = 10 but changed little between N = 10 (0.7525 to 0.815) and N = 20 (0.775 to 0.7825); we do not claim a limit. By the pre-set thresholds all values are under-coverage (below 0.90). The mean interval width fell from 12.6 to 39.4 K (N = 3) to 6.8 to 20.1 K (N = 20), while the RMSE fell from 6.3 to 16.7 K to 4.0 to 9.2 K. The mean error was negative for all 16 estimator-by-N cells (−3.15 to −1.13 K), i.e. estimates tended to lie below the true Tg. At N = 20 the true Tg lay above the upper end of the interval in 0.160 to 0.1775 of data sets and below the lower end in 0.0475 to 0.060, so misses were mostly one-sided.

| N | Estimator | Coverage [Wilson 95 %] | Mean width (K) | RMSE (K) | Mean error (K) |
|---|---|---|---|---|---|
| 3 | Bilinear (outer 25 %) | 0.6800 [0.633, 0.724] | 39.4 | 16.7 | -3.15 |
| 3 | Change-point (1) | 0.6100 [0.561, 0.657] | 12.6 | 6.3 | -1.13 |
| 3 | Hyperbola | 0.6175 [0.569, 0.664] | 14.8 | 6.8 | -1.64 |
| 3 | Logistic | 0.6250 [0.577, 0.671] | 16.0 | 7.4 | -1.71 |
| 5 | Bilinear (outer 25 %) | 0.7875 [0.745, 0.825] | 36.2 | 13.1 | -2.22 |
| 5 | Change-point (1) | 0.7400 [0.695, 0.781] | 11.9 | 5.0 | -1.22 |
| 5 | Hyperbola | 0.7200 [0.674, 0.762] | 13.3 | 5.4 | -1.48 |
| 5 | Logistic | 0.7400 [0.695, 0.781] | 14.5 | 5.6 | -1.45 |
| 10 | Bilinear (outer 25 %) | 0.8150 [0.774, 0.850] | 27.7 | 10.9 | -2.76 |
| 10 | Change-point (1) | 0.7525 [0.708, 0.792] | 9.1 | 4.5 | -1.29 |
| 10 | Hyperbola | 0.7825 [0.739, 0.820] | 9.7 | 4.9 | -1.57 |
| 10 | Logistic | 0.7875 [0.745, 0.825] | 10.2 | 5.3 | -1.59 |
| 20 | Bilinear (outer 25 %) | 0.7825 [0.739, 0.820] | 20.1 | 9.2 | -2.61 |
| 20 | Change-point (1) | 0.7800 [0.737, 0.818] | 6.8 | 4.0 | -1.24 |
| 20 | Hyperbola | 0.7825 [0.739, 0.820] | 6.9 | 4.4 | -1.59 |
| 20 | Logistic | 0.7750 [0.732, 0.813] | 7.3 | 4.8 | -1.54 |

*Table 3. Coverage of the true Tg by the nominal 95 % replica-bootstrap interval (Wilson 95 % interval of the coverage in brackets), mean interval width and RMSE, by number of replicas and estimator (400 data sets per cell for coverage and width, 1,500 for RMSE).*

![Figure 1](figures/Fig1_RQ1_coverage_and_error_vs_replicas.png)

*Figure 1. Coverage and point error against the number of replicas in the synthetic benchmark. (a) Share of synthetic data sets whose nominal 95 % replica-bootstrap interval (B = 100) contained the true Tg; 400 data sets per replica count and estimator; bars are Wilson 95 % intervals; the dotted line is the nominal level. (b) RMSE of the Tg estimate, 1,500 data sets per replica count and estimator. [Planned]*

**Breakdown by condition [Exploratory].** One condition, the kink generator at W = 30 K (glass-side slope changing sign 125 K below Tg), stands out: coverage 0.025 to 0.30 over estimators and N, mean error −10.2 to −22.6 K, and at N = 20 a mean error (−11.0 to −22.1 K) larger than the mean interval width (6.5 to 13.0 K). The other nine conditions have per-cell coverage between 0.45 and 1.00 (40 data sets per cell). Without kink-30 the pooled coverage was 0.656 to 0.722 (N = 3), 0.789 to 0.844 (N = 5), 0.831 to 0.889 (N = 10) and 0.858 to 0.867 (N = 20), still below 0.95 at every N and estimator. The pooled values remain the primary result; the kink condition is outside the range for which the true-Tg definition was written (its glass-side branch is not straight and is non-monotonic in about four of five draws) and the sensitivity is exploratory (Figure S1). The two matched estimator-generator pairs (hyperbola with hyperbolic, logistic with logistic) are partly a test of a correctly specified model; we make no ranking claim for the estimators on coverage. In the paired noise check, temperature-scaled noise raised the pooled RMSE of all four retained estimators (for example hyperbola 10.3 to 12.7 K, logistic 10.9 to 13.1 K, change-point 7.50 to 7.58 K, bilinear 22.9 to 27.6 K) [Exploratory].

### 4.2 RQ2, Flex20: cooling rate, estimator and fit window

*Source: `kg_all_curves_four_rates.csv` and the analysis outputs of `kg_rate_analysis.py` (Phase 8 working copy of the Results draft).*

**Checks [Check; Screening, post hoc].** All 36 runs finished without missing values. The number density at the last cooling point lay between 1.069 and 1.070 at the fastest rate and between 1.070 and 1.072 at the slowest (means 1.0691, 1.0695, 1.0705, 1.0708). The largest step of the 9-point rolling mean of density was 0.0029 or less in every run, a weak screen that excludes only jumps above about 0.026. All 36 end-of-cooling snapshots passed the post hoc structure screen (PASS/FAIL output only; metric values are not in our files). Neither screen shows that the melts are free of order.

**Tg by estimator and rate [Planned, descriptive for 1e-3 and 5e-4; Exploratory for 2e-4, 1e-4].** For every estimator the mean-curve Tg at the slowest rate was lower than at the fastest (Table 4, Figure 2). At each rate the four estimators spanned 0.031 to 0.035, much more than the half-width of the nominal replica interval (0.005 to 0.009, mean over estimators; Table 6).

| Estimator | 1e-3 (10 runs) | 5e-4 (10 runs) | 2e-4 (10 runs) | 1e-4 (6 runs) |
|---|---|---|---|---|
| Bilinear (outer 25 %) | 0.387 [0.371, 0.407] | 0.384 [0.366, 0.399] | 0.379 [0.371, 0.385] | 0.374 [0.366, 0.381] |
| Change-point (1) | 0.421 [0.417, 0.425] | 0.415 [0.412, 0.420] | 0.409 [0.406, 0.412] | 0.409 [0.406, 0.412] |
| Hyperbola | 0.416 [0.411, 0.422] | 0.411 [0.407, 0.414] | 0.407 [0.404, 0.411] | 0.408 [0.405, 0.411] |
| Logistic | 0.407 [0.398, 0.415] | 0.403 [0.397, 0.407] | 0.398 [0.393, 0.403] | 0.399 [0.392, 0.404] |

*Table 4. Flex20: Tg of the mean curve (LJ reduced units) with the nominal 95 % replica-bootstrap interval, by estimator and cooling rate.*

![Figure 2](figures/Fig2_flex20_four_rates.png)

*Figure 2. Cooling-rate effect on the Flex20 mean-curve Tg (LJ units). (a) Tg of the mean curve per estimator and rate (1e-4: 6 runs); diamonds, mean-curve Tg; bars, nominal 95 % intervals from 300 resamples of the runs; small points, single runs. (b) Tg(1e-3) minus Tg(slower rate); the grey bar is the range of the four estimators at 1e-3 and is a scale, not an interval. [Planned, descriptive; Exploratory for the slower rates]*

**Cooling-rate dependence [Exploratory].** Over one decade of rate (1e-3 to 1e-4) the mean-curve Tg was lower by 0.013 (bilinear), 0.012 (change-point), 0.008 (hyperbola) and 0.008 (logistic) (Table 5). The nominal 95 % interval of this difference excluded zero for the change-point and hyperbolic estimators and included zero for the bilinear and logistic estimators; the slope against log10(rate) behaved identically. We therefore describe a consistent direction of the point estimates, with a nominal interval that excludes zero for two of four estimators. The decade shift is of the same size as the nominal half-width at the fastest rate (0.009). Between 2e-4 and 1e-4 the change was +0.005, 0.000, −0.001 and −0.001; these data cannot distinguish a levelling-off from a continued slow decrease and we claim neither. With four rates we cannot tell whether Tg is linear in log rate.

| Estimator | 1e-3 minus 5e-4 | 1e-3 minus 2e-4 | 1e-3 minus 1e-4 | Slope per decade of rate | Tg(2e-4) minus Tg(1e-4) |
|---|---|---|---|---|---|
| Bilinear (outer 25 %) | 0.004 [-0.019, 0.031] | 0.009 [-0.009, 0.031] | 0.013 [-0.005, 0.037] | 0.013 [-0.003, 0.034] | +0.005 |
| Change-point (1) | 0.006 [0.000, 0.012] | 0.012 [0.007, 0.018] | 0.012 [0.007, 0.018] | 0.012 [0.008, 0.018] | -0.000 |
| Hyperbola | 0.006 [-0.001, 0.013] | 0.009 [0.002, 0.016] | 0.008 [0.001, 0.015] | 0.008 [0.002, 0.014] | -0.001 |
| Logistic | 0.003 [-0.005, 0.014] | 0.009 [-0.002, 0.020] | 0.008 [-0.003, 0.019] | 0.009 [-0.001, 0.019] | -0.001 |

*Table 5. Flex20: shift of the mean-curve Tg relative to 1e-3, slope per decade of rate and change between the two slowest rates, with nominal 95 % intervals. [Exploratory]*

**Replica noise against estimator choice [Planned, descriptive; ratios and the SD trend Exploratory].** At 1e-3 the estimator range was 2.5 to 4.3 times the 1e-3 to 1e-4 shift of the individual estimators. The scatter of single-run Tg fell as cooling slowed (mean SD 0.016, 0.012, 0.008, 0.007); we did not investigate why, and the 1e-4 value rests on six runs.

| Rate | Range of the 4 estimators | Mean half-width of the nominal 95 % interval (replica bootstrap) | Mean single-run SD |
|---|---|---|---|
| 1e-3 | 0.034 | 0.009 | 0.016 |
| 5e-4 | 0.032 | 0.007 | 0.012 |
| 2e-4 | 0.031 | 0.005 | 0.008 |
| 1e-4 | 0.035 | 0.005 | 0.007 |

*Table 6. Flex20: sources of variation at each rate (LJ units): range of mean-curve Tg over the four estimators, mean half-width of the nominal 95 % interval and mean single-run SD.*

**Fit-window sensitivity [Planned; per-window comparisons Planned, descriptive; single-run part Exploratory].** The 12-window range of the mean-curve Tg was 0.028 to 0.079 at 1e-3 and 0.020 to 0.068 at 1e-4 (Table 7, Figure 3), i.e. 2.4 to 10.1 and 1.9 to 8.7 times the decade shift of the same estimator. Within this window grid, the choice of window moved Tg by more than one decade of cooling rate did; the range is a maximum minus a minimum and the grid contains narrow windows that a careful analyst might not choose. The range was smaller at 1e-4 for every estimator (by 0.005 to 0.015), but the nominal interval of the difference included zero for all four, so by the rule written in advance we do not report a difference in window sensitivity between the rates. The shift between the rates was positive in all 48 estimator-window combinations (point estimates; size 0.003 to 0.047). Single-run window ranges, an exploratory analysis, were larger at 1e-3 for all four estimators (nominal interval excluding zero for bilinear and logistic), which cannot separate window sensitivity from noise (Figure S4 and Supplement). For the bilinear estimator two of ten runs at 1e-3 failed in some windows and their ranges come from fewer windows.

| Estimator | Range 1e-3 (10 runs) | Range 1e-4 (6 runs) | Difference 1e-3 minus 1e-4 | Nominal interval excludes 0 |
|---|---|---|---|---|
| Bilinear (outer 25 %) | 0.046 [0.031, 0.090] | 0.030 [0.026, 0.053] | 0.015 [-0.010, 0.057] | no |
| Change-point (1) | 0.028 [0.020, 0.035] | 0.023 [0.018, 0.029] | 0.005 [-0.004, 0.014] | no |
| Hyperbola | 0.028 [0.021, 0.034] | 0.020 [0.016, 0.026] | 0.008 [-0.001, 0.015] | no |
| Logistic | 0.079 [0.049, 0.103] | 0.068 [0.062, 0.080] | 0.011 [-0.021, 0.036] | no |

*Table 7. Flex20: range of the mean-curve Tg over the 12 fit windows (LJ units) at 1e-3 (10 runs) and 1e-4 (6 runs), with nominal 95 % intervals and the difference between rates.*

![Figure 3](figures/Fig3_flex20_window_two_rates.png)

*Figure 3. Sensitivity of the Flex20 mean-curve Tg to the fit window. (a) Tg for the full curve and 12 windows at 1e-3 and 1e-4; bars, nominal 95 % intervals. (b) Range over the 12 windows with nominal intervals. (c) Difference of the window range between rates: filled, mean-curve analysis [Planned]; hollow, mean single-run range [Exploratory]. Windows are fixed in absolute reduced temperature.*

**Limits [Deviation items included].** Intervals are nominal, from 6 to 10 replicas, and the RQ1 benchmark shows that such intervals covered a known Tg in only about 0.78 of cases at N = 20; the nominal intervals here may therefore be too narrow. Two estimators were dropped after the first results (Section 3.2). The four-rate analysis is exploratory. No plateau, functional form or estimator accuracy can be claimed because the true Tg is unknown.

### 4.3 RQ2, Stiff20: agreement with the Flex20 pattern

*Source: `stiff20_analysis_out`, `stiff20_R1_R5_evaluation.csv`; Amendments A4 to A8 of `analysis_plan.md`.*

**Screening [Planned; Check].** All 30 runs finished at the first attempt and passed C1 to C3; none was flagged, so the sensitivity analysis without flagged runs is identical to the primary analysis (Figure S3). A pass means that no density jump above the limit for the rate and no structure above the limits was found.

**Cooling rate (R1).** For all four estimators Tg at 1e-4 was lower than at 1e-3 (Table 8, Figure 5a): by 0.0194 (bilinear), 0.0171 (change-point), 0.0021 (hyperbola) and 0.0014 (logistic) (Table 9). The nominal interval excluded zero for the change-point estimator only (Flex20: two estimators). For the hyperbola and logistic estimators the shift is close to zero against half-widths of 0.012 and 0.013, and their Tg at 2e-4 was slightly above that at 1e-3, so for these two the data show no decrease beyond the sign. R1 agrees with the Flex20 reference by sign only. Stiff20 Tg was 0.039 to 0.056 higher than Flex20 at 1e-3 and 1e-4 (0.0389 to 0.0600 over all twelve cells); because the models differ and Tg is in reduced units, we do not interpret this difference.

| Estimator | 1e-3 | 2e-4 | 1e-4 |
|---|---|---|---|
| Bilinear (outer 25 %) | 0.442 [0.423, 0.458] | 0.432 [0.424, 0.440] | 0.422 [0.413, 0.432] |
| Change-point (1) | 0.474 [0.466, 0.481] | 0.462 [0.458, 0.467] | 0.457 [0.455, 0.460] |
| Hyperbola | 0.455 [0.444, 0.467] | 0.456 [0.452, 0.460] | 0.453 [0.450, 0.456] |
| Logistic | 0.457 [0.443, 0.468] | 0.458 [0.454, 0.462] | 0.455 [0.452, 0.458] |

*Table 8. Stiff20: Tg of the mean curve (LJ units) with nominal 95 % intervals over 10 replicas.*

| Estimator | 1e-3 minus 2e-4 | 1e-3 minus 1e-4 | Slope per decade of rate | flex20, 1e-3 minus 1e-4 |
|---|---|---|---|---|
| Bilinear (outer 25 %) | 0.0103 [-0.0111, 0.0276] | 0.0194 [-0.0022, 0.0375] | 0.0185 [-0.0040, 0.0382] | 0.0133 [-0.0047, 0.0374] |
| Change-point (1) | 0.0123 [0.0026, 0.0209] | 0.0171 [0.0079, 0.0254] | 0.0172 [0.0079, 0.0257] | 0.0118 [0.0070, 0.0179] |
| Hyperbola | -0.0005 [-0.0123, 0.0120] | 0.0021 [-0.0099, 0.0144] | 0.0016 [-0.0109, 0.0146] | 0.0083 [0.0015, 0.0149] |
| Logistic | -0.0015 [-0.0159, 0.0095] | 0.0014 [-0.0133, 0.0132] | 0.0008 [-0.0145, 0.0129] | 0.0078 [-0.0031, 0.0193] |

*Table 9. Stiff20: shift relative to 1e-3, slope per decade (three points, not a fit of a law) and the Flex20 shift for comparison. Flex20 has 6 runs at 1e-4.*

![Figure 4](figures/Fig4_stiff20_curves.png)

*Figure 4. Simulated density-temperature curves of Stiff20. (a) Thin lines, the 30 runs (each averaged to 400 points); thick lines, means of the 10 runs at each rate (LJ units). (b) The transition region with the 10 runs at 1e-3.*

![Figure 5](figures/Fig5_stiff20_rate_effect.png)

*Figure 5. Effect of cooling rate on the mean-curve Tg (LJ units). (a) Stiff20, four estimators; bars, nominal 95 % replica-bootstrap intervals; small points, single runs. (b) Shift between 1e-3 and 1e-4 for Stiff20 (filled; 10 runs per rate) and Flex20 (open; 10 and 6 runs). Values above 0 mean a lower Tg at the slower rate.*

**Estimator choice and noise (R2).** The four estimators spanned 0.030 to 0.035 at every rate, 2.7, 5.9 and 7.9 times the mean half-width of the nominal interval at 1e-3, 2e-4 and 1e-4 (Table 10). The ratios of the estimator range at 1e-3 (0.032) to each estimator's shift were 1.68, 1.90, 15.78 and 23.59: none below 1, but the two estimators with the largest shifts lie just under the limit of 2 required for agreement, and the two large ratios come from shifts near zero. R2 is inconclusive.

| Rate | Range of the 4 estimators | Mean half-width of the nominal 95 % interval (replica bootstrap) | Mean single-run SD |
|---|---|---|---|
| 1e-3 | 0.032 | 0.012 | 0.022 |
| 2e-4 | 0.030 | 0.005 | 0.010 |
| 1e-4 | 0.035 | 0.004 | 0.008 |

*Table 10. Stiff20: sources of variation at each rate (LJ units).*

**Fit window (R3 to R5).** The window range was larger than the full-curve shift in 8 of 8 comparisons (1.14 to 18.8 times; R3 agrees), by point estimates; the nominal intervals of range and shift overlap in 5 of the 8 comparisons, so R3 compares point estimates. The nominal interval of the difference of window ranges between 1e-3 and 1e-4 excluded zero for the change-point and hyperbola estimators, both with the larger range at 1e-3, so by the pre-set rule (two or more estimators different with the same sign) R4 disagrees with Flex20, where none of four differed. The range is a maximum minus a minimum and grows with noise, and the noise is larger at 1e-3, so this cannot separate a rate-dependent window sensitivity from a noise effect; Flex20 has six runs at 1e-4 and Stiff20 ten. The shift was positive in 43 of 48 estimator-window cells (R5 inconclusive; the five exceptions all concern hyperbola and logistic without a cold-end limit). The exploratory single-run window range was larger at 1e-3 for all four estimators, with the nominal interval excluding zero for all four (Flex20: two) [Exploratory].

| Estimator | Range at 1e-3 | Range at 1e-4 | Difference 1e-3 minus 1e-4 | Nominal interval excludes 0 | Range at 1e-3 / shift | Range at 1e-4 / shift |
|---|---|---|---|---|---|---|
| Bilinear (outer 25 %) | 0.038 [0.032, 0.071] | 0.031 [0.023, 0.047] | 0.0071 [-0.0057, 0.0371] | no | 2.0 | 1.6 |
| Change-point (1) | 0.031 [0.026, 0.042] | 0.019 [0.016, 0.024] | 0.0120 [0.0053, 0.0225] | yes | 1.8 | 1.1 |
| Hyperbola | 0.030 [0.020, 0.045] | 0.016 [0.012, 0.021] | 0.0141 [0.0030, 0.0287] | yes | 14.7 | 7.9 |
| Logistic | 0.026 [0.012, 0.043] | 0.026 [0.018, 0.035] | -0.0001 [-0.0168, 0.0179] | no | 18.8 | 18.8 |

*Table 11. Stiff20: range of the mean-curve Tg over the 12 fit windows (LJ units), the difference between rates and each range divided by the full-curve shift.*

![Figure 6](figures/Fig6_stiff20_window_sensitivity.png)

*Figure 6. Fit-window sensitivity. (a) Stiff20: window range at 1e-3 and 1e-4 and the full-curve shift. (b) Difference of the window range between rates, Stiff20 (filled) and Flex20 (open). The range is a maximum minus a minimum and increases with noise.*

![Figure 7](figures/Fig7_window_shift_heatmaps.png)

*Figure 7. Shift of the mean-curve Tg between 1e-3 and 1e-4 per fit window and estimator, (a) Stiff20, (b) Flex20; point estimates, no intervals. Outlined cells are not above zero.*

**Summary of the pre-set criteria.** Two of the five criteria agree (R1, R3), one disagrees (R4) and two are inconclusive (R2, R5); R1 agrees by sign only. We form no combined verdict and do not describe the outcome as a replication of the Flex20 pattern.

| Criterion | Quantity | flex20 (reference) | stiff20 | Outcome |
|---|---|---|---|---|
| R1 | Sign of Tg(1e-3) minus Tg(1e-4), full curve, four estimators | all four positive (0.013, 0.012, 0.008, 0.008) | all four positive (0.0194, 0.0171, 0.0021, 0.0014); nominal interval excludes 0 for change-point only | **agree** |
| R2 | Estimator range at 1e-3 divided by each estimator's shift (agree: at least 2 for all four; disagree: below 1 for at least one) | 2.5 to 4.3 | 1.68, 1.90, 15.78, 23.59 (none below 1; two below 2) | **inconclusive** |
| R3 | 12-window range larger than the full-curve shift (4 estimators x 2 rates) | larger in 8 of 8 (1.9 to 10.1 times) | larger in 8 of 8 (1.14 to 18.8 times) | **agree** |
| R4 | Window range different between rates (nominal interval of the difference excludes 0) | 0 of 4 estimators | 2 of 4 estimators (change-point, hyperbola; range larger at 1e-3 for both) | **disagree** |
| R5 | Sign of the 1e-3 minus 1e-4 shift in 12 windows x 4 estimators | 48 of 48 positive | 43 of 48 positive | **inconclusive** |

*Table 12. Criteria R1 to R5 (fixed before the Stiff20 runs), Flex20 reference values and Stiff20 values. Each criterion is reported on its own.*

![Figure 8](figures/Fig8_R1_R5_summary.png)

*Figure 8. Outcome of the five criteria fixed before the Stiff20 data were produced; no overall verdict is formed.*

### 4.4 Option B: classical bootstrap coverage on held-out Flex20 replicas [Planned, descriptive]

*Source: `Phase13_ML_OptionB/returned/optionB_out/subset_results_primary.csv`, `coverage_summary.csv`, `decision.txt`; `frozen_check.txt` ("frozen files ok").*

**Integrity.** 100 of 100 runs passed the integrity and structure checks, no run was flagged, all 600 primary test sets were valid and every one used all 300 bootstrap draws (analysis environment in Section 3.5).

**Coverage of the large-ensemble reference.** The nominal 95 % intervals contained the estimator's own large-ensemble Tg in 0.725 to 0.765 of subsets at N = 3, 0.790 to 0.800 at N = 5 and 0.830 to 0.900 at N = 10 (200 subsets per cell; Table 13, Figure 11a). The plain-mean toy reference covered 0.7275, 0.8233 and 0.8731. The gaps (toy minus observed; bilinear, change-point, hyperbola, logistic) were +0.0025, −0.0375, −0.0275, +0.0025 at N = 3, +0.0283, +0.0233, +0.0333, +0.0333 at N = 5 and −0.0169, +0.0431, −0.0269, −0.0269 at N = 10. All gaps at N = 5 and N = 10 are below 0.05, so by the frozen rule the verdict is **DOES NOT TRANSFER** (descriptive). The conservative Wilson intervals are very wide (effective sample size 10 to 33). The mean test-minus-reference difference was close to zero (|difference| ≤ 0.0022) and misses above and below the interval were of the same order, without a consistent side.

| N | Estimator | Subsets | Coverage | Conservative Wilson 95 % | Mean width (LJ) | Toy reference coverage | Gap |
|---|---|---|---|---|---|---|---|
| 3 | Bilinear (outer 25 %) | 200 | 0.725 | [0.555, 0.848] | 0.0563 | 0.7275 | +0.0025 |
| 3 | Change-point (1) | 200 | 0.765 | [0.598, 0.877] | 0.0135 | 0.7275 | -0.0375 |
| 3 | Hyperbola | 200 | 0.755 | [0.587, 0.870] | 0.0144 | 0.7275 | -0.0275 |
| 3 | Logistic | 200 | 0.725 | [0.555, 0.848] | 0.0241 | 0.7275 | +0.0025 |
| 5 | Bilinear (outer 25 %) | 200 | 0.795 | [0.579, 0.916] | 0.0474 | 0.8233 | +0.0283 |
| 5 | Change-point (1) | 200 | 0.800 | [0.584, 0.919] | 0.0121 | 0.8233 | +0.0233 |
| 5 | Hyperbola | 200 | 0.790 | [0.573, 0.913] | 0.0128 | 0.8233 | +0.0333 |
| 5 | Logistic | 200 | 0.790 | [0.573, 0.913] | 0.0204 | 0.8233 | +0.0333 |
| 10 | Bilinear (outer 25 %) | 200 | 0.890 | [0.585, 0.979] | 0.0371 | 0.8731 | -0.0169 |
| 10 | Change-point (1) | 200 | 0.830 | [0.520, 0.956] | 0.0092 | 0.8731 | +0.0431 |
| 10 | Hyperbola | 200 | 0.900 | [0.596, 0.982] | 0.0098 | 0.8731 | -0.0269 |
| 10 | Logistic | 200 | 0.900 | [0.596, 0.982] | 0.0153 | 0.8731 | -0.0269 |

*Table 13. Option B, classical estimators (primary design, 200 subsets per cell): coverage of the estimator's own large-ensemble Tg with conservative Wilson 95 % intervals, mean interval width (LJ units) and the gap to the plain-mean toy reference. Gap = toy minus observed.*

**What this does and does not say.** The comparison is against each estimator's large-ensemble value, not against a true Tg. "Does not transfer" means that the pre-set rule found no distinct additional under-coverage beyond what a plain-mean reference with the same reference size shows; it is not evidence that the intervals are calibrated for the true Tg, and the benchmark of Section 4.1 remains the only place where that was tested. The classical large-ensemble references (LJ) were 0.3967 (bilinear), 0.4235 (change-point), 0.4178 (hyperbola) and 0.4128 (logistic). The result applies to Flex20 at rate 1e-3 only and must not be extended to other models or rates.

### 4.5 RQ3: machine learning and conformal intervals on synthetic data

*Source: `Phase12_ML_Audit/returned/ML_RESULTS/` (`metrics_long.csv`, `success_criteria.json`, `logo_metrics.csv`, `d1` to `d5` files), `ML_Audit_Report.md`.*

**Marginal coverage depends on the match between calibration and test data.** Models trained and calibrated on the widened prior (S1) reached coverage of 0.946, 0.951, 0.958 and 0.943 (RF) and 0.942, 0.952, 0.955 and 0.940 (XGBoost) at N = 3, 5, 10 and 20 on the matched-prior Test C, inside the pre-set band of 0.93 to 0.97 (Table 14, Figure 9a). The S0 models, evaluated on RQ1-like data (Tests A and B), covered 0.998 to 1.000: over-coverage. Success rule (i), Test B coverage within 0.93 to 0.97 at every N, was therefore not met by any model, including H1 as written (S0 and S1 models both gave 0.998 to 1.000 on Test B); rule (ii) was met (smallest generator slice on Test B 0.993 to 1.0, against a floor of 0.85); rule (iii) was met only by the S0 models (MAE gain over the best classical estimator on Test A at N = 5 and N = 10: RF S0 +25.6 % and +42.3 %, XGBoost S0 +24.1 % and +32.8 %; RF S1 +2.1 % and +14.7 %; XGBoost S1 −21.9 % and −28.6 %). Not all three rules were met by any model. The over-coverage is most likely due to the calibration set (this was not tested): it was drawn on the broad grid (σ up to 0.008 g cm^-3, ΔT up to 20 K) and Mondrian by N only, so the residual quantile reflects harder conditions than the RQ1 test conditions (σ = 0.003, ΔT = 10 K); matched or noise-conditional calibration was planned as an exploratory variant but was not implemented.

| Test set | Model | N = 3 | N = 5 | N = 10 | N = 20 |
|---|---|---|---|---|---|
| Test A (RQ1-like) | RF S0 | 0.998 (38) | 1.000 (30) | 1.000 (22) | 1.000 (17) |
| Test A (RQ1-like) | XGB S0 | 0.998 (38) | 1.000 (31) | 1.000 (22) | 1.000 (17) |
| Test A (RQ1-like) | RF S1 | 1.000 (120) | 1.000 (91) | 1.000 (69) | 1.000 (42) |
| Test A (RQ1-like) | XGB S1 | 1.000 (116) | 1.000 (91) | 1.000 (71) | 1.000 (50) |
| Test B (in-design) | RF S0 | 0.999 (38) | 0.999 (30) | 1.000 (22) | 1.000 (17) |
| Test B (in-design) | XGB S0 | 0.998 (38) | 1.000 (31) | 1.000 (22) | 1.000 (17) |
| Test B (in-design) | RF S1 | 1.000 (120) | 1.000 (91) | 1.000 (69) | 1.000 (42) |
| Test B (in-design) | XGB S1 | 1.000 (116) | 1.000 (91) | 1.000 (71) | 1.000 (50) |
| Test C (widened prior) | RF S0 | 0.379 (38) | 0.345 (30) | 0.294 (22) | 0.230 (17) |
| Test C (widened prior) | XGB S0 | 0.408 (38) | 0.367 (31) | 0.294 (22) | 0.222 (17) |
| Test C (widened prior) | RF S1 | 0.947 (118) | 0.951 (90) | 0.959 (69) | 0.943 (42) |
| Test C (widened prior) | XGB S1 | 0.943 (114) | 0.952 (90) | 0.955 (71) | 0.941 (50) |

*Table 14. Coverage (mean interval width in K in brackets) of the true Tg by split-conformal intervals (C1), by test set, model and number of replicas. Test A: regenerated RQ1 coverage sets (400 per N); Test B: in-design fresh draws; Test C: widened-prior draws (matched for S1, shifted for S0) (2,000 per N).*

**The conformal step, not the model, produces most of the coverage gain.** On Test A the stored RQ1 bootstrap intervals (B1) covered 0.610 to 0.680 (N = 3), 0.720 to 0.788 (N = 5), 0.752 to 0.815 (N = 10) and 0.775 to 0.782 (N = 20), whereas the same conformal step applied around each classical estimator (B2) covered 0.9475 to 1.0 (Table 15). So the gain over the bootstrap in coverage is produced by calibration, not by machine learning; the ML-specific gains are narrower intervals and lower error. RF S0 and XGBoost S0 intervals were 37.9/30.1/22.3/16.8 K and 38.0/30.9/22.4/16.9 K wide at N = 3, 5, 10 and 20, against 51.8/36.9/30.5/23.5 K for the narrowest B2 interval (change-point; 18 to 29 % narrower than the narrowest B2 interval at each N within this prior; hyperbola 61.6/44.4/32.1/27.2, logistic 63.9/47.3/36.5/27.8 and bilinear 161/116/82.8/60.5 K); MAE was 3.74/2.91/1.90/1.48 K (RF S0) and 3.90/2.97/2.21/1.66 K (XGBoost S0) against 4.98/3.91/3.29/2.75 K for the best classical estimator (change-point). The bootstrap intervals of the best estimator were narrower still (change-point: 12.6/11.9/9.1/6.8 K) but with coverage 0.61 to 0.78. A constant prediction with the same conformal step covered 0.945 to 0.958 at a width of about 88 K, which marks the floor of what an uninformative interval achieves. These advantages hold inside the S0 prior; Figure 9.

| Method | N = 3 | N = 5 | N = 10 | N = 20 |
|---|---|---|---|---|
| Random forest S0, conformal (C1) | 0.998 / 37.9 / 3.73 | 1.000 / 30.1 / 2.91 | 1.000 / 22.3 / 1.90 | 1.000 / 16.8 / 1.48 |
| XGBoost S0, conformal (C1) | 0.998 / 38.0 / 3.90 | 1.000 / 30.9 / 2.97 | 1.000 / 22.4 / 2.21 | 1.000 / 16.9 / 1.66 |
| Bilinear (outer 25 %), stored bootstrap (B1) | 0.680 / 39.4 / 13.61 | 0.787 / 36.2 / 10.65 | 0.815 / 27.7 / 8.01 | 0.782 / 20.1 / 6.89 |
| Change-point (1), stored bootstrap (B1) | 0.610 / 12.6 / 4.98 | 0.740 / 11.9 / 3.91 | 0.752 / 9.1 / 3.29 | 0.780 / 6.8 / 2.75 |
| Hyperbola, stored bootstrap (B1) | 0.618 / 14.8 / 5.36 | 0.720 / 13.3 / 4.16 | 0.782 / 9.7 / 3.40 | 0.782 / 6.9 / 2.87 |
| Logistic, stored bootstrap (B1) | 0.625 / 16.0 / 5.38 | 0.740 / 14.5 / 4.29 | 0.787 / 10.2 / 3.52 | 0.775 / 7.3 / 3.08 |
| Bilinear (outer 25 %), conformal (B2) | 1.000 / 161.0 / 13.61 | 1.000 / 116.4 / 10.65 | 0.998 / 82.8 / 8.01 | 0.978 / 60.5 / 6.89 |
| Change-point (1), conformal (B2) | 1.000 / 51.8 / 4.98 | 0.995 / 36.9 / 3.91 | 0.968 / 30.5 / 3.29 | 0.958 / 23.5 / 2.75 |
| Hyperbola, conformal (B2) | 1.000 / 61.6 / 5.36 | 1.000 / 44.4 / 4.16 | 0.970 / 32.1 / 3.40 | 0.950 / 27.2 / 2.87 |
| Logistic, conformal (B2) | 0.995 / 63.9 / 5.38 | 0.995 / 47.3 / 4.29 | 0.975 / 36.5 / 3.52 | 0.948 / 27.8 / 3.08 |
| Constant prediction, conformal (CONST) | 0.945 / 88.3 / 23.40 | 0.948 / 88.3 / 23.58 | 0.955 / 88.0 / 22.89 | 0.958 / 87.1 / 22.47 |

*Table 15. Test A (regenerated RQ1 coverage sets, 400 per N): each cell gives coverage / mean width (K) / MAE (K). RF and XGBoost: S0 models with C1 conformal intervals. B1: stored replica-bootstrap interval; B2: the same conformal step around the classical estimator; CONST: constant prediction with the same conformal step.*

![Figure 9](figures/Fig9_ML_synthetic_coverage_width_error.png)

*Figure 9. Machine-learning conformal intervals on synthetic data. (a) Coverage of the true Tg: S0 models on RQ1-like data (Test A), S1 models on the matched prior and S0 models on the shifted prior (Test C); RF solid, XGBoost dashed; dotted line, nominal level. (b) Mean width on Test A (log scale) for the S0 RF with conformal interval, the change-point estimator with the same conformal step and the change-point stored bootstrap. (c) Mean absolute error of the S0 models and of the four classical estimators on Test A (log scale). 400 data sets per N.*

### 4.6 Distribution shift and the MD diagnostics

**Tg-position shift [Planned].** On Test C, whose Tg positions extend beyond the S0 training prior, the S0 models' coverage fell to 0.378, 0.345, 0.294 and 0.230 (RF) and 0.408, 0.367, 0.294 and 0.222 (XGBoost) at N = 3, 5, 10 and 20 (MAE about 37 to 40 K), supporting H3; by true-τ bin the RF S0 coverage was 0.000 for τ ≤ 0.2 and for τ > 0.8 and peaked in the central bins (Figure 10a). The S1 models restored coverage on this prior (0.864 to 0.983 across bins for RF), with wider intervals (RF S1: 118, 90, 69, 42 K; XGBoost S1: 114, 90, 71, 50 K) and MAE 15.3, 11.8, 8.3 and 6.4 K (RF). The conformal step applied around the classical estimators with S1 calibration covered 0.93 to 0.97 (wider: change-point 111, 101, 82, 55 K), and with S0 calibration 0.80 to 0.86, which shows that the shift hurts the conformal wrapper irrespective of the base model.

**Held-out generator [Planned].** In leave-one-generator-out tests (all N pooled, 1,532 to 1,674 curves per cell; Table 16, Figure 10b) the hyperbolic, logistic and Gompertz generators were covered at 0.946 to 1.000 by all four models. The kink generator was the worst held-out case: coverage 0.733 (RF S0), 0.820 (XGBoost S0), 0.898 (RF S1) and 0.888 (XGBoost S1), with large mean errors (+4.0 K for S0, −9.5 and −11.8 K for S1). The relaxation generator gave 0.881 to 0.926. Coverage that is marginal over generators therefore conceals conditional failures for generators that differ from the training families; marginal coverage does not imply coverage conditional on the generator, on the position of Tg or on the noise level.

| Held-out generator | RF S0 | XGBoost S0 | RF S1 | XGBoost S1 |
|---|---|---|---|---|
| Hyperbolic | 0.997 [0.993, 0.999] | 0.996 [0.992, 0.998] | 0.946 [0.934, 0.956] | 0.948 [0.936, 0.958] |
| Logistic | 1.000 [0.998, 1.000] | 1.000 [0.998, 1.000] | 0.953 [0.942, 0.963] | 0.950 [0.939, 0.960] |
| Gompertz | 1.000 [0.998, 1.000] | 0.999 [0.996, 1.000] | 0.952 [0.940, 0.961] | 0.952 [0.940, 0.961] |
| Kink, curved glass | 0.733 [0.711, 0.754] | 0.820 [0.800, 0.838] | 0.898 [0.882, 0.912] | 0.888 [0.872, 0.903] |
| Relaxation | 0.881 [0.864, 0.896] | 0.890 [0.873, 0.904] | 0.924 [0.910, 0.937] | 0.926 [0.912, 0.938] |

*Table 16. Leave-one-generator-out coverage of the true Tg (95 % conformal intervals; Wilson 95 % interval in brackets), all N pooled. S0 models evaluated on Test B, S1 models on Test C.*

![Figure 10](figures/Fig10_ML_distribution_shift.png)

*Figure 10. Distribution shift. (a) Coverage of the random-forest S0 and S1 models on Test C by the true Tg position in the window (bin upper edge; shading, S0 training prior). (b) Leave-one-generator-out coverage, all N, Wilson 95 % bars. (c) Noise score of the S0 and S1 training data (thin line 1st to 99th, thick 5th to 95th percentile, white tick median), of the MD curves of the development data and of the Option B subset medians at N = 3, 5, 10.*

**MD diagnostics (development data only; no accuracy claim) [Planned, descriptive].** A classifier separated synthetic from MD feature vectors almost perfectly (AUC 0.99998 against a permutation null of mean 0.499, maximum 0.516 over 20 permutations; 6,000 synthetic and 1,406 MD vectors that share runs), supporting H4. The largest standardised difference was in the noise score (−0.84): the median MD noise score (0.0018) was far below the S1 training median (0.0100), and 9.2 % of MD vectors fell below the 1 % bound of the S1 noise score; the MD slope-ratio proxy was 0.54 to 0.63 (S1 training median 0.50). Nearest-neighbour percentiles of MD vectors within the training data were 0.19 to 0.40 (S0) and 0.04 to 0.09 (S1), none above the 95th. The S0 models predicted Tg ≈ 0.51 (Flex20) and 0.47 to 0.50 (Stiff20) in LJ units, against estimator values of 0.37 to 0.42 and 0.42 to 0.47: the S0 prior places Tg in the middle of the window and cannot reach the position, about 0.2 of the window from the cold end, at which MD Tg lies. The S1 models predicted 0.406 to 0.419 (RF) and 0.392 to 0.403 (XGBoost) for Flex20 and 0.452 to 0.467 and 0.438 to 0.464 for Stiff20; their C1 intervals on MD curves were about 0.22 LJ wide. Leave-one-run-out spread was 0.0003 to 0.0056 LJ (range ≤ 0.016). Because the true MD Tg is unknown, none of these agreements or disagreements is an accuracy statement.

### 4.7 Option B: frozen ML models applied to the held-out Flex20 curves [Planned, descriptive]

*Source: `Phase13_ML_OptionB/ml_returned/ML_OPTIONB_RESULTS/` (`optionB_ml_summary.csv`, `optionB_ml_subset_predictions.csv`, `run_log.txt`).*

All twelve model-by-N combinations (RF and XGBoost; S0 and S1; N = 3, 5, 10; 200 subsets each) covered their own large-ensemble prediction in every subset: coverage 1.000, conservative Wilson lower bound 0.9812, no subset outside (Table 17, Figure 11). Mean interval widths (LJ units) were 0.07 to 0.12 for S0 (0.1224, 0.0971, 0.0720 for RF at N = 3, 5, 10; 0.1224, 0.0995, 0.0723 for XGBoost) and 0.22 to 0.39 for S1 (RF 0.3886, 0.2922, 0.2213; XGBoost 0.3739, 0.2935, 0.2290), or 0.074 to 0.129 (S0) and 0.229 to 0.403 (S1) of the window. These are 7.3 to 9.1 times (S0) and 22.5 to 28.8 times (S1) the width of the classical bootstrap intervals for the change-point and hyperbola estimators (Table 13), which are 0.009 to 0.014 LJ wide. A coverage of 1.000 with intervals this wide is the expected consequence of a calibration to synthetic residuals and is uninformative: the subset-to-subset SD of the model Tg was only 0.0016 to 0.0063 LJ, so an interval of 0.07 to 0.39 LJ could not fail to contain the reference. We therefore do not claim that the ML intervals are better, more informative or more reliable for MD curves; they are wider than the classical intervals by factors of 7 to 29.

| Model | N | Subsets | Coverage | Mean width (LJ) | Width / window | Share clipped | SD of subset Tg (LJ) |
|---|---|---|---|---|---|---|---|
| RF S0 | 3 | 200 | 1.000 | 0.1224 | 0.126 | 0.000 | 0.0036 |
| RF S0 | 5 | 200 | 1.000 | 0.0971 | 0.100 | 0.000 | 0.0024 |
| RF S0 | 10 | 200 | 1.000 | 0.0720 | 0.074 | 0.000 | 0.0016 |
| XGB S0 | 3 | 200 | 1.000 | 0.1224 | 0.127 | 0.000 | 0.0055 |
| XGB S0 | 5 | 200 | 1.000 | 0.0995 | 0.103 | 0.000 | 0.0040 |
| XGB S0 | 10 | 200 | 1.000 | 0.0723 | 0.075 | 0.000 | 0.0024 |
| RF S1 | 3 | 200 | 1.000 | 0.3886 | 0.402 | 0.005 | 0.0038 |
| RF S1 | 5 | 200 | 1.000 | 0.2922 | 0.302 | 0.000 | 0.0028 |
| RF S1 | 10 | 200 | 1.000 | 0.2213 | 0.229 | 0.000 | 0.0021 |
| XGB S1 | 3 | 200 | 1.000 | 0.3739 | 0.386 | 0.360 | 0.0063 |
| XGB S1 | 5 | 200 | 1.000 | 0.2935 | 0.303 | 0.000 | 0.0049 |
| XGB S1 | 10 | 200 | 1.000 | 0.2290 | 0.237 | 0.000 | 0.0032 |

*Table 17. Option B, frozen ML models (C1 conformal intervals; 200 subsets per cell): coverage of the model's own large-ensemble prediction, mean width (LJ units and as a fraction of the window), share of intervals clipped to [0, 1] and SD of the subset Tg. Wilson 95 % lower bound for all cells: 0.9812.*

**Agreement with the classical estimators is a method difference, not accuracy.** The reference Tg of the S0 models (0.509 RF, 0.513 XGBoost) lies 0.09 to 0.12 LJ above the classical references (0.397 to 0.424) and the S0 subset values were uncorrelated with the classical ones across subsets (r from −0.17 to 0.19). The S1 RF reference (0.421) lies within 0.002 to 0.009 LJ of the change-point, hyperbola and logistic references and 0.025 above the bilinear one, with correlations of 0.62 to 0.79 across subsets; the S1 XGBoost reference (0.408) lies within 0.016 LJ of all four references, with correlations of 0.28 to 0.52. Closer agreement of S1 RF does not mean that it is nearer the true MD Tg, which is unknown. **Clipping.** For XGBoost S1 at N = 3, 36 % of intervals were clipped to [0, 1] (all other cells at most 0.5 %), so the stated width at that cell understates the unclipped width. The matching of the 600 ML subset indices to the classical ones and the integrity checks of the frozen models are described in Section 3.7.

![Figure 11](figures/Fig11_optionB_classical_vs_ML.png)

*Figure 11. Option B, classical estimators and frozen ML models on the same 200 subsets per N. (a) Share of subsets whose 95 % interval contains the method's own large-ensemble Tg; classical bars are conservative Wilson intervals, ML bars Wilson 95 % intervals (n = 200); black dashes, plain-mean toy reference. (b) Mean interval width (LJ units, log scale). (c) Tg of each five-replica subset for every method (jittered dots) with the median (black bar); the references differ by method, and no true Tg is known.*


## 5. Discussion

### 5.1 What the evidence supports

Four findings are supported by the data as analysed, each with the limits stated in Section 6. (i) On synthetic curves with a known Tg, the nominal 95 % replica-bootstrap interval covered the truth in 0.61 to 0.82 of data sets for N = 3 to 20 and never reached 0.95 (Section 4.1). (ii) On simulated Flex20 and Stiff20 curves, the spread between four reasonable estimators and the choice of fit window moved Tg by more than one decade of cooling rate did, by point estimates (Sections 4.2 and 4.3). (iii) On held-out Flex20 replicas, the coverage of the estimators' own large-ensemble Tg was close to that of a plain-mean toy reference with the same sizes, so the pre-set rule did not find a distinct additional under-coverage (Section 4.4). (iv) A conformal wrapper around a machine-learning model delivered nominal marginal coverage only when calibration and test data matched, lost it under a shifted Tg-position prior, over-covered RQ1-like data, and on MD curves produced intervals so wide that their coverage says nothing about their usefulness (Sections 4.5 to 4.7).

### 5.2 Replica-bootstrap intervals as lower bounds on uncertainty

The synthetic benchmark gives a direct measurement that, to our reading of the sources, earlier work on simulated Tg did not report: how often a nominal interval contains a known Tg. Coverage of 0.61 to 0.68 at N = 3 and about 0.78 at N = 20 means that an interval from a handful of replicas is a lower bound on the uncertainty of Tg, in the sense that it misses the truth more often than its label says, and that adding replicas in the range tested closes only part of the gap. This is consistent in direction with the statement of [Patrone et al. (2016)](https://doi.org/10.1016/j.polymer.2016.01.074) that uncertainty from noise propagation within one simulation can be overly optimistic, which was a qualitative argument and not a coverage measurement. Our benchmark combines several sources of shortfall that we did not separate: few replicas and a percentile bootstrap with a small number of resamples (B = 100; with N = 3 only 10 distinct resamples exist), estimator error against the convention used for the true Tg (the mean error was negative for all estimators), and one condition, the kink generator at 30 K, in which the estimators are strongly wrong. Without that condition coverage was still 0.858 to 0.867 at N = 20 (exploratory). Neither the sign of the mean error nor the one-sided misses, which were mostly above the interval, was explained here.

For practitioners, [Suter et al. (2025)](https://doi.org/10.1021/acs.jctc.4c01364) report, on atomistic epoxy ensembles, that the bootstrap interval narrows roughly as N^-0.5 and that about ten replicas are needed for an interval below 20 K (read through a fetch tool's account). Our synthetic results do not contradict this but add a caveat: narrowing the interval is not the same as covering the truth, because coverage changed little between N = 10 and N = 20 in our benchmark. We do not compare numbers, since the systems, units and targets differ.

**Option B.** The held-out campaign asked a narrower question: does the under-coverage of the synthetic benchmark reappear on simulated Flex20 curves, when the target is each estimator's own large-ensemble Tg rather than a true Tg? The coverage values (0.725 to 0.765 at N = 3, 0.79 to 0.80 at N = 5, 0.83 to 0.90 at N = 10) were well below 0.95 but within 0.05 of the plain-mean toy reference at N = 5 and N = 10 for all four estimators. By the frozen rule this is "does not transfer", which we read as follows: with so few replicas the percentile bootstrap undercovers even for a plain mean at the same sizes, so the shortfall at small N does not need an estimator-specific explanation; and this test, by construction, cannot reveal the component of error that arises from the estimator's relation to the true Tg, because that component is the same in the test and in the reference. The verdict is therefore not evidence that the intervals are calibrated for the true Tg of the simulated melts. It also is not a verdict on other models or rates, and the subsets overlap, which is why the effective sample size used for the intervals is conservative.

### 5.3 Estimator, fit window and cooling rate

On Flex20, one decade of cooling rate lowered Tg by 0.008 to 0.013 LJ units in the point estimates, with a nominal interval excluding zero for two of the four estimators, while the four estimators disagreed with each other by 0.031 to 0.035 and the 12 fit windows moved a single estimator by up to 0.079. For a reader who wishes to compare Tg between simulations, the choice of estimator and of fit range can therefore matter more than a decade of cooling rate, and the estimator and the window should be reported with the number. This agrees in spirit with the published observation that Tg from a bilinear fit depends on the fitted ranges ([Lin et al. 2021](https://doi.org/10.1038/s41524-021-00647-w), through a fetch tool's account) and with the motivation of automated range selection ([Carmona Esteva et al. 2024](https://doi.org/10.1063/5.0207835), not read in full). We do not claim novelty for the window sensitivity; what we add is its measurement across 12 windows and four estimators with replica-bootstrap intervals on two simulated melts. The direction of the rate effect (lower Tg at slower rates) is the general expectation for simulations run far faster than experiment ([Suter et al. 2025](https://doi.org/10.1021/acs.jctc.4c01364), through a fetch tool's account; [Godey et al. 2018](https://doi.org/10.1002/jcc.25069), abstract only, not read in full, attribute the wide simulated transition range largely to fast cooling). The closest bead-spring study, [Buchholz et al. (2002)](https://doi.org/10.1063/1.1508366) (not read in full), was not available to us, so we make no statement of numerical agreement. Experimental polystyrene data are reported to vary with the logarithm of cooling rate ([Hieber 2022](https://doi.org/10.1007/s00397-022-01344-1), abstract only; [Greiner and Schwarzl 1984](https://doi.org/10.1007/bf01329190), abstract only, both not read in full); our four rates over one decade cannot test this form.

**Stiff20.** Judged by the criteria written before the Stiff20 runs, the Flex20 pattern was partly seen again: the sign of the rate shift (R1) and the larger window range than the shift (R3) agreed, one criterion (R4, difference of the window range between rates) disagreed, and two (R2, R5) were inconclusive. We interpret this as a mixed picture, not as a replication and not as a failure to replicate: R1 agrees by sign only, because the hyperbola and logistic shifts on Stiff20 are close to zero (0.0021 and 0.0014); the R4 difference may reflect noise, because the range statistic grows with noise and the noise is larger at the fast rate; and the two melts differ in more than stiffness (the level of Tg, and ten against six runs at 1e-4). The higher Tg of Stiff20 by 0.039 to 0.056 LJ units fits the experimental tendency that stiffer polymers have higher limiting Tg ([Baker et al. 2022](https://doi.org/10.1103/physrevx.12.021047), through a fetch tool's account), but the comparison crosses chemistries and Tg definitions and the quantity is in reduced units, so we do not interpret it. [Everaers et al. (2020)](https://doi.org/10.1021/acs.macromol.9b02428) (through a fetch tool's account) relate the bending stiffness of Kremer-Grest chains to the Kuhn length but give no Tg data. Whether the Tg of stiffer chains agrees with published simulations was not looked up in the simulation literature.

### 5.4 What the machine-learning extension shows, and what it does not

**Marginal and conditional coverage.** Split conformal prediction guarantees marginal coverage when calibration and test data are exchangeable ([Lei et al. 2018](https://doi.org/10.1080/01621459.2017.1307116), not read in full; [Angelopoulos and Bates 2023](https://doi.org/10.1561/2200000101), not read in full), and distribution-free conditional coverage is not attainable in general ([Barber et al. 2020/2021](https://doi.org/10.1093/imaiai/iaaa017), not read in full). Our results illustrate both points. With a matched prior (S1 on Test C) the marginal coverage was 0.940 to 0.958. Yet within that same test the coverage of the S0 models depended strongly on where Tg lay (0.000 for Tg positions below 0.2 or above 0.8 of the window), and for a held-out generator it fell to 0.73 to 0.90 (kink). Marginal coverage at the nominal level is thus compatible with conditional coverage far from nominal for subsets the calibration set under-represents.

**Synthetic calibration against the MD domain.** Calibration on synthetic residuals guarantees nothing for MD curves, because the exchangeability assumption is violated: a classifier separated the two nearly perfectly (AUC 0.99998), the MD noise level lies far below the synthetic training range, and the S0 prior cannot reach the position of the MD Tg in the window. Methods for covariate shift exist ([Tibshirani et al. 2019](https://arxiv.org/abs/1904.06019), arXiv version, not read in full) but need a density ratio that we cannot estimate between synthetic and MD curves, and none was applied.

**Why very wide intervals reach coverage 1.000 without being informative.** A conformal interval with half-width q covers whenever the reference lies within q of the prediction. On the Option B curves the model Tg varied between subsets by only 0.0016 to 0.0063 LJ, whereas half-widths were 0.036 to 0.19 LJ (widths 0.07 to 0.39 LJ), because the quantile q was calibrated on synthetic residuals that are much larger than the subset-to-subset scatter of MD curves. The 200 of 200 coverage of all twelve model-by-N combinations is therefore the expected outcome of a wide interval, not evidence of good calibration or of accuracy. For the same reason the 7- to 29-fold ratio to the classical bootstrap widths is a statement about how conservative the synthetic calibration is on MD curves. We do not claim that the ML intervals provide better or more informative uncertainty for MD curves; the data show the opposite on the criterion of width.

**What machine learning did add.** Within the S0 prior and RQ1-like data the models cut the mean absolute error of the best classical estimator by 24 to 42 % at N = 5 and N = 10 and gave intervals 18 to 29 % narrower than the narrowest conformal interval around a classical estimator (Table 15), so the ML-specific gain is lower error and narrower intervals for a given coverage; the coverage gain over the bootstrap is produced by the conformal step itself, since conformal intervals around the classical estimators (B2) reached equal or higher coverage. This holds only inside the prior used for training, as the Test C results show: S0 models on a shifted prior had MAE of about 37 to 40 K, and the S1 models that restored coverage were less accurate on RQ1-like data at N = 5 and N = 10 than the best classical estimator (XGBoost S1: −21.9 % and −28.6 %). No universal ML superiority can be claimed.

**Agreement on MD curves.** The S0 models disagree strongly with the classical estimators on MD curves (about 0.09 to 0.12 LJ units higher, uncorrelated across subsets), consistent with the diagnostics, which show that the MD curves lie outside the S0 prior. The S1 RF agrees more closely with the change-point, hyperbola and logistic estimators (within 0.002 to 0.009 LJ in the means; correlations 0.62 to 0.79). Agreement between a model and an estimator is a statement about two methods, not about accuracy, since the true MD Tg is unknown. We also do not know whether the closer agreement of S1 reflects a better model or a similar systematic offset shared by methods trained on, or designed around, similar curve shapes.

### 5.5 Implications and suggestions

Within the limits of this work, practical suggestions that follow from the data are: treat replica-bootstrap intervals from small ensembles as lower bounds on uncertainty and say so; report the estimator and the fit window used and, where feasible, the Tg values under a small set of alternatives, since these can exceed the effect of a decade of cooling rate; if a machine-learning interval is used, establish its coverage under the same conditions in which it will be applied, because calibration on a prior that differs from the target data can silently produce either over- or under-coverage; and do not read coverage near 1.0 from very wide intervals as reliability. We do not suggest a replacement estimator, because the true Tg of MD curves is unknown and none of our estimators was shown to be accurate there.

### 5.6 Further work that is not part of this paper

Calibration of the nominal intervals directly on simulated curves with a known reference would require MD systems for which the truth is defined independently of the estimators; matched or noise-conditional conformal calibration on the MD-like noise range could be tested on development data as an exploratory follow-up (it would need new frozen models and fresh held-out data); a third MD model and further rates would test the generality of the Flex20 and Stiff20 patterns; and an overlap-corrected variance analysis of the Option B subsets, in the spirit of the pooling analysis of [Patrone et al. (2016)](https://doi.org/10.1016/j.polymer.2016.01.074), could be computed from the returned subset file as an exploratory extra.

## 6. Limitations

- **Synthetic benchmark.** Results are only as realistic as five generators that share two slopes and one window length; the true Tg is a convention; noise is independent between temperatures and replicas, which simulated cooling runs need not satisfy; the kink condition at 30 K lies outside the range for which the definition was written; two of the four retained estimators have the form of one generator each; the estimators are our own simple implementations and the results are about them, not about published software; two further estimators were dropped after the first simulated curves; 400 data sets per N come from ten conditions (40 per condition); B = 100 resamples in the benchmark against 300 in the MD analyses.
- **MD models.** Two coarse-grained bead-spring models of one chain length (20 beads), in reduced units without a kelvin value; four rates (Flex20) and three (Stiff20) over one decade; six replicas at the slowest Flex20 rate; Stiff20 differs from Flex20 in more than stiffness; fit windows are fixed in absolute temperature; the density-step screen is weak, the Flex20 structure screen is post hoc with PASS/FAIL output only and one end snapshot per run, and neither screen excludes the kinds of order it cannot see; the exact LAMMPS build, MPI or threading and RAM are not recorded. Window ranges are maximum-minus-minimum statistics that grow with noise; 44 per-window comparisons and five criteria were not corrected for multiplicity. All intervals of the MD analyses are nominal and, by RQ1, may be too narrow.
- **Option B.** One model (Flex20) at one rate (1e-3); a reference made from the same estimator, so the test cannot see estimator error against the truth; subsets overlap and are dependent (conservative effective sample size, wide Wilson intervals); the toy reference is a comparator, not a theory; the verdict is descriptive and has no p-value.
- **Machine learning.** Planned items not implemented (matched calibration, F2 features, kink exclusion, S0-prior broad-grid test); RF grid and tree count differ from the plan [Deviation]; the RF optimum lies on the grid edge; Notebook 1 cells 5 to 9 were run several times in one kernel; the regenerated Test A estimates equal the stored ones within 10^-6 K for only 54.6 % of finite pairs (cause untested); calibration used a broad grid that is mismatched with the RQ1 test conditions and Mondrian by N only, which explains the over-coverage on RQ1-like data only as a likely cause; XGBoost S1 at N = 3 had 36 % of Option B intervals clipped; the MD diagnostics used development data whose vectors share runs; CQR was exploratory; no covariate-shift method was applied; library versions and hardware of the Kaggle runs were not recorded.
- **Option B ML application.** Notebook 2 re-created the model set from the supplied files; the conformal-state container differs by 20 bytes of metadata while its 16 quantiles equal the audited values; the log line claiming that the configuration hash was equal was a logging error that byte-level verification of the supplied configuration file subsequently closed (Section 3.7). The frozen Notebook 2 was run only on Kaggle by the authors, and no other test of it was run for this manuscript.
- **Literature.** Five cited works (Carmona Esteva 2024, Buchholz 2002, Godey 2018, Greiner and Schwarzl 1984, Hieber 2022) were read as abstracts only, the standard ML and software references were not read in full, and three works (Suter 2025, Shireen 2026, Lin 2021) were read through a fetch tool's account, so exact numbers attributed to them must be checked in the papers; Patrone et al. (2016) was read in full. No statement here is a claim about the literature as a whole.
- **Reproducibility.** NumPy, SciPy and pandas versions for the RQ1 and Flex20/Stiff20 analyses and the RQ1 hardware are not recorded.

## 7. Conclusions

1. On synthetic density-temperature curves with a known Tg, nominal 95 % replica-bootstrap intervals for four estimators covered the truth in 0.61 to 0.68 of data sets with three replicas and 0.775 to 0.7825 with twenty; no retained estimator reached 0.95 at any N. These intervals should be treated as lower bounds on uncertainty.
2. On two simulated bead-spring melts, the choice of estimator and of fit window moved Tg by more than one decade of cooling rate did (point estimates); the Stiff20 melt showed the same sign of the rate shift as Flex20 but only partly the same pattern by the criteria fixed in advance.
3. On 100 new Flex20 replicas at one rate, the coverage of each estimator's own large-ensemble Tg was within 0.05 of a plain-mean reference at N = 5 and N = 10; by the frozen descriptive rule the synthetic under-coverage "does not transfer" in the sense stated, which is not a statement of calibration for the true Tg.
4. Conformal intervals around random-forest and XGBoost models gave nominal marginal coverage only under a matched prior, over-covered RQ1-like data, and failed under a shifted prior and for a held-out generator, so coverage guarantees from synthetic calibration do not extend to MD curves.
5. On the MD curves the frozen models gave intervals 7 to 29 times wider than the classical bootstrap with coverage 1.000, which is uninformative; we do not claim that machine learning gives better uncertainty for MD, and agreement with classical estimators is not accuracy.

## Data and code availability

The code and compact results are available in the public GitHub repository at https://github.com/dip143218/tg-uncertainty-benchmark. The v1.0.0 software release is archived on Zenodo at DOI [10.5281/zenodo.25253335](https://doi.org/10.5281/zenodo.25253335). Software source code and scripts are released under the MIT License. Frozen ML models and conformal state, raw Flex20/Stiff20/Option B curves, and LAMMPS outputs are excluded from GitHub and are being prepared for a separate Zenodo dataset record; its DOI and reuse license are pending. The repository includes the returned compact Notebook 2 Option B summary and predictions. See `MISSING_FILES_AND_DECISIONS.md` for remaining author confirmations.

## References

Citations in the text link to the DOI (or arXiv identifier) of each work. All DOIs were checked against Crossref records (Crossref's year may differ from the print year). The records checked gave first-author family names for several works; author lists and volume or page numbers marked "[to complete]" are to be completed from the publisher records before submission. "(not read in full)" means that only the abstract or a record was read.

- Angelopoulos, A. N.; Bates, S. Conformal prediction: a gentle introduction. *Foundations and Trends in Machine Learning*, 2023. [doi:10.1561/2200000101](https://doi.org/10.1561/2200000101) (not read in full).
- Baker et al. *Physical Review X*, 2022 [title and author list to complete]. [doi:10.1103/physrevx.12.021047](https://doi.org/10.1103/physrevx.12.021047) (read through a fetch tool's account of arXiv 1911.13278).
- Barber, R. F.; Candès, E. J.; Ramdas, A.; Tibshirani, R. J. The limits of distribution-free conditional predictive inference. *Information and Inference*, 2020/2021 [issue details to complete]. [doi:10.1093/imaiai/iaaa017](https://doi.org/10.1093/imaiai/iaaa017) (not read in full).
- Breiman, L. Random forests. *Machine Learning*, 2001. [doi:10.1023/A:1010933404324](https://doi.org/10.1023/A:1010933404324) (not read in full).
- Buchholz et al. *Journal of Chemical Physics*, 2002 [title and author list to complete]. [doi:10.1063/1.1508366](https://doi.org/10.1063/1.1508366) (not read in full; abstract fragment only).
- Carmona Esteva et al. *Journal of Chemical Physics*, 2024 [title and author list to complete]. [doi:10.1063/5.0207835](https://doi.org/10.1063/5.0207835) (not read in full; abstract only).
- Chen, T.; Guestrin, C. XGBoost: a scalable tree boosting system. *Proceedings of the 22nd ACM SIGKDD International Conference on Knowledge Discovery and Data Mining*, 2016. [doi:10.1145/2939672.2939785](https://doi.org/10.1145/2939672.2939785) (not read in full).
- Efron, B. Bootstrap methods: another look at the jackknife. *The Annals of Statistics*, 1979. [doi:10.1214/aos/1176344552](https://doi.org/10.1214/aos/1176344552) (not read in full).
- Everaers et al. *Macromolecules*, 2020 [title and author list to complete]. [doi:10.1021/acs.macromol.9b02428](https://doi.org/10.1021/acs.macromol.9b02428) (read through a fetch tool's account of arXiv 1808.03509v3).
- Godey et al. *Journal of Computational Chemistry*, 2018 (Crossref online year 2017) [title and author list to complete]. [doi:10.1002/jcc.25069](https://doi.org/10.1002/jcc.25069) (not read in full; abstract only). Not to be confused with Godey, Fleury and Soldera. Local dynamics within the glass transition domain. *Scientific Reports*, 2019, [doi:10.1038/s41598-019-45933-2](https://doi.org/10.1038/s41598-019-45933-2) (read; background for the statement that fast cooling widens the simulated transition domain, which that paper restates from the 2018 work).
- Greiner and Schwarzl. *Rheologica Acta*, 1984 [title and initials to complete]. [doi:10.1007/bf01329190](https://doi.org/10.1007/bf01329190) (not read in full; abstract only).
- Grossfield et al. Best practices for quantification of uncertainty and sampling quality in molecular simulations. *Living Journal of Computational Molecular Science*, 2019 [title to be confirmed against the record]. [doi:10.33011/livecoms.1.1.5067](https://doi.org/10.33011/livecoms.1.1.5067).
- Hieber. Modeling the density relaxation of polystyrene. *Rheologica Acta*, 2022 [initials to complete]. [doi:10.1007/s00397-022-01344-1](https://doi.org/10.1007/s00397-022-01344-1) (not read in full; abstract only).
- Kremer, K.; Grest, G. S. Dynamics of entangled linear polymer melts: a molecular-dynamics simulation. *Journal of Chemical Physics*, 1990. [doi:10.1063/1.458541](https://doi.org/10.1063/1.458541) (not read in full; one correction notice, doi:10.1063/1.460746, 1991, no retraction).
- Lei, J.; G'Sell, M.; Rinaldo, A.; Tibshirani, R. J.; Wasserman, L. Distribution-free predictive inference for regression. *Journal of the American Statistical Association*, 2018. [doi:10.1080/01621459.2017.1307116](https://doi.org/10.1080/01621459.2017.1307116) (not read in full).
- Lin et al. Glass transition temperature prediction of disordered molecular solids. *npj Computational Materials*, 2021 [full author list to complete; the Crossref record gives Lin, Paterson, May et al.]. [doi:10.1038/s41524-021-00647-w](https://doi.org/10.1038/s41524-021-00647-w) (read through a fetch tool's account of the open full text).
- Patrone et al. *Polymer*, 2016 [title and author list to complete; the accepted manuscript was read in full]. [doi:10.1016/j.polymer.2016.01.074](https://doi.org/10.1016/j.polymer.2016.01.074).
- Patrone and Dienstfrey. Tutorial, arXiv:1801.02483, 2018 [title to complete; published version not identified]. [arxiv.org/abs/1801.02483](https://arxiv.org/abs/1801.02483) (read in part).
- Patrone et al. Tutorial, arXiv:1712.01900, 2017 [title and author list to complete; published version not identified]. [arxiv.org/abs/1712.01900](https://arxiv.org/abs/1712.01900) (read in part).
- Romano, Y.; Patterson, E.; Candès, E. J. Conformalized quantile regression. arXiv:1905.03222, 2019 (the arXiv page lists no journal reference). [arxiv.org/abs/1905.03222](https://arxiv.org/abs/1905.03222) (not read in full).
- Shireen [author list to complete]. *Journal of Chemical Physics*, 2026. Uncertainty-aware Bayesian inference of glass transition temperatures from molecular simulations. [doi:10.1063/5.0333932](https://doi.org/10.1063/5.0333932) (read through a fetch tool's account; first part only).
- Suter et al. Rapid, accurate and reproducible prediction of the glass transition temperature using ensemble-based molecular dynamics simulation. *Journal of Chemical Theory and Computation*, 2025 [author list to complete]. [doi:10.1021/acs.jctc.4c01364](https://doi.org/10.1021/acs.jctc.4c01364) (read through a fetch tool's account of the open full text).
- Thompson, A. P. et al. LAMMPS: a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales. *Computer Physics Communications*, 2022, 271. [doi:10.1016/j.cpc.2021.108171](https://doi.org/10.1016/j.cpc.2021.108171) (not read in full).
- Tibshirani, R. J.; Barber, R. F.; Candès, E. J.; Ramdas, A. Conformal prediction under covariate shift. arXiv:1904.06019, 2019 (the arXiv page lists no journal reference). [arxiv.org/abs/1904.06019](https://arxiv.org/abs/1904.06019) (not read in full).

## Supplementary information (outline)

- **Supplementary figures.** S1 coverage by generator and width; S2 mean error and RMSE against transition width; S3 screening of the 30 Stiff20 runs; S4 exploratory single-run window range; S5 synthetic generators and one illustrative data set.
- **Supplementary tables.** S1 to S7: RQ1 tables (coverage by N and estimator for all six estimators with Wilson intervals; coverage by condition; coverage without kink-30 [Exploratory]; side of miss; point accuracy by N; v0.1 width sweep; pooled noise check). S8 and S9: single-run window range for Flex20 and Stiff20 [Exploratory]. S10 (planned): full ML metric table (`metrics_long.csv`: all tests, slices, methods). S11 (planned): Option B subset-level results (`subset_results_primary.csv`, `optionB_ml_subset_predictions.csv`). S12 (planned): MD diagnostics D1 to D5. Files S1 to S9 exist in the project folder (`Phase3_RQ1_Methods/tables/`, `Phase8_Research_Completion/working_copies/Supplement_draft_p8.md`); S10 to S12 would be copies of existing output files, not new analyses.
- **Supplementary text.** Run-environment record, screening limits, Notebook 1 and 2 integrity checks and deviations, hash list of the frozen files.

