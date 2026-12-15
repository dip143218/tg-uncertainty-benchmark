# Option B - Frozen design: bootstrap-interval calibration on simulated Flex20 curves

Frozen: 2026-12-14, before any Option B simulation was run and before any Option B result existed.
Status of this document: design only. No Option B simulation, bootstrap or estimator run has been performed by the author of this package. The code was tested for plumbing only, with a stub that writes fake files; that output was discarded and is not a result.
Labels: [Planned] = fixed here before data; [Planned, descriptive] = decision rules without significance testing.

## 1. Question

RQ1 (synthetic benchmark) found that the nominal 95 % replica-bootstrap interval covered the known Tg less often than 0.95 (pooled over the ten conditions: 0.775 to 0.7825 at N = 20 for the four retained estimators; without kink-30 [Exploratory]: 0.858 to 0.867). Option B asks a narrower question about simulated curves: **when the interval is built from only N replicas of simulated Flex20 density curves, how often does it contain the same estimator's Tg from a large ensemble of other replicas, and is that frequency below what plain-mean bootstrap statistics alone would give?**

Estimand: the estimator-specific large-ensemble Tg (reference), not a true Tg (which is unknown for MD curves). The design therefore tests the calibration of the interval width (variance) and not the mean error of an estimator; model error such as the kink-type curvature of RQ1 is not part of it.

## 2. Simulation [Planned]

- System and protocol: identical to the 36 existing Flex20 runs. Frozen files carried unchanged: `in.kg_cool`, `kg_run.py`, `kg_rate_analysis.py`, `kg_structure_check.py`, `tg_benchmark.py` (hashes in section 8; the programs refuse to start if one differs).
- 100 chains of 20 beads, flexible (kbend 0.0), starting density 0.85, reduced LJ units; NVT 10,000 steps, NPT equilibration 40,000 steps at T = 1.2, NPT cooling 1.2 to 0.2 at rate 1.0e-3 (200,000 steps, dt = 0.005), 400 density points per run.
- Replicas: **100 new runs, seeds 101 to 200** (disjoint from the existing seeds 1 to 10). The seed sets the random-walk chain build, the velocity initialisation and the thermostat. Two runs at a time.
- A run that fails is repeated once with the same seed; a run that fails twice is recorded and is not replaced by another seed. The analysis needs at least 60 finished runs (R >= 60) and uses every finished run.
- Quality checks (reported, never used to drop runs silently): 400 rows, finite values, first T >= 1.15, last T <= 0.25, last density in 0.95 to 1.20; end-snapshot structural screen S1 to S4 of `kg_structure_check.py` (absolute criteria only). Flagged runs are kept in the primary analysis and the analysis is repeated without them (`--exclude-flagged`) as a sensitivity check.

## 3. Primary analysis: leave-subset-out [Planned]

For N in {3, 5, 10}: draw M = 200 random N-subsets (without replacement) of the R finished runs. For each subset S and each of the four estimators (`bilinear_fixed`, `changepoint_1`, `hyperbolic`, `logistic`):

1. Tg_S = estimator on the mean curve of S (mean of T and of rho over the N replicas), exactly as in `kg_rate_analysis.py`.
2. Nominal 95 % percentile interval from B = 300 replica-bootstrap resamples of S (resample N replicas with replacement, mean curve, estimator), as in the Flex20 and Stiff20 analyses.
3. Reference Tg_ref = same estimator on the mean curve of the other R - N runs.
4. Covered if lo <= Tg_ref <= hi.

Test sets are shared by the estimators (paired). A set is invalid for an estimator if its reference or Tg_S is not finite or fewer than 80 % of its bootstrap fits succeed; invalid sets are counted and reported, not hidden. Subsets overlap, so they are not independent: Wilson intervals use the conservative effective size floor(R/N).

## 4. Secondary analysis: fixed split [Planned]

Reference = mean curve of the first R//2 runs (by seed); M = 100 test sets per N drawn from the other runs. It shows the effect of a reference that is common to all test sets (and of its own noise).

## 5. Calibration floor ("toy") [Planned]

For the same N and the same reference size, a Monte Carlo of 10,000 iterations: x ~ N(0,1)^N, reference mean ~ N(0, 1/R_ref), percentile bootstrap with B = 300. It gives the coverage that the design itself produces for a plain mean, including the narrowness of a bootstrap on N replicas and the noise of the reference. The analytic value of an exact normal interval is reported beside it.

## 6. Reported quantities [Planned]

Coverage per (N, estimator) with conservative Wilson interval; share of misses above and below; mean interval width; mean and SD of (Tg_S - Tg_ref); width / (2 x 1.96 x SD of that difference); number of invalid sets; toy and analytic references; gap = toy coverage - MD coverage.

## 7. Decision rules [Planned, descriptive]

No significance test is used. With gap = toy coverage minus observed coverage, per estimator:
- "Under-coverage transfers": gap >= 0.10 for at least 3 of 4 estimators at N = 5 and at N = 10.
- "Does not transfer": gap < 0.05 for at least 3 of 4 estimators at N = 5 and at N = 10.
- Otherwise: "mixed / inconclusive".
The result is stated for Flex20 at rate 1e-3 only, as coverage of an estimator's own large-ensemble Tg. It is not a claim about the true Tg, about the mean error of any estimator, about Stiff20 or about other rates. Whatever the outcome, it is reported with all four estimators and both designs.

## 8. Seeds and SHA-256 (first 16 hex digits, line ends normalised to LF)

Test-set seed 20261215 (stream [seed, N, design]); bootstrap seed 20261216 (stream [seed, N, m, design]); toy seed 20261217.

| File | SHA-256 (first 16) |
|---|---|
| `in.kg_cool` | `42ccc3fa5e6d050f` |
| `kg_rate_analysis.py` | `3a2e7aacb12f4c55` |
| `kg_run.py` | `b67b08af5b9238bc` |
| `kg_structure_check.py` | `7ba28db22ccbcdbd` |
| `tg_benchmark.py` | `0ab5d4989463d456` |
| `optionB_design.py` | `aad34decaba6affb` |
| `optionB_campaign.py` | `2ade5fda5747c9e7` |
| `optionB_analyze.py` | `3750689192af63ab` |

## 9. Runtime and disk (estimates, not measurements on the user's machine)

- Simulation: 7.5 to 8.3 min per run with 2 at a time (plan section 9) = 6.2 to 6.9 h for 100 runs, plus overhead; budget 7 to 9 h. A 60-run milestone is reached after about 4.2 h.
- Disk: about 0.6 MB per run, 60 to 70 MB in total; the campaign requires 1 GB free.
- Analysis: 1,087,200 estimator fits at about 5.6 ms each on the author's cloud machine = about 100 CPU minutes; 25 to 60 min with 2 to 4 processes. `python optionB_analyze.py --timing` prints a measured estimate on the user's machine in about 10 s.
