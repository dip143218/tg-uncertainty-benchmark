#!/usr/bin/env python3
"""
optionB_analyze.py - FROZEN analysis of Option B (OptionB_Design_FROZEN.md). Run it once, after the campaign has written FINALIZED.txt.

Question: does the nominal 95 % replica-bootstrap interval of Tg, as used for the Flex20 and Stiff20 results, cover the large-ensemble value
of the same estimator when it is built from only N replicas of simulated Flex20 curves? (Interval calibration only: the true Tg of a simulated
curve is unknown, so the target is the estimator's own Tg on a large reference ensemble; bias of an estimator is NOT assessed.)

PRIMARY design (leave-subset-out): for N in 3, 5, 10 draw M = 200 random test sets of N replicas from the R finished runs. For each test set and
each of the four estimators: Tg of the mean curve of the test set, a 95 % percentile interval from 300 bootstrap resamples of its N replicas
(exactly the procedure of kg_rate_analysis.py), and the reference Tg = the same estimator on the mean curve of the other R - N replicas.
Covered = reference inside the interval.
SECONDARY design (fixed split): reference = mean curve of the first R//2 runs (by seed); 100 test sets per N drawn from the other runs.
TOY REFERENCE: the coverage a percentile bootstrap gives for a plain mean of normal data in the same design (calibration floor of the design,
including the narrowness of a bootstrap on N replicas and the noise of the reference).

Usage (Windows CMD, in this folder)
  python optionB_analyze.py --timing        about 1 minute: measures the fit speed and prints the runtime estimate; writes nothing
  python optionB_analyze.py                 the frozen analysis (uses up to 4 processes; see the estimate from --timing)
  python optionB_analyze.py --exclude-flagged   same, without the runs listed in flagged_runs.txt (sensitivity analysis)
  python optionB_analyze.py --smoke         code test only (tiny, output goes to optionB_out_SMOKE, NOT a result)
Writes into optionB_out: subset_results_primary.csv, subset_results_fixed.csv, coverage_summary.csv, toy_reference.csv, decision.txt,
analysis_environment.txt, OptionB_Results_Summary.txt.
"""
import argparse
import math
import multiprocessing as mp
import os
import platform
import sys
import time

import numpy as np

import optionB_design as D

HERE = D.HERE
sys.path.insert(0, HERE)
MAIN = D.ESTIMATORS
_G = {}


def load_curves(seeds):
    T, Y = [], []
    for s in seeds:
        a = np.loadtxt(os.path.join(D.run_dir(s), "rho_T.csv"), delimiter=",", skiprows=1)
        if a.shape != (D.NPTS, 2):
            raise ValueError(f"seed {s}: rho_T.csv has shape {a.shape}, expected ({D.NPTS}, 2)")
        T.append(a[:, 0])
        Y.append(a[:, 1])
    return np.array(T), np.array(Y)


def _init(T, Y):
    import kg_rate_analysis as kra
    _G["T"], _G["Y"], _G["kra"] = T, Y, kra


def _est(name, t, y):
    return _G["kra"].est_window(name, t, y)


def task(args):
    """One test set: indices of the test replicas, indices of the reference replicas, n boot. Returns one dict per estimator."""
    design, N, m, test_idx, ref_idx, B = args
    T, Y = _G["T"], _G["Y"]
    Ts, Ys = T[test_idx], Y[test_idx]
    tref, yref = T[ref_idx].mean(0), Y[ref_idx].mean(0)
    tm, ym = Ts.mean(0), Ys.mean(0)
    rng = np.random.default_rng([D.BOOT_SEED, N, m, 1 if design == "primary" else 2])
    draws = {n: [] for n in MAIN}
    for _ in range(B):
        i = rng.integers(0, N, N)
        tb, yb = Ts[i].mean(0), Ys[i].mean(0)
        for n in MAIN:
            draws[n].append(_est(n, tb, yb))
    out = []
    for n in MAIN:
        d = np.array(draws[n], float)
        d = d[np.isfinite(d)]
        tg = _est(n, tm, ym)
        ref = _est(n, tref, yref)
        valid = bool(np.isfinite(tg) and np.isfinite(ref) and len(d) >= D.MIN_BOOT_FRACTION * B)
        lo, hi = (np.percentile(d, 2.5), np.percentile(d, 97.5)) if len(d) else (np.nan, np.nan)
        out.append(dict(design=design, N=N, m=m, estimator=n, tg_test=tg, ci_lo=lo, ci_hi=hi, tg_ref=ref, n_boot_ok=len(d), valid=valid,
                        covered=bool(valid and lo <= ref <= hi), ref_above_hi=bool(valid and ref > hi), ref_below_lo=bool(valid and ref < lo),
                        test_index=" ".join(map(str, test_idx))))
    return out


def wilson(p, n, z=1.959964):
    if n <= 0:
        return (np.nan, np.nan)
    den = 1 + z * z / n
    c = (p + z * z / (2 * n)) / den
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return (c - h, c + h)


def toy_reference(N, R_ref, seed, B=D.B_BOOT, iters=D.TOY_ITER, chunk=500):
    """Coverage of a percentile bootstrap interval of the MEAN of N standard-normal values for the value of a reference mean of R_ref values."""
    rng = np.random.default_rng([seed, N, R_ref])
    cov = 0
    done = 0
    while done < iters:
        c = min(chunk, iters - done)
        x = rng.normal(size=(c, N))
        ref = rng.normal(size=c) / math.sqrt(R_ref)
        idx = rng.integers(0, N, (c, B, N))
        means = x[np.arange(c)[:, None, None], idx].mean(2)
        lo = np.percentile(means, 2.5, axis=1)
        hi = np.percentile(means, 97.5, axis=1)
        cov += int(np.sum((lo <= ref) & (ref <= hi)))
        done += c
    return cov / iters


def analytic_ideal(N, R_ref):
    """Coverage of an exact normal interval for the mean of N values, against a reference mean of R_ref values."""
    from scipy.stats import norm
    return 2 * norm.cdf(1.959964 / math.sqrt(1 + N / R_ref)) - 1


def make_tasks(R, design, M, rng_seed_extra=0):
    tasks = []
    for N in D.N_LIST:
        rng = np.random.default_rng([D.SUBSET_SEED, N, 1 if design == "primary" else 2])
        if design == "primary":
            for m in range(M):
                test = np.sort(rng.choice(R, N, replace=False))
                ref = np.setdiff1d(np.arange(R), test)
                tasks.append((design, N, m, test, ref, D.B_BOOT))
        else:
            half = R // 2
            ref = np.arange(half)
            pool = np.arange(half, R)
            for m in range(M):
                test = np.sort(rng.choice(pool, N, replace=False))
                tasks.append((design, N, m, test, ref, D.B_BOOT))
    return tasks


def summarise(rows, R, design):
    import pandas as pd
    df = pd.DataFrame(rows)
    out = []
    for (N, n), g in df.groupby(["N", "estimator"]):
        v = g[g.valid]
        k = len(v)
        cov = v.covered.mean() if k else np.nan
        neff = max(1, (R if design == "primary" else R - R // 2) // N)
        wl, wh = wilson(cov, neff) if k else (np.nan, np.nan)
        diff = v.tg_test - v.tg_ref
        width = v.ci_hi - v.ci_lo
        sd = diff.std(ddof=1) if k > 1 else np.nan
        out.append(dict(design=design, N=N, estimator=n, R=R, n_sets=len(g), n_valid=k, n_invalid=len(g) - k, coverage=cov,
                        wilson_lo_conservative=wl, wilson_hi_conservative=wh, n_eff_for_wilson=neff,
                        ref_above_hi=v.ref_above_hi.mean() if k else np.nan, ref_below_lo=v.ref_below_lo.mean() if k else np.nan,
                        mean_width=width.mean() if k else np.nan, mean_diff_test_minus_ref=diff.mean() if k else np.nan, sd_diff=sd,
                        width_over_4sd_diff=(width.mean() / (2 * 1.959964 * sd)) if k > 1 and sd > 0 else np.nan))
    return pd.DataFrame(out)


def decide(summ, toy):
    lines = ["DECISION RULES (fixed before any run; descriptive, no p-values):",
             f"  gap = coverage of the plain-mean toy reference (same N, same reference size) minus the observed coverage, per estimator.",
             f"  'under-coverage transfers' : gap >= {D.GAP_TRANSFER:.2f} for at least 3 of 4 estimators at N = 5 AND at N = 10.",
             f"  'does not transfer'        : gap <  {D.GAP_NO_TRANSFER:.2f} for at least 3 of 4 estimators at N = 5 AND at N = 10.",
             "  otherwise 'mixed / inconclusive'. Wilson intervals (conservative effective n) are reported, not used in the rule.", ""]
    p = summ[summ.design == "primary"]
    res = {}
    for N in D.N_LIST:
        t = toy[(toy.design == "primary") & (toy.N == N)].toy_plain_mean_coverage.iloc[0]
        for _, r in p[p.N == N].iterrows():
            res[(N, r.estimator)] = t - r.coverage
        lines.append(f"  N={N}: toy reference {t:.3f}; coverage " + ", ".join(f"{r.estimator} {r.coverage:.3f}" for _, r in p[p.N == N].iterrows())
                     + "; gap " + ", ".join(f"{res[(N, r.estimator)]:+.3f}" for _, r in p[p.N == N].iterrows()))
    def cnt(N, thr, up):
        v = [res[(N, e)] for e in MAIN if (N, e) in res and np.isfinite(res[(N, e)])]
        return sum(x >= thr for x in v) if up else sum(x < thr for x in v)
    trans = all(cnt(N, D.GAP_TRANSFER, True) >= 3 for N in (5, 10))
    notr = all(cnt(N, D.GAP_NO_TRANSFER, False) >= 3 for N in (5, 10))
    verdict = "UNDER-COVERAGE TRANSFERS (descriptive)" if trans else ("DOES NOT TRANSFER (descriptive)" if notr else "MIXED / INCONCLUSIVE")
    lines += ["", f"VERDICT BY THE FROZEN RULE: {verdict}",
              "Scope: coverage of each estimator's own large-ensemble Tg on simulated Flex20 curves at rate 1e-3, reduced units, one model; "
              "it is not coverage of a true Tg and says nothing about the bias of the estimators or about other models and rates."]
    return "\n".join(lines), verdict


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--timing", action="store_true")
    ap.add_argument("--smoke", action="store_true", help="code test with tiny settings; NOT a result")
    ap.add_argument("--exclude-flagged", action="store_true")
    ap.add_argument("--procs", type=int, default=min(4, os.cpu_count() or 2))
    ap.add_argument("--skip-secondary", action="store_true")
    a = ap.parse_args()

    bad = D.check_frozen()
    if bad:
        sys.exit("Frozen files differ from the design: " + "; ".join(bad))
    fin = os.path.join(D.OUTROOT, "FINALIZED.txt")
    if not os.path.exists(fin):
        sys.exit("optionB_data\\FINALIZED.txt not found: run optionB_campaign.py first (it writes FINALIZED.txt when at least 60 runs are finished).")
    seeds = [int(x) for x in open(fin).read().split("seeds")[1].splitlines()[0].split()]
    if a.exclude_flagged:
        fl = open(os.path.join(D.OUTROOT, "flagged_runs.txt")).read().split()
        seeds = [s for s in seeds if str(s) not in fl]
    R = len(seeds)
    if R < D.R_MIN:
        sys.exit(f"only {R} runs: at least {D.R_MIN} are required by the design")
    T, Y = load_curves(seeds)
    M, M2, B = D.M_SUBSETS, D.M_SUBSETS_FIXED, D.B_BOOT
    outdir = D.OUTDIR + ("_SMOKE" if a.smoke else "") + ("_noflagged" if a.exclude_flagged else "")
    if a.smoke:
        M, M2, B = 3, 2, 12
        D.N_LIST = (3,)
    print(f"R = {R} finished runs (seeds {seeds[0]} to {seeds[-1]}); N in {D.N_LIST}; M = {M} (primary) and {M2} (fixed split); B = {B}; processes {a.procs}")
    _init(T, Y)
    if a.timing:
        t0 = time.time()
        n = 0
        for name in MAIN:
            for _ in range(5):
                _est(name, T[:5].mean(0), Y[:5].mean(0))
                n += 1
        per = (time.time() - t0) / n
        fits = (M * len(D.N_LIST) + M2 * len(D.N_LIST)) * (B + 2) * len(MAIN)
        print(f"fit speed on this machine: {per * 1000:.1f} ms per estimator fit")
        print(f"planned fits: {fits:,}; estimated time with {a.procs} processes: about {fits * per / a.procs / 60:.0f} min "
              f"(the real time can be 1.3 times longer; the toy reference adds about 1 to 2 min)")
        return
    os.makedirs(outdir, exist_ok=True)
    t0 = time.time()
    results = {}
    for design, Mx in (("primary", M), ("fixed", M2)):
        if design == "fixed" and a.skip_secondary:
            continue
        tasks = make_tasks(R, design, Mx)
        print(f"{design}: {len(tasks)} test sets x {B} bootstrap resamples x {len(MAIN)} estimators", flush=True)
        rows = []
        with mp.Pool(a.procs, initializer=_init, initargs=(T, Y)) as pool:
            for k, out in enumerate(pool.imap_unordered(task, tasks, chunksize=2), 1):
                rows.extend(out)
                if k % 50 == 0 or k == len(tasks):
                    print(f"  {design}: {k}/{len(tasks)} test sets; {(time.time() - t0) / 60:.1f} min elapsed", flush=True)
        import pandas as pd
        df = pd.DataFrame(rows).sort_values(["N", "m", "estimator"])
        df.to_csv(os.path.join(outdir, f"subset_results_{design}.csv"), index=False)
        results[design] = rows
    import pandas as pd
    summ = pd.concat([summarise(results[d], R, d) for d in results], ignore_index=True)
    toy_rows = []
    for design in results:
        for N in D.N_LIST:
            Rref = (R - N) if design == "primary" else R // 2
            toy_rows.append(dict(design=design, N=N, R_ref=Rref, toy_plain_mean_coverage=toy_reference(N, Rref, D.TOY_SEED, B=B, iters=D.TOY_ITER if not a.smoke else 200),
                                 analytic_normal_ideal=analytic_ideal(N, Rref)))
    toy = pd.DataFrame(toy_rows)
    toy.to_csv(os.path.join(outdir, "toy_reference.csv"), index=False)
    summ = summ.merge(toy, on=["design", "N"], how="left")
    summ["gap_toy_minus_observed"] = summ.toy_plain_mean_coverage - summ.coverage
    summ.to_csv(os.path.join(outdir, "coverage_summary.csv"), index=False)
    txt, verdict = decide(summ, toy)
    open(os.path.join(outdir, "decision.txt"), "w").write(txt + "\n")
    env = [f"python {sys.version.split()[0]}", f"platform {platform.platform()}", f"numpy {np.__version__}"]
    for m_ in ("scipy", "pandas"):
        env.append(f"{m_} {__import__(m_).__version__}")
    env.append("frozen files: " + "; ".join(f"{n} {D.sha16(os.path.join(HERE, n))}" for n in D.FROZEN))
    env.append(f"optionB_design.py {D.sha16(os.path.join(HERE, 'optionB_design.py'))}; optionB_analyze.py {D.sha16(os.path.join(HERE, 'optionB_analyze.py'))}")
    env.append(f"R {R}; seeds {seeds[0]}-{seeds[-1]}; exclude_flagged {a.exclude_flagged}; smoke {a.smoke}; runtime {(time.time() - t0) / 60:.1f} min")
    open(os.path.join(outdir, "analysis_environment.txt"), "w").write("\n".join(env) + "\n")
    with open(os.path.join(outdir, "OptionB_Results_Summary.txt"), "w") as f:
        f.write(("SMOKE TEST - NOT A RESULT\n" if a.smoke else "") + "\n".join(env) + "\n\n" + txt + "\n\nCOVERAGE SUMMARY (primary, then fixed split)\n")
        cols = ["design", "N", "estimator", "n_valid", "n_invalid", "coverage", "wilson_lo_conservative", "wilson_hi_conservative", "toy_plain_mean_coverage",
                "analytic_normal_ideal", "gap_toy_minus_observed", "ref_above_hi", "ref_below_lo", "mean_width", "mean_diff_test_minus_ref", "width_over_4sd_diff"]
        f.write(summ[cols].round(4).to_string(index=False) + "\n")
    print("\n" + txt)
    print(f"\nWrote {outdir}. Send the files in that folder (and optionB_data\\*.txt, *.csv listed in NEXT_STEPS) back.")


if __name__ == "__main__":
    mp.freeze_support()
    main()
