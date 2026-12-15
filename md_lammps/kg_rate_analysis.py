#!/usr/bin/env python3
"""
kg_rate_analysis.py - Tg at several cooling rates, and the sensitivity of Tg to the fit window.

Input: kg_data\\all_curves.csv (columns system, rate, seed, T, rho) from kg_batch.py / kg_overnight.py.
Needs tg_benchmark.py in the folder above this file (or next to it). Tg is in reduced units
(epsilon/kB); the true Tg of a simulated curve is not known, so the numbers show spread, not bias.

  python kg_rate_analysis.py rates  --csv kg_data\\all_curves.csv --outdir kg_rate_analysis_out
  python kg_rate_analysis.py window --csv kg_data\\all_curves.csv --outdir kg_rate_analysis_out

"rates": for each cooling rate, four estimators (bilinear_fixed, changepoint_1, hyperbolic, logistic) on
  the mean curve of the replicas and on each replica alone; every run is first averaged down to 400 points
  (neighbouring windows averaged) so all rates are fitted with the same temperature step; 95 % interval from
  a bootstrap over replicas (300 resamples, replicas of each rate resampled independently); shift of Tg
  relative to the fastest rate; slope of Tg against log10(rate); check at the native number of points.
"window": the fit-window grid that was fixed before the rate-1e-3 run, applied unchanged to the fastest and
  the slowest rate (see analysis_plan.md): hot-end limit {none, 1.1, 1.0, 0.9} x cold-end limit
  {none, 0.25, 0.30} for all four estimators, and the outer fraction {0.10 ... 0.40} of bilinear_fixed.
"window_single": EXPLORATORY, added after the window results were seen: window range of single runs (see run_window_single).
Everything is written to --outdir; nothing is overwritten outside it. The two own-rule estimators
(bilinear_auto, changepoint_bic) are not used: they were erratic on real curves.
"""
import argparse
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (HERE, os.path.dirname(HERE)):
    if _p not in sys.path:
        sys.path.append(_p)
try:
    import tg_benchmark as tgb
except ImportError:
    sys.exit("Could not import tg_benchmark.py. Keep it in the folder above lammps_kg (or next to this file).")

MAIN = ["bilinear_fixed", "changepoint_1", "hyperbolic", "logistic"]
SC = 300.0                                   # temperatures are multiplied by this before the fit (estimators were written for ~300 K)
NPTS = 400                                   # points per run after averaging neighbouring windows
HOT = (np.inf, 1.1, 1.0, 0.9)                # hot-end limit of the fit window (inf = no limit; the data start near 1.2)
COLD = (-np.inf, 0.25, 0.30)                 # cold-end limit (-inf = no limit; the data end near 0.2)
FRACS = (0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40)


def est_window(name, T, y, tmin=-np.inf, tmax=np.inf, frac=None):
    """Tg (reduced units) of one curve inside [tmin, tmax]; NaN if the estimator fails or Tg is outside the fitted temperatures."""
    keep = (T >= tmin) & (T <= tmax)
    if keep.sum() < 10:
        return np.nan
    o = np.argsort(T[keep])
    Ts = T[keep][o] * SC
    ys = y[keep][o]
    if name == "bilinear_fixed" and frac is not None:
        k = max(3, int(round(frac * len(Ts))))
        m1, c1 = np.polyfit(Ts[:k], ys[:k], 1)
        m2, c2 = np.polyfit(Ts[-k:], ys[-k:], 1)
        v = tgb._sane(Ts, tgb._intersect(m1, c1, m2, c2))
    else:
        v = tgb.safe_estimate(tgb.ESTIMATORS[name], Ts, ys)
    return v / SC if np.isfinite(v) and Ts[0] <= v <= Ts[-1] else np.nan


def load(csv):
    df = pd.read_csv(csv)
    out = {}
    for r in sorted(df["rate"].unique(), reverse=True):
        g = df[np.isclose(df["rate"], r)]
        seeds = sorted(g["seed"].unique())
        T = np.array([g.loc[g["seed"] == s, "T"].to_numpy() for s in seeds])
        Y = np.array([g.loc[g["seed"] == s, "rho"].to_numpy() for s in seeds])
        out[float(r)] = (seeds, T, Y)
    return out


def fold(T, Y, n=NPTS):
    k = T.shape[1] // n
    if k * n != T.shape[1]:
        raise ValueError("points per run (%d) is not a multiple of %d" % (T.shape[1], n))
    return T.reshape(len(T), n, k).mean(2), Y.reshape(len(Y), n, k).mean(2)


def pct(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return (np.percentile(x, 2.5), np.percentile(x, 97.5)) if len(x) else (np.nan, np.nan)


# ------------------------------------------------------------------------------------------------ rates
def run_rates(data, outdir, boot=300, seed=1):
    rates = sorted(data, reverse=True)
    fold_ = {r: (data[r][0],) + fold(data[r][1], data[r][2]) for r in rates}
    rng = np.random.default_rng(seed)
    rows_sum, rows_rep, draws = [], [], {}
    for r in rates:
        sd, T, Y = fold_[r]
        R = len(sd)
        mean_est = {n: est_window(n, T.mean(0), Y.mean(0)) for n in MAIN}
        per = {s: {n: est_window(n, T[k], Y[k]) for n in MAIN} for k, s in enumerate(sd)}
        dr = {n: [] for n in MAIN}
        for _ in range(boot):
            i = rng.integers(0, R, R)
            for n in MAIN:
                dr[n].append(est_window(n, T[i].mean(0), Y[i].mean(0)))
        draws[r] = {n: np.array(v) for n, v in dr.items()}
        for n in MAIN:
            reps = np.array([per[s][n] for s in sd])
            ok = np.isfinite(reps)
            d = draws[r][n][np.isfinite(draws[r][n])]
            rows_sum.append(dict(rate=r, n_rep=R, estimator=n, n_ok=int(ok.sum()), tg_mean_curve=mean_est[n],
                                 ci95_lo=np.percentile(d, 2.5), ci95_hi=np.percentile(d, 97.5), rep_mean=np.nanmean(reps),
                                 rep_sd=np.nanstd(reps, ddof=1), rep_min=np.nanmin(reps), rep_max=np.nanmax(reps), n_boot_ok=len(d)))
            for s in sd:
                rows_rep.append(dict(rate=r, seed=s, estimator=n, tg=per[s][n]))
        print("rate %g done" % r, flush=True)
    S = pd.DataFrame(rows_sum)
    S.to_csv(os.path.join(outdir, "kg_rates4_summary.csv"), index=False)
    pd.DataFrame(rows_rep).to_csv(os.path.join(outdir, "kg_rates4_per_replica.csv"), index=False)
    fast = rates[0]
    rows_sh, rows_sl = [], []
    x = np.log10(rates)
    for n in MAIN:
        for r in rates[1:]:
            d = draws[fast][n] - draws[r][n]
            d = d[np.isfinite(d)]
            e0 = S[(S["rate"] == fast) & (S["estimator"] == n)].iloc[0].tg_mean_curve
            e1 = S[(S["rate"] == r) & (S["estimator"] == n)].iloc[0].tg_mean_curve
            rows_sh.append(dict(estimator=n, rate_slow=r, tg_1e3=e0, tg_slow=e1, shift=e0 - e1,
                                ci95_lo=np.percentile(d, 2.5), ci95_hi=np.percentile(d, 97.5), n_boot_ok=len(d)))
        ests = np.array([S[(S["rate"] == r) & (S["estimator"] == n)].iloc[0].tg_mean_curve for r in rates])
        M = np.array([draws[r][n] for r in rates])
        good = np.all(np.isfinite(M), axis=0)
        sl = np.array([np.polyfit(x, M[:, b], 1)[0] for b in np.where(good)[0]])
        rows_sl.append(dict(estimator=n, slope_per_decade=np.polyfit(x, ests, 1)[0], ci95_lo=np.percentile(sl, 2.5),
                            ci95_hi=np.percentile(sl, 97.5), n_boot_ok=int(good.sum())))
    pd.DataFrame(rows_sh).to_csv(os.path.join(outdir, "kg_rates4_shift_vs_1e3.csv"), index=False)
    pd.DataFrame(rows_sl).to_csv(os.path.join(outdir, "kg_rates4_slope.csv"), index=False)
    rows = []
    for r in rates:
        sd, T, Y = data[r]
        mean_est = {n: est_window(n, T.mean(0), Y.mean(0)) for n in MAIN}
        per = [{n: est_window(n, T[k], Y[k]) for n in MAIN} for k in range(len(sd))]
        for n in MAIN:
            v = np.array([p[n] for p in per])
            rows.append(dict(rate=r, points_per_run=T.shape[1], estimator=n, tg_mean_curve_native=mean_est[n],
                             rep_sd_native=np.nanstd(v, ddof=1), n_ok=int(np.isfinite(v).sum()), n_rep=len(sd)))
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "kg_rates4_native_resolution.csv"), index=False)


# ------------------------------------------------------------------------------------------------ window
def window_cells():
    cells = []
    for hot in HOT:
        for cold in COLD:
            cells.append((hot, cold))
    return cells


def tg_grid(T, Y, name):
    """Tg of one curve for the 12 windows (order of window_cells())."""
    return np.array([est_window(name, T, Y, c, h) for h, c in window_cells()])


def run_window(data, outdir, rates, boot=300, seed=3):
    cells = window_cells()
    rng = np.random.default_rng(seed)
    fold_ = {r: (data[r][0],) + fold(data[r][1], data[r][2]) for r in rates}
    res = {}
    for r in rates:
        sd, T, Y = fold_[r]
        R = len(sd)
        mean = {n: tg_grid(T.mean(0), Y.mean(0), n) for n in MAIN}
        per = {n: np.array([tg_grid(T[k], Y[k], n) for k in range(R)]) for n in MAIN}          # R x 12
        mean_f = {f: est_window("bilinear_fixed", T.mean(0), Y.mean(0), frac=f) for f in FRACS}
        per_f = {f: np.array([est_window("bilinear_fixed", T[k], Y[k], frac=f) for k in range(R)]) for f in FRACS}
        bd = {n: [] for n in MAIN}
        bf = {f: [] for f in FRACS}
        for _ in range(boot):
            i = rng.integers(0, R, R)
            Tm, Ym = T[i].mean(0), Y[i].mean(0)
            for n in MAIN:
                bd[n].append(tg_grid(Tm, Ym, n))
            for f in FRACS:
                bf[f].append(est_window("bilinear_fixed", Tm, Ym, frac=f))
        res[r] = dict(sd=sd, mean=mean, per=per, mean_f=mean_f, per_f=per_f,
                      bd={n: np.array(v) for n, v in bd.items()}, bf={f: np.array(v) for f, v in bf.items()})
        print("rate %g window grid done" % r, flush=True)
    # ---- per-cell table
    rows = []
    for r in rates:
        a = res[r]
        for n in MAIN:
            default = cells.index((np.inf, -np.inf))
            for j, (h, c) in enumerate(cells):
                dd = a["bd"][n][:, j] - a["bd"][n][:, default]
                lo, hi = pct(a["bd"][n][:, j])
                dlo, dhi = pct(dd)
                rv = a["per"][n][:, j]
                ok = rv[np.isfinite(rv)]
                rows.append(dict(rate=r, estimator=n, hot_limit=(1.2 if np.isinf(h) else h), cold_limit=(0.2 if np.isinf(c) else c),
                                 tg_mean_curve=a["mean"][n][j], ci95_lo=lo, ci95_hi=hi, rep_mean=ok.mean() if len(ok) else np.nan,
                                 rep_sd=ok.std(ddof=1) if len(ok) > 1 else np.nan, n_ok=len(ok), n_rep=len(rv),
                                 delta_vs_default=a["mean"][n][j] - a["mean"][n][default], delta_ci95_lo=dlo, delta_ci95_hi=dhi))
    cell_df = pd.DataFrame(rows)
    cell_df.to_csv(os.path.join(outdir, "kg_window_by_rate.csv"), index=False)
    # ---- fraction table
    rows = []
    for r in rates:
        a = res[r]
        for f in FRACS:
            lo, hi = pct(a["bf"][f])
            v = a["per_f"][f]
            ok = v[np.isfinite(v)]
            rows.append(dict(rate=r, fraction=f, tg_mean_curve=a["mean_f"][f], ci95_lo=lo, ci95_hi=hi, rep_mean=ok.mean() if len(ok) else np.nan,
                             rep_sd=ok.std(ddof=1) if len(ok) > 1 else np.nan, n_ok=len(ok), n_rep=len(v)))
    fr_df = pd.DataFrame(rows)
    fr_df.to_csv(os.path.join(outdir, "kg_fraction_by_rate.csv"), index=False)
    # ---- sensitivity summaries: range and SD of the mean-curve Tg across the 12 windows (primary: range)
    rows = []
    for r in rates:
        a = res[r]
        for n in MAIN:
            m = a["mean"][n]
            B = a["bd"][n]
            good = np.all(np.isfinite(B), axis=1)
            rng_b = B[good].max(1) - B[good].min(1)
            sd_b = B[good].std(1, ddof=1)
            pr = a["per"][n]
            pr_range = np.array([np.nanmax(p) - np.nanmin(p) for p in pr])
            rows.append(dict(rate=r, estimator=n, tg_min=np.nanmin(m), tg_max=np.nanmax(m), window_range=np.nanmax(m) - np.nanmin(m),
                             range_ci95_lo=pct(rng_b)[0], range_ci95_hi=pct(rng_b)[1], sd_across_windows=np.nanstd(m, ddof=1),
                             sd_ci95_lo=pct(sd_b)[0], sd_ci95_hi=pct(sd_b)[1], n_boot_all_windows_ok=int(good.sum()),
                             per_replica_range_mean=np.nanmean(pr_range), per_replica_range_sd=np.nanstd(pr_range, ddof=1),
                             mean_rep_sd_over_windows=np.nanmean(np.nanstd(pr, axis=0, ddof=1))))
    sum_df = pd.DataFrame(rows)
    sum_df.to_csv(os.path.join(outdir, "kg_window_range_by_rate.csv"), index=False)
    # ---- difference between the two rates (first rate minus last rate); replicas of each rate resampled independently
    r0, r1 = rates[0], rates[-1]
    rows, rows_cell = [], []
    for n in MAIN:
        B0, B1 = res[r0]["bd"][n], res[r1]["bd"][n]
        m0, m1 = res[r0]["mean"][n], res[r1]["mean"][n]
        g0, g1 = np.all(np.isfinite(B0), axis=1), np.all(np.isfinite(B1), axis=1)
        k = min(g0.sum(), g1.sum())
        ra0, ra1 = (B0[g0].max(1) - B0[g0].min(1))[:k], (B1[g1].max(1) - B1[g1].min(1))[:k]
        sd0, sd1 = B0[g0].std(1, ddof=1)[:k], B1[g1].std(1, ddof=1)[:k]
        d_range, d_sd = ra0 - ra1, sd0 - sd1
        rows.append(dict(estimator=n, range_fast=np.nanmax(m0) - np.nanmin(m0), range_slow=np.nanmax(m1) - np.nanmin(m1),
                         diff_range=(np.nanmax(m0) - np.nanmin(m0)) - (np.nanmax(m1) - np.nanmin(m1)), ci95_lo=pct(d_range)[0], ci95_hi=pct(d_range)[1],
                         diff_sd=np.nanstd(m0, ddof=1) - np.nanstd(m1, ddof=1), sd_ci95_lo=pct(d_sd)[0], sd_ci95_hi=pct(d_sd)[1], n_pairs=int(k)))
        default = cells.index((np.inf, -np.inf))
        for j, (h, c) in enumerate(cells):
            dl0 = B0[:, j] - B0[:, default]
            dl1 = B1[:, j] - B1[:, default]
            dd = dl0 - dl1
            rows_cell.append(dict(estimator=n, hot_limit=(1.2 if np.isinf(h) else h), cold_limit=(0.2 if np.isinf(c) else c),
                                  delta_fast=m0[j] - m0[default], delta_slow=m1[j] - m1[default], diff=(m0[j] - m0[default]) - (m1[j] - m1[default]),
                                  ci95_lo=pct(dd)[0], ci95_hi=pct(dd)[1]))
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "kg_window_range_rate_difference.csv"), index=False)
    pd.DataFrame(rows_cell).to_csv(os.path.join(outdir, "kg_window_delta_rate_difference.csv"), index=False)
    # ---- fraction: range across the 7 fractions per rate and the difference
    rows = []
    for r in rates:
        a = res[r]
        m = np.array([a["mean_f"][f] for f in FRACS])
        Bm = np.array([a["bf"][f] for f in FRACS]).T
        good = np.all(np.isfinite(Bm), axis=1)
        rb = Bm[good].max(1) - Bm[good].min(1)
        rows.append(dict(rate=r, fraction_range=np.nanmax(m) - np.nanmin(m), ci95_lo=pct(rb)[0], ci95_hi=pct(rb)[1], n_boot_ok=int(good.sum())))
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "kg_fraction_range_by_rate.csv"), index=False)
    # ---- native point density: mean curve of the slowest rate fitted without averaging (check only)
    nat = []
    for r in rates:
        sd, T, Y = data[r]
        for n in MAIN:
            m = tg_grid(T.mean(0), Y.mean(0), n)
            nat.append(dict(rate=r, points_per_run=T.shape[1], estimator=n, window_range_native=np.nanmax(m) - np.nanmin(m)))
    pd.DataFrame(nat).to_csv(os.path.join(outdir, "kg_window_native_resolution_check.csv"), index=False)
    return cell_df, fr_df, sum_df


def run_window_single(data, outdir, rates, boot=1000, seed=5):
    """EXPLORATORY (added after the window results were seen; not part of the pre-specified design).
    Window sensitivity of single runs: for every run, the range (max - min) of its own Tg over the 12 windows;
    mean and median over runs per rate, and a bootstrap interval of the difference of the means (runs of each
    rate resampled independently). Also the per-window shift (fastest minus slowest rate) of the mean-curve Tg."""
    cells = window_cells()
    rng = np.random.default_rng(seed)
    per, mean = {}, {}
    for r in rates:
        sd, T, Y = data[r][0], *fold(data[r][1], data[r][2])
        per[r] = {n: np.array([tg_grid(T[k], Y[k], n) for k in range(len(sd))]) for n in MAIN}
        mean[r] = {n: tg_grid(T.mean(0), Y.mean(0), n) for n in MAIN}
    r0, r1 = rates[0], rates[-1]
    rows, shift_rows = [], []
    for n in MAIN:
        rg = {}
        for r in rates:
            a = per[r][n]
            full = np.all(np.isfinite(a), axis=1)
            rg[r] = np.array([np.nanmax(p) - np.nanmin(p) if np.isfinite(p).sum() >= 2 else np.nan for p in a])
            rows.append(dict(rate=r, estimator=n, n_runs=len(a), n_runs_all_12_windows_ok=int(full.sum()),
                             single_run_range_mean=np.nanmean(rg[r]), single_run_range_median=np.nanmedian(rg[r]),
                             single_run_range_sd=np.nanstd(rg[r], ddof=1), single_run_range_min=np.nanmin(rg[r]), single_run_range_max=np.nanmax(rg[r])))
        a0, a1 = rg[r0][np.isfinite(rg[r0])], rg[r1][np.isfinite(rg[r1])]
        d = np.array([a0[rng.integers(0, len(a0), len(a0))].mean() - a1[rng.integers(0, len(a1), len(a1))].mean() for _ in range(boot)])
        lo, hi = pct(d)
        rows[-2].update(diff_mean_fast_minus_slow=a0.mean() - a1.mean(), diff_ci95_lo=lo, diff_ci95_hi=hi)
        for j, (h, c) in enumerate(cells):
            shift_rows.append(dict(estimator=n, hot_limit=(1.2 if np.isinf(h) else h), cold_limit=(0.2 if np.isinf(c) else c),
                                   tg_fast=mean[r0][n][j], tg_slow=mean[r1][n][j], shift_fast_minus_slow=mean[r0][n][j] - mean[r1][n][j]))
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "kg_window_single_run_exploratory.csv"), index=False)
    pd.DataFrame(shift_rows).to_csv(os.path.join(outdir, "kg_window_shift_by_window.csv"), index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["rates", "window", "window_single"])
    ap.add_argument("--csv", default=os.path.join("kg_data", "all_curves.csv"))
    ap.add_argument("--outdir", default="kg_rate_analysis_out")
    ap.add_argument("--boot", type=int, default=300)
    ap.add_argument("--rates", default="1e-3,1e-4", help="window mode: the rates to compare (first = fastest)")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    data = load(a.csv)
    t0 = time.time()
    if a.mode == "rates":
        run_rates(data, a.outdir, a.boot)
    else:
        rates = [float(x) for x in a.rates.split(",")]
        for r in rates:
            if not any(np.isclose(r, k) for k in data):
                sys.exit("rate %g is not in %s" % (r, a.csv))
        rates = [min(data, key=lambda k: abs(k - r)) for r in rates]
        if a.mode == "window":
            run_window(data, a.outdir, rates, a.boot)
        else:
            run_window_single(data, a.outdir, rates)
    print("done in %.0f s; files are in %s" % (time.time() - t0, a.outdir))


if __name__ == "__main__":
    main()
