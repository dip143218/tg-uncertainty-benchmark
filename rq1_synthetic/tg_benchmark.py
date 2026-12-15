#!/usr/bin/env python3
"""
tg_benchmark.py - ground-truth benchmark for glass-transition-temperature (Tg)
estimators applied to MD-style density-temperature curves.

WHAT IT DOES
  1. Builds synthetic curves rho(T) whose true Tg is known (5 generators).
  2. Adds MD-like noise: independent noise per point + one constant offset per replica.
  3. Estimates Tg with 6 estimators (bilinear fixed window, bilinear automatic window,
     single change-point, change-point chosen by BIC, hyperbolic, logistic crossover).
  4. Scores bias, RMSE, failure rate (point experiment) and the coverage of a 95 %
     replica-bootstrap interval (coverage experiment).

TRUTH DEFINITION (used for every generator)
  Tg_true = temperature where the glassy and the liquid/rubbery ASYMPTOTE LINES cross.
  Every estimator below is judged against this one definition.  It is a choice: a real
  MD transition is a crossover and has no unique "true" Tg.

IMPORTANT LIMITS
  * Results depend on the generators and parameter ranges below.  A hyperbola-generated
    curve favours the hyperbolic estimator (circularity); that is why there are 5 generators.
  * The estimators here are SIMPLE re-implementations written for this benchmark; they are
    not reproductions of any published code.  "bilinear_auto" and "changepoint_bic" are my
    own simple rules.
  * Nothing here is a finding about real polymers.

QUICK START
  pip install numpy scipy pandas matplotlib
  python tg_benchmark.py --selftest
  python tg_benchmark.py --quick --plot          (writes into the folder quick_out)
  python tg_benchmark.py --point 100 --coverage 40 --boot 100 --workers 4 --plot

OUTPUT FOLDER
  Results go to --outdir.  Default: the current folder, except with --quick, where it is
  quick_out, so a quick test never overwrites the results of a full run.
"""
import argparse
import multiprocessing as mp
import os
import sys
import time
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import least_squares, minimize_scalar
from scipy.special import expit

# ---------------------------------------------------------------- constants
R0 = 1.05           # g/cm3, density where the two asymptote lines cross
ALPHA_R = 5.0e-4    # |d rho / dT| of liquid/rubbery branch, g/cm3/K
ALPHA_G = 2.0e-4    # |d rho / dT| of glassy branch, g/cm3/K
TRANGE = 300.0      # K, width of the simulated temperature window

# ---------------------------------------------------------------- generators
# width = approximate 10-90 % width of the transition in K (curvature level for kink_curv)

def _lines(T, Tg):
    x = T - Tg
    return R0 - ALPHA_G * x, R0 - ALPHA_R * x


def gen_hyperbolic(T, Tg, width):
    x = T - Tg
    b = ALPHA_R - ALPHA_G
    h = width / 2.0
    return R0 - (ALPHA_R - b / 2.0) * x - 0.5 * b * np.sqrt(x ** 2 + h ** 2), Tg


def gen_logistic(T, Tg, width):
    lg, lr = _lines(T, Tg)
    w = expit((T - Tg) / (width / 4.39))
    return (1 - w) * lg + w * lr, Tg


def gen_gompertz(T, Tg, width):
    # asymmetric: long tail on the glassy side, sharp end on the liquid side
    lg, lr = _lines(T, Tg)
    z = np.clip((T - Tg) / (width / 3.0), -50, 50)
    w = 1 - np.exp(-np.exp(z))
    return (1 - w) * lg + w * lr, Tg


def gen_kink_curv(T, Tg, width):
    # sharp kink at Tg, curved glassy branch (curvature level = width / 50)
    x = T - Tg
    kappa = (width / 50.0) * ALPHA_G / 150.0
    return np.where(x >= 0, R0 - ALPHA_R * x, R0 - ALPHA_G * x - kappa * x ** 2), Tg


def gen_relaxation(T, Tg, width):
    # cooling with a fictive temperature Tf that relaxes with tau = exp(-(T-Tg)/s)
    # (units of the 1 K step time).  Truth = limiting Tf, which equals the crossing of
    # the glassy and liquid asymptote lines for this construction.
    s = width / 3.0
    Thi, Tlo = float(T.max()), float(T.min())
    grid = np.arange(Thi, Tlo - 0.5, -1.0)
    Tf = Thi
    rho = np.empty(len(grid))
    for i, Tc in enumerate(grid):
        tau = np.exp(-(Tc - Tg) / s)
        Tf = Tf + (Tc - Tf) * (1.0 - np.exp(-1.0 / tau))
        rho[i] = R0 - ALPHA_R * (Tf - Tg) - ALPHA_G * (Tc - Tf)
    idx = np.rint(Thi - T).astype(int)
    return rho[idx], Tf


GENERATORS = {
    "hyperbolic": gen_hyperbolic,
    "logistic": gen_logistic,
    "gompertz": gen_gompertz,
    "kink_curv": gen_kink_curv,
    "relaxation": gen_relaxation,
}


def make_dataset(gen, width, sigma, dT, n_rep, rng, rep_offset_ratio=0.5):
    """Return T (K), Y (n_rep x n_T densities), tg_true (K)."""
    Tmin = float(np.round(rng.uniform(250, 350)))
    T = Tmin + np.arange(0.0, TRANGE + 1e-9, dT)
    Tg = Tmin + rng.uniform(0.35, 0.65) * TRANGE
    rho0, tg_true = GENERATORS[gen](T, Tg, width)
    offset = rng.normal(0.0, sigma * rep_offset_ratio, size=(n_rep, 1))
    noise = rng.normal(0.0, sigma, size=(n_rep, len(T)))
    return T, rho0[None, :] + offset + noise, float(tg_true)

# ---------------------------------------------------------------- estimators
NAN = float("nan")


def _sane(T, v):
    lo, hi = T.min() - TRANGE, T.max() + TRANGE
    return float(v) if np.isfinite(v) and lo < v < hi else NAN


def _intersect(m1, c1, m2, c2):
    if abs(m1 - m2) < 1e-12:
        return NAN
    return (c2 - c1) / (m1 - m2)


def est_bilinear_fixed(T, y):
    """Straight lines on the lowest and highest 25 % of the temperatures; their crossing."""
    k = max(3, int(round(0.25 * len(T))))
    m1, c1 = np.polyfit(T[:k], y[:k], 1)
    m2, c2 = np.polyfit(T[-k:], y[-k:], 1)
    return _sane(T, _intersect(m1, c1, m2, c2))


def _noise_sigma(y):
    d2 = y[:-2] - 2 * y[1:-1] + y[2:]
    return 1.4826 * np.median(np.abs(d2 - np.median(d2))) / np.sqrt(6.0)


def est_bilinear_auto(T, y, k_sigma=1.5):
    """Grow a straight-line window inward from each end while the residual scatter stays
    within k_sigma times a robust noise estimate; then cross the two lines.  (My own simple rule.)"""
    n = len(T)
    tol = max(k_sigma * _noise_sigma(y), 1e-5)
    nmax = int(0.6 * n)

    def grow(idx_fn):
        m = 4
        while m < nmax:
            ii = idx_fn(m + 1)
            p = np.polyfit(T[ii], y[ii], 1)
            rss = np.sum((y[ii] - np.polyval(p, T[ii])) ** 2)
            if np.sqrt(rss / (len(ii) - 2)) > tol:
                break
            m += 1
        ii = idx_fn(m)
        return np.polyfit(T[ii], y[ii], 1)

    m1, c1 = grow(lambda m: np.arange(0, m))
    m2, c2 = grow(lambda m: np.arange(n - m, n))
    return _sane(T, _intersect(m1, c1, m2, c2))


def _scaled(T, y):
    u = (T - T.min()) / (T.max() - T.min())
    return u, y - y.mean()


def _seg1_rss(u, y, tau):
    X = np.stack([np.ones_like(u), u, np.maximum(u - tau, 0.0)], axis=1)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return float(np.sum((y - X @ beta) ** 2))


def _seg1_best(u, y, ncand=120):
    cand = np.linspace(u[2], u[-3], ncand)
    X = np.stack([np.ones((ncand, len(u))), np.broadcast_to(u, (ncand, len(u))),
                  np.maximum(u[None, :] - cand[:, None], 0.0)], axis=2)
    XtX = np.einsum("kni,knj->kij", X, X)
    Xty = np.einsum("kni,n->ki", X, y)
    beta = np.linalg.solve(XtX, Xty[..., None])[..., 0]
    rss = np.sum((y[None, :] - np.einsum("kni,ki->kn", X, beta)) ** 2, axis=1)
    i = int(np.argmin(rss))
    lo, hi = cand[max(i - 1, 0)], cand[min(i + 1, ncand - 1)]
    r = minimize_scalar(lambda t: _seg1_rss(u, y, t), bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-5})
    return float(r.x), float(r.fun)


def est_changepoint1(T, y):
    """Continuous two-segment line (one change point) fitted by least squares."""
    u, yc = _scaled(T, y)
    tau, _ = _seg1_best(u, yc)
    return _sane(T, T.min() + tau * (T.max() - T.min()))


def est_changepoint_bic(T, y, ncand=70):
    """One OR two change points (continuous), chosen by BIC.  With two, Tg = midpoint.  (My own rule.)"""
    u, yc = _scaled(T, y)
    n = len(u)
    tau1, rss1 = _seg1_best(u, yc)
    cand = np.linspace(u[3], u[-4], ncand)
    i, j = np.triu_indices(ncand, k=3)
    t1, t2 = cand[i], cand[j]
    X = np.stack([np.ones((len(t1), n)), np.broadcast_to(u, (len(t1), n)),
                  np.maximum(u[None, :] - t1[:, None], 0.0),
                  np.maximum(u[None, :] - t2[:, None], 0.0)], axis=2)
    XtX = np.einsum("kni,knj->kij", X, X) + 1e-12 * np.eye(4)[None]
    Xty = np.einsum("kni,n->ki", X, yc)
    beta = np.linalg.solve(XtX, Xty[..., None])[..., 0]
    rss = np.sum((yc[None, :] - np.einsum("kni,ki->kn", X, beta)) ** 2, axis=1)
    b = int(np.argmin(rss))
    floor = 1e-12 * max(np.var(yc) * n, 1e-30)
    bic1 = n * np.log((rss1 + floor) / n) + 4 * np.log(n)
    bic2 = n * np.log((rss[b] + floor) / n) + 6 * np.log(n)
    tau = tau1 if bic1 <= bic2 else 0.5 * (t1[b] + t2[b])
    return _sane(T, T.min() + tau * (T.max() - T.min()))


def _outer_lines(T, y):
    k = max(3, int(round(0.25 * len(T))))
    return np.polyfit(T[:k], y[:k], 1)[0], np.polyfit(T[-k:], y[-k:], 1)[0]


def _fit_crossover(model, T, y, t0, widths, which):
    """Shared least-squares driver for hyperbolic / logistic.  Parameters (all O(1)-O(100)):
    [Tg, R0, a*1e4 (liquid slope), g*1e4 (glassy slope), width-like]."""
    m_lo, m_hi = _outer_lines(T, y)
    a0 = max(-m_hi * 1e4, 0.5)
    g0 = max(-m_lo * 1e4, 0.05)
    rng_T = T.max() - T.min()
    lb = [T.min() + 0.05 * rng_T, y.min() - 0.5, 0.01, 0.0, 0.3]
    ub = [T.max() - 0.05 * rng_T, y.max() + 0.5, 100.0, 100.0, 300.0]
    best = None
    for w0 in widths:
        p0 = [min(max(t0, lb[0] + 1e-6), ub[0] - 1e-6), float(np.interp(t0, T, y)), a0, min(g0, a0), w0]
        p0 = [min(max(v, l + 1e-9), h - 1e-9) for v, l, h in zip(p0, lb, ub)]
        try:
            r = least_squares(lambda p: model(p, T) - y, p0, bounds=(lb, ub), x_scale=[10, 0.01, 1, 1, 10])
        except Exception:
            continue
        if best is None or r.cost < best.cost:
            best = r
    return NAN if best is None else _sane(T, best.x[0])


def _model_hyperbolic(p, T):
    Tg, r0, a, g, h = p
    a *= 1e-4
    b = a - g * 1e-4
    x = T - Tg
    return r0 - (a - b / 2.0) * x - 0.5 * b * np.sqrt(x ** 2 + h ** 2)


def _model_logistic(p, T):
    Tg, r0, a, g, s = p
    x = T - Tg
    w = expit(x / s)
    return (1 - w) * (r0 - g * 1e-4 * x) + w * (r0 - a * 1e-4 * x)


def est_hyperbolic(T, y):
    """Hyperbola with two asymptotes (same functional form as Patrone et al. / the OPC report);
    Tg = hyperbola centre.  Least squares with bounds; 2 starting widths."""
    t0 = est_changepoint1(T, y)
    if not np.isfinite(t0):
        t0 = float(T.mean())
    return _fit_crossover(_model_hyperbolic, T, y, t0, (10.0, 40.0), "hyp")


def est_logistic(T, y):
    """Two straight lines blended by a logistic weight; Tg = logistic midpoint (lines cross there)."""
    t0 = est_changepoint1(T, y)
    if not np.isfinite(t0):
        t0 = float(T.mean())
    return _fit_crossover(_model_logistic, T, y, t0, (5.0, 20.0), "log")


ESTIMATORS = {
    "bilinear_fixed": est_bilinear_fixed,
    "bilinear_auto": est_bilinear_auto,
    "changepoint_1": est_changepoint1,
    "changepoint_bic": est_changepoint_bic,
    "hyperbolic": est_hyperbolic,
    "logistic": est_logistic,
}


def safe_estimate(est, T, y):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            with np.errstate(all="ignore"):
                return float(est(T, y))
        except Exception:
            return NAN


def bootstrap_interval(est, T, Y, n_boot, rng, level=0.95):
    """Resample replicas with replacement, re-estimate on each mean curve, percentile interval."""
    R = Y.shape[0]
    vals = []
    for _ in range(n_boot):
        v = safe_estimate(est, T, Y[rng.integers(0, R, R)].mean(axis=0))
        if np.isfinite(v):
            vals.append(v)
    if len(vals) < max(10, n_boot // 2):
        return NAN, NAN
    a = (1 - level) / 2 * 100
    lo, hi = np.percentile(vals, [a, 100 - a])
    return float(lo), float(hi)

# ---------------------------------------------------------------- experiments
WIDTHS = (5.0, 15.0, 30.0)
SIGMAS = (0.001, 0.003, 0.008)      # g/cm3 per replica per temperature
DTS = (10.0, 20.0)                   # K between simulated temperatures


def _job(args):
    cond, rep, seed, n_rep, n_boot = args
    gen, width, sigma, dT = cond
    rng = np.random.default_rng([seed, rep, int(width), int(sigma * 1e4), int(dT), sum(map(ord, gen))])
    T, Y, truth = make_dataset(gen, width, sigma, dT, n_rep, rng)
    ymean = Y.mean(axis=0)
    rows = []
    for name, est in ESTIMATORS.items():
        v = safe_estimate(est, T, ymean)
        row = dict(generator=gen, width=width, sigma=sigma, dT=dT, rep=rep, estimator=name,
                   truth=truth, estimate=v)
        if n_boot:
            row["lo"], row["hi"] = bootstrap_interval(est, T, Y, n_boot, rng)
        rows.append(row)
    return rows


def run_experiment(conds, n_data, n_rep, n_boot, workers, seed=0):
    jobs = [(c, r, seed, n_rep, n_boot) for c in conds for r in range(n_data)]
    t0 = time.time()
    if workers > 1:
        method = "spawn" if sys.platform.startswith("win") else "fork"   # Windows has no fork
        with mp.get_context(method).Pool(workers) as pool:
            out = pool.map(_job, jobs, chunksize=max(1, len(jobs) // (workers * 8)))
    else:
        out = [_job(j) for j in jobs]
    df = pd.DataFrame([r for rows in out for r in rows])
    df["error"] = df["estimate"] - df["truth"]
    print(f"  {len(jobs)} datasets x {len(ESTIMATORS)} estimators in {time.time() - t0:.0f} s")
    return df


def summarize(df, by=("generator", "estimator")):
    rows = []
    for key, d in df.groupby(list(by)):
        key = key if isinstance(key, tuple) else (key,)
        err = d["error"].dropna()
        row = dict(zip(by, key))
        row.update(
            n=len(d),
            fail_rate=float(d["estimate"].isna().mean()),
            bias_K=float(err.mean()),
            rmse_K=float(np.sqrt((err ** 2).mean())),
            median_abs_err_K=float(err.abs().median()),
            share_err_over_25K=float((d["error"].abs() > 25).mean()),
        )
        if "lo" in d:
            ok = d["lo"].notna()
            row["coverage"] = float(((d["lo"] <= d["truth"]) & (d["truth"] <= d["hi"]))[ok].mean())
            row["mean_width_K"] = float((d["hi"] - d["lo"]).mean())
        rows.append(row)
    return pd.DataFrame(rows)

# ---------------------------------------------------------------- plot
GEN_LABELS = {"hyperbolic": "hyperbolic", "logistic": "logistic", "gompertz": "asymmetric",
              "kink_curv": "kink + curved glass", "relaxation": "relaxation kinetics"}
EST_ORDER = list(ESTIMATORS)


def _heat(ax, M, rows, cols, fmt, cmap, vmin, vmax):
    im = ax.imshow(M, cmap=cmap, vmin=vmin, vmax=vmax, aspect="auto")
    ax.set_xticks(range(len(cols)))
    ax.set_xticklabels([GEN_LABELS[c] for c in cols], rotation=35, ha="right")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows)
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            if np.isfinite(v):
                r, g, b, _ = im.cmap(im.norm(v))
                colour = "white" if 0.299 * r + 0.587 * g + 0.114 * b < 0.5 else "black"
            else:
                colour = "black"
            ax.text(j, i, "n/a" if not np.isfinite(v) else fmt(v), ha="center", va="center", color=colour)
    return im


def plot_summary(point_df, cover_df, out_png, figsize=(7.2, 3.3), close=True):
    import matplotlib.pyplot as plt
    gens = list(GENERATORS)
    fig, axes = plt.subplots(1, 2, figsize=figsize, constrained_layout=True)
    P = summarize(point_df).pivot(index="estimator", columns="generator", values="rmse_K").loc[EST_ORDER, gens]
    C = summarize(cover_df).pivot(index="estimator", columns="generator", values="coverage").loc[EST_ORDER, gens]
    fmt_r = lambda v: f"{v:.0f}" if v >= 10 else f"{v:.1f}"
    im0 = _heat(axes[0], P.values, EST_ORDER, gens, fmt_r, "viridis_r", 0, float(np.nanmax(P.values)))
    axes[0].set_title("Typical error of the estimated Tg")
    cb0 = fig.colorbar(im0, ax=axes[0], shrink=0.85)
    cb0.set_label("RMSE (K), lower is better")
    im1 = _heat(axes[1], C.values, EST_ORDER, gens, lambda v: f"{v:.2f}", "viridis", 0, 1)
    axes[1].set_title("Share of 95% intervals containing the true Tg")
    axes[1].set_yticklabels([])
    cb1 = fig.colorbar(im1, ax=axes[1], shrink=0.85)
    cb1.set_label("coverage (nominal 0.95)")
    cb1.set_ticks([0, 0.25, 0.5, 0.75, 0.95])
    fig.savefig(out_png, dpi=300)
    if close:
        plt.close(fig)
    return fig

# ---------------------------------------------------------------- self-test
def selftest():
    print("Noise-free check at width 15 K, spacing 10 K: error = estimate - truth (K)")
    rng = np.random.default_rng(1)
    hdr = "generator".ljust(12) + "truth".rjust(8) + "".join(n[:10].rjust(12) for n in ESTIMATORS)
    print(hdr)
    for gen in GENERATORS:
        T, Y, truth = make_dataset(gen, 15.0, 0.0, 10.0, 1, rng, rep_offset_ratio=0.0)
        errs = [safe_estimate(e, T, Y[0]) - truth for e in ESTIMATORS.values()]
        print(gen.ljust(12) + f"{truth:8.1f}" + "".join(f"{e:12.1f}" for e in errs))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--quick", action="store_true", help="tiny sweep, a few minutes at most")
    ap.add_argument("--point", type=int, default=0, help="datasets per condition, point-accuracy sweep")
    ap.add_argument("--coverage", type=int, default=0, help="datasets per condition, coverage sweep")
    ap.add_argument("--boot", type=int, default=50, help="bootstrap resamples per dataset")
    ap.add_argument("--replicas", type=int, default=5)
    ap.add_argument("--workers", type=int, default=max(1, (mp.cpu_count() or 2) - 1))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--plot", action="store_true")
    ap.add_argument("--outdir", default=None,
                    help="folder for the output files (default: current folder; with --quick: quick_out)")
    a = ap.parse_args()
    if a.selftest:
        selftest()
        return
    if a.quick:
        a.point, a.coverage, a.boot = 5, 4, 30
    outdir = a.outdir if a.outdir else ("quick_out" if a.quick else ".")
    os.makedirs(outdir, exist_ok=True)

    def out(name):
        return os.path.join(outdir, name)

    gens = list(GENERATORS)
    point_conds = [(g, w, s, d) for g in gens for w in WIDTHS for s in SIGMAS for d in DTS]
    cover_conds = [(g, w, 0.003, 10.0) for g in gens for w in (WIDTHS[0], WIDTHS[2])]
    pdf = cdf = None
    if a.point:
        print(f"Point-accuracy sweep: {len(point_conds)} conditions x {a.point} datasets")
        pdf = run_experiment(point_conds, a.point, a.replicas, 0, a.workers, a.seed)
        pdf.to_csv(out("point_results_raw.csv"), index=False)
        summarize(pdf).to_csv(out("point_summary.csv"), index=False)
    if a.coverage:
        print(f"Coverage sweep: {len(cover_conds)} conditions x {a.coverage} datasets x {a.boot} bootstraps")
        cdf = run_experiment(cover_conds, a.coverage, a.replicas, a.boot, a.workers, a.seed + 1)
        cdf.to_csv(out("coverage_results_raw.csv"), index=False)
        summarize(cdf).to_csv(out("coverage_summary.csv"), index=False)
    if a.plot and pdf is not None and cdf is not None:
        plot_summary(pdf, cdf, out("tg_benchmark_summary.png"))
        print("wrote " + out("tg_benchmark_summary.png"))
    if pdf is not None or cdf is not None:
        print("output folder: " + os.path.abspath(outdir))


if __name__ == "__main__":
    main()
