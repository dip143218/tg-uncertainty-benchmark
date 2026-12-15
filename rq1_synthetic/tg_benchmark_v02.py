#!/usr/bin/env python3
"""
tg_benchmark_v02.py - v0.2 additions to the Tg benchmark.

tg_benchmark.py (v0.1) is NOT changed.  This file imports it, so every v0.1 result stays
reproducible.  Keep both files in the same folder.

NEW IN v0.2
  1. Noise-model option.  "homo" = v0.1 (same noise sd at every temperature).
     "hetero" = noise sd grows with temperature as T**1.25, scaled so that the sd at the centre
     of the temperature window equals the nominal sigma.  The exponent 5/4 is the one in the noise
     model of Patrone & Dienstfrey 2018 (Rev. Comput. Chem.; checked against the text of the arXiv
     v1 version, sigma_j = T_j**p * sigma_*, p = 5/4; the authors say p matters little for 1/2 to 2).
     Only the shape T**1.25 is taken from them; the scale (nominal sigma at the window centre) is mine.
     The per-replica constant offset (sd = sigma/2) is kept in both models.
  2. Replica-count scan: 3, 5, 10, 20 replicas.  Point accuracy and 95 % bootstrap coverage.
     Conditions: 5 generators x widths 5/15/30 K (point) or 5/30 K (coverage), sigma 0.003, spacing 10 K.
  3. Noise-model check: v0.1 point grid at 10 K spacing, homo and hetero on the SAME random draws
     (paired: hetero only rescales the noise), 5 replicas.
  4. Two figures: bias and RMSE against transition width; RMSE and coverage against replica count.

USAGE
  python tg_benchmark_v02.py --selftest
  python tg_benchmark_v02.py --replica-point 100 --noise-check 100 --workers 2 --outdir v02_out
  python tg_benchmark_v02.py --replica-coverage 40 --boot 100 --workers 2 --outdir v02_out
  python tg_benchmark_v02.py --figures --outdir v02_out --v01-point point_results_raw.csv

  The coverage scan takes about 30-40 minutes on 2 cores (1,600 datasets x 100 bootstraps x 6
  estimators).  It writes one CSV per replica count and skips counts that already have a file,
  so you can stop it and start it again.  --replica-list 10,20 runs only some counts.
  --figures needs the v0.1 raw point CSV only for the width figure.
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # also works with python -I
import tg_benchmark as tgb                                          # noqa: E402

P_HETERO = 1.25
REPLICAS = (3, 5, 10, 20)

# ---------------------------------------------------------------- data with a noise option
def make_dataset_v2(gen, width, sigma, dT, n_rep, rng, noise="homo", rep_offset_ratio=0.5):
    """Same draws, in the same order, as tg_benchmark.make_dataset; 'hetero' only rescales the noise."""
    Tmin = float(np.round(rng.uniform(250, 350)))
    T = Tmin + np.arange(0.0, tgb.TRANGE + 1e-9, dT)
    Tg = Tmin + rng.uniform(0.35, 0.65) * tgb.TRANGE
    rho0, tg_true = tgb.GENERATORS[gen](T, Tg, width)
    offset = rng.normal(0.0, sigma * rep_offset_ratio, size=(n_rep, 1))
    base = rng.normal(0.0, sigma, size=(n_rep, len(T)))
    if noise == "hetero":
        scale = (T / (Tmin + 0.5 * tgb.TRANGE)) ** P_HETERO
    elif noise == "homo":
        scale = np.ones_like(T)
    else:
        raise ValueError("noise must be 'homo' or 'hetero'")
    return T, rho0[None, :] + offset + base * scale[None, :], float(tg_true)


def _job2(args):
    cond, rep, seed, n_rep, n_boot, noise = args
    gen, width, sigma, dT = cond
    # the noise model is NOT in the seed: homo and hetero use identical random draws (paired)
    rng = np.random.default_rng([seed, rep, int(width), int(sigma * 1e4), int(dT),
                                 sum(map(ord, gen)), n_rep])
    T, Y, truth = make_dataset_v2(gen, width, sigma, dT, n_rep, rng, noise)
    ymean = Y.mean(axis=0)
    rows = []
    for name, est in tgb.ESTIMATORS.items():
        v = tgb.safe_estimate(est, T, ymean)
        row = dict(generator=gen, width=width, sigma=sigma, dT=dT, rep=rep, n_rep=n_rep,
                   noise=noise, estimator=name, truth=truth, estimate=v)
        if n_boot:
            row["lo"], row["hi"] = tgb.bootstrap_interval(est, T, Y, n_boot, rng)
        rows.append(row)
    return rows


def run_experiment2(conds, n_data, n_rep, n_boot, workers, seed=0, noise="homo"):
    jobs = [(c, r, seed, n_rep, n_boot, noise) for c in conds for r in range(n_data)]
    t0 = time.time()
    if workers > 1:
        method = "spawn" if sys.platform.startswith("win") else "fork"
        with mp.get_context(method).Pool(workers) as pool:
            out = pool.map(_job2, jobs, chunksize=max(1, len(jobs) // (workers * 8)))
    else:
        out = [_job2(j) for j in jobs]
    df = pd.DataFrame([r for rows in out for r in rows])
    df["error"] = df["estimate"] - df["truth"]
    print(f"  n_rep={n_rep} noise={noise}: {len(jobs)} datasets x {len(tgb.ESTIMATORS)} estimators "
          f"in {time.time() - t0:.0f} s", flush=True)
    return df


# ---------------------------------------------------------------- figures
# Colour = estimator family (blue: bilinear, vermillion/orange: change-point, green/purple: crossover
# fits); line style separates the two members of a family.  Okabe-Ito colours.
EST_STYLE = {
    "bilinear_fixed": ("#0072B2", "-", "o"),
    "bilinear_auto": ("#56B4E9", "--", "s"),
    "changepoint_1": ("#D55E00", "-", "o"),
    "changepoint_bic": ("#E69F00", "--", "s"),
    "hyperbolic": ("#009E73", "-", "o"),
    "logistic": ("#CC79A7", "--", "s"),
}


def _legend(fig):
    from matplotlib.lines import Line2D
    handles = [Line2D([0], [0], color=c, ls=ls, marker=mk, ms=3, lw=1.2)
               for c, ls, mk in (EST_STYLE[e] for e in tgb.ESTIMATORS)]
    fig.legend(handles, list(tgb.ESTIMATORS), loc="outside upper center", ncol=3, frameon=False)


def plot_width_figure(point_df, out_png=None, figsize=(7.2, 4.6)):
    """Bias (top row) and RMSE (bottom row) against transition width, one column per generator.
    Each point pools the other factors (3 noise levels x 2 spacings x 100 datasets in the v0.1 sweep)."""
    import matplotlib.pyplot as plt
    gens = list(tgb.GENERATORS)
    S = tgb.summarize(point_df, by=("generator", "width", "estimator"))
    fig, axes = plt.subplots(2, len(gens), figsize=figsize, sharex=True, sharey="row",
                             constrained_layout=True)
    for j, g in enumerate(gens):
        for i, (col, ylab) in enumerate((("bias_K", "bias (K)"), ("rmse_K", "RMSE (K)"))):
            ax = axes[i, j]
            if i == 0:
                ax.axhline(0, color="0.6", lw=0.6)
                ax.set_title(tgb.GEN_LABELS[g])
            for est in tgb.ESTIMATORS:
                d = S[(S["generator"] == g) & (S["estimator"] == est)].sort_values("width")
                c, ls, mk = EST_STYLE[est]
                ax.plot(d["width"], d[col], color=c, ls=ls, marker=mk, ms=3, lw=1.2)
            ax.set_xticks(tgb.WIDTHS)
            ax.margins(0.08)
            if j == 0:
                ax.set_ylabel(ylab)
    fig.supxlabel("transition width, 10-90 % (K)")
    _legend(fig)
    if out_png:
        fig.savefig(out_png, dpi=300)
    return fig


def plot_replica_figure(point_df, cover_df, out_png=None, figsize=(7.2, 3.0)):
    """RMSE and 95 % interval coverage against the number of replicas, pooled over generators and widths."""
    import matplotlib.pyplot as plt
    from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
    P = tgb.summarize(point_df, by=("n_rep", "estimator"))
    C = tgb.summarize(cover_df, by=("n_rep", "estimator"))
    fig, axes = plt.subplots(1, 2, figsize=figsize, constrained_layout=True)
    for est in tgb.ESTIMATORS:
        c, ls, mk = EST_STYLE[est]
        for ax, S, col in ((axes[0], P, "rmse_K"), (axes[1], C, "coverage")):
            d = S[S["estimator"] == est].sort_values("n_rep")
            ax.plot(d["n_rep"], d[col], color=c, ls=ls, marker=mk, ms=3, lw=1.2)
    axes[1].axhline(0.95, color="0.5", lw=0.7)
    axes[1].text(0.02, 0.955, "nominal 0.95", transform=axes[1].get_yaxis_transform(),
                 color="0.35", va="bottom", ha="left")
    axes[0].set_ylabel("RMSE (K)")
    axes[1].set_ylabel("coverage of the 95% interval")
    axes[0].set_title("Typical error of the estimated Tg")
    axes[1].set_title("Share of 95% intervals containing the true Tg")
    for ax in axes:
        ax.set_xscale("log")
        ax.xaxis.set_major_locator(FixedLocator(REPLICAS))
        ax.xaxis.set_major_formatter(FixedFormatter([str(n) for n in REPLICAS]))
        ax.xaxis.set_minor_locator(NullLocator())
        ax.set_xlabel("replicas averaged per dataset")
        ax.margins(0.06)
    axes[1].set_ylim(0, 1.02)
    _legend(fig)
    if out_png:
        fig.savefig(out_png, dpi=300)
    return fig


# ---------------------------------------------------------------- self-test
def selftest():
    print("v0.2 self-test")
    # 1. homo noise reproduces the v0.1 data generator exactly
    for gen in tgb.GENERATORS:
        a = tgb.make_dataset(gen, 15.0, 0.003, 10.0, 5, np.random.default_rng(7))
        b = make_dataset_v2(gen, 15.0, 0.003, 10.0, 5, np.random.default_rng(7), "homo")
        same = np.array_equal(a[0], b[0]) and np.allclose(a[1], b[1], rtol=0, atol=0) and a[2] == b[2]
        print(f"  homo == v0.1 data, {gen:<11}: {same}")
        assert same
    # 2. hetero noise sd ratio between the hot and the cold end equals (T_hot / T_cold) ** 1.25
    #    (replica offset switched off here: it adds a constant sd in quadrature and would hide the ratio)
    T, Y, _ = make_dataset_v2("hyperbolic", 15.0, 0.003, 300.0, 20000, np.random.default_rng(3), "hetero",
                              rep_offset_ratio=0.0)
    sd = Y.std(axis=0)
    expect = (T[-1] / T[0]) ** P_HETERO
    print(f"  hetero sd ratio hot/cold: {sd[-1] / sd[0]:.3f}, expected {expect:.3f}")
    assert abs(sd[-1] / sd[0] - expect) / expect < 0.03
    # 3. hetero keeps the sd at the centre of the window at the nominal sigma (offset off)
    T, Y, _ = make_dataset_v2("hyperbolic", 15.0, 0.003, 150.0, 20000, np.random.default_rng(4), "hetero",
                              rep_offset_ratio=0.0)
    mid_sd = Y.std(axis=0)[1]
    print(f"  hetero sd at the window centre: {mid_sd:.5f} (nominal sigma 0.00300)")
    assert abs(mid_sd - 0.003) / 0.003 < 0.03
    # 4. one dataset end to end
    rows = _job2((("hyperbolic", 15.0, 0.003, 10.0), 0, 0, 5, 10, "hetero"))
    print("  one dataset, hetero, 5 replicas, 10 bootstraps:")
    for r in rows:
        print(f"    {r['estimator']:<16} estimate {r['estimate']:7.1f}  truth {r['truth']:7.1f}  "
              f"interval [{r['lo']:.1f}, {r['hi']:.1f}]")
    print("self-test passed")


# ---------------------------------------------------------------- main
def _per_count(out, stem, conds, n_data, n_boot, reps, workers, seed, force):
    frames = []
    for n in reps:
        f = out(f"{stem}_N{n}.csv")
        if os.path.exists(f) and not force:
            print(f"  {f} exists, skipped", flush=True)
            frames.append(pd.read_csv(f))
            continue
        df = run_experiment2(conds, n_data, n, n_boot, workers, seed, "homo")
        df.to_csv(f, index=False)
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--replica-point", type=int, default=0, help="datasets per condition, point scan")
    ap.add_argument("--replica-coverage", type=int, default=0, help="datasets per condition, coverage scan")
    ap.add_argument("--noise-check", type=int, default=0, help="datasets per condition, homo vs hetero")
    ap.add_argument("--boot", type=int, default=100)
    ap.add_argument("--replica-list", default=",".join(map(str, REPLICAS)))
    ap.add_argument("--workers", type=int, default=max(1, (mp.cpu_count() or 2) - 1))
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--outdir", default="v02_out")
    ap.add_argument("--force", action="store_true", help="recompute counts that already have a CSV")
    ap.add_argument("--figures", action="store_true")
    ap.add_argument("--v01-point", default=None, help="point_results_raw.csv of the v0.1 sweep (width figure)")
    a = ap.parse_args()
    if a.selftest:
        selftest()
        return
    os.makedirs(a.outdir, exist_ok=True)
    out = lambda name: os.path.join(a.outdir, name)
    reps = [int(x) for x in a.replica_list.split(",")]
    gens = list(tgb.GENERATORS)

    if a.replica_point:
        conds = [(g, w, 0.003, 10.0) for g in gens for w in tgb.WIDTHS]
        print(f"Replica scan, point accuracy: {len(conds)} conditions x {a.replica_point} datasets, replicas {reps}")
        df = _per_count(out, "replica_point", conds, a.replica_point, 0, reps, a.workers, a.seed, a.force)
        df.to_csv(out("replica_point_raw.csv"), index=False)
        tgb.summarize(df, by=("n_rep", "estimator")).to_csv(out("replica_point_summary.csv"), index=False)
        tgb.summarize(df, by=("n_rep", "generator", "estimator")).to_csv(
            out("replica_point_by_generator.csv"), index=False)

    if a.noise_check:
        conds = [(g, w, s, 10.0) for g in gens for w in tgb.WIDTHS for s in tgb.SIGMAS]
        print(f"Noise-model check: {len(conds)} conditions x {a.noise_check} datasets, 5 replicas")
        frames = [run_experiment2(conds, a.noise_check, 5, 0, a.workers, a.seed, nz) for nz in ("homo", "hetero")]
        df = pd.concat(frames, ignore_index=True)
        df.to_csv(out("noise_check_raw.csv"), index=False)
        tgb.summarize(df, by=("noise", "estimator")).to_csv(out("noise_check_summary.csv"), index=False)
        tgb.summarize(df, by=("noise", "generator", "estimator")).to_csv(
            out("noise_check_by_generator.csv"), index=False)

    if a.replica_coverage:
        conds = [(g, w, 0.003, 10.0) for g in gens for w in (tgb.WIDTHS[0], tgb.WIDTHS[2])]
        print(f"Replica scan, coverage: {len(conds)} conditions x {a.replica_coverage} datasets x "
              f"{a.boot} bootstraps, replicas {reps}")
        df = _per_count(out, "replica_coverage", conds, a.replica_coverage, a.boot, reps, a.workers,
                        a.seed + 1, a.force)
        df.to_csv(out("replica_coverage_raw.csv"), index=False)
        tgb.summarize(df, by=("n_rep", "estimator")).to_csv(out("replica_coverage_summary.csv"), index=False)
        tgb.summarize(df, by=("n_rep", "generator", "estimator")).to_csv(
            out("replica_coverage_by_generator.csv"), index=False)

    if a.figures:
        import matplotlib
        matplotlib.use("Agg")
        if a.v01_point:
            plot_width_figure(pd.read_csv(a.v01_point), out("fig_width.png"))
            print("wrote " + out("fig_width.png"))
        if os.path.exists(out("replica_point_raw.csv")) and os.path.exists(out("replica_coverage_raw.csv")):
            plot_replica_figure(pd.read_csv(out("replica_point_raw.csv")),
                                pd.read_csv(out("replica_coverage_raw.csv")), out("fig_replicas.png"))
            print("wrote " + out("fig_replicas.png"))
    print("output folder: " + os.path.abspath(a.outdir))


if __name__ == "__main__":
    main()
