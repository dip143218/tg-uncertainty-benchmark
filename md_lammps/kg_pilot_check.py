#!/usr/bin/env python3
"""
kg_pilot_check.py - acceptance check (criteria C1, C2, C3 of analysis_plan.md) for finished stiff20 runs.

It does NOT compute any Tg. It only reads, for each run folder <root>/<system>_r<rate>_s<seed>:
  rho_T.csv, log.lammps, run_T1.2.data, run_T0.2.data, run_final.data
and prints, per run, PASS or FAIL for
  C1  bookkeeping: LAMMPS finished without error, expected number of density points, finite values, first T within 0.02
      of 1.2, last T within 0.01 of 0.2, run_T0.2.data and run_final.data agree (positions within 1e-6 after sorting by atom id),
      2,000 atoms, 1,900 bonds, longest bond below 1.5 (FENE limit);
  C2  density smoothness: statistic D (largest jump between straight lines fitted to 25 points before and after a boundary,
      400-point curve, T between 0.25 and 1.0) not above the threshold of the rate (0.01095 at 1e-3, 0.00651 at 2e-4, 0.00477 at 1e-4);
  C3  structure (kg_structure_check.py, criteria S1 to S4 with the rise criteria, from the run's own T = 1.2 and T = 0.2 snapshots).
A run that fails any criterion is FLAGGED (it is not removed; see the plan, section 7).

Usage
  python kg_pilot_check.py --root kg_data_stiff20 --system stiff20 --rate 1e-4 --seeds 1,2          # pilot
  python kg_pilot_check.py --root kg_data_stiff20 --system stiff20 --rate 2e-4 --seeds 1-10         # main runs
  python kg_pilot_check.py --selftest kg_all_curves_four_rates.csv      # reproduces the flex20 reference values of D
Writes <root>/screen_<system>_r<rate>.csv and, in each run folder, structure_gr.csv (g(r) at T = 1.2 and T = 0.2).
Keep kg_structure_check.py in the same folder. Needs numpy and scipy.
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kg_structure_check as S  # noqa: E402

NPTS = 400
H = 25
D_THRESHOLD = {1e-3: 0.01095, 5e-4: 0.00777, 2e-4: 0.00651, 1e-4: 0.00477}      # 2 x the largest flex20 value at that rate
D_FLEX20_MAX = {1e-3: 0.00547, 5e-4: 0.00388, 2e-4: 0.00325, 1e-4: 0.00238}      # reference values for the self-test
T_FIRST, T_LAST = 1.2, 0.2


def parse_seeds(text):
    seeds = []
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-")
            seeds.extend(range(int(a), int(b) + 1))
        else:
            seeds.append(int(part))
    return seeds


def fold(T, Y, n=NPTS):
    """Average neighbouring points down to n points (same rule as fold() in kg_rate_analysis.py)."""
    T, Y = np.asarray(T, float), np.asarray(Y, float)
    k = len(T) // n
    if k * n != len(T):
        raise ValueError("points per run (%d) is not a multiple of %d" % (len(T), n))
    return T.reshape(n, k).mean(1), Y.reshape(n, k).mean(1)


def jump_stat(T, y, h=H, tmin=0.25, tmax=1.0):
    """D: largest |jump| between a line fitted to the h points before and one fitted to the h points after a boundary (400-point curve)."""
    n = len(y)
    x = np.arange(n, dtype=float)
    best = 0.0
    for i in range(h, n - h + 1):
        tb = 0.5 * (T[i - 1] + T[i])
        if not (tmin <= tb <= tmax):
            continue
        a = np.polyfit(x[i - h:i], y[i - h:i], 1)
        b = np.polyfit(x[i:i + h], y[i:i + h], 1)
        best = max(best, abs(np.polyval(b, i - 0.5) - np.polyval(a, i - 0.5)))
    return best


def threshold_for(rate):
    for r, v in D_THRESHOLD.items():
        if abs(rate - r) <= 1e-6 * max(rate, r):
            return v
    return None


def expected_points(rate):
    return round((T_FIRST - T_LAST) / (rate * 0.005)) // 500


def check_run(wd, rate, nbeads=2000, nbonds=1900):
    """Returns (record dict, list of (criterion, detail, ok))."""
    out, rec = [], {}
    # ---- C1
    c1 = []
    logp = os.path.join(wd, "log.lammps")
    log = open(logp, errors="replace").read() if os.path.exists(logp) else ""
    c1.append(("log: no ERROR and a 'Total wall time' line", bool(log) and "ERROR" not in log and "Total wall time" in log))
    csvp = os.path.join(wd, "rho_T.csv")
    if not os.path.exists(csvp):
        c1.append(("rho_T.csv exists", False))
        rec["c1"] = False
        out.append(("C1", "; ".join(f"{n}: {'ok' if ok else 'FAIL'}" for n, ok in c1), False))
        return rec, out
    a = np.loadtxt(csvp, delimiter=",", skiprows=1)
    T, rho = a[:, 0], a[:, 1]
    exp_n = expected_points(rate)
    c1.append((f"{len(T)} density points (expected {exp_n})", len(T) == exp_n))
    c1.append(("all values finite", bool(np.all(np.isfinite(a)))))
    c1.append((f"first T {T[0]:.4f} (1.2 +- 0.02)", abs(T[0] - T_FIRST) <= 0.02))
    c1.append((f"last T {T[-1]:.4f} (0.2 +- 0.01)", abs(T[-1] - T_LAST) <= 0.01))
    rec.update(n_points=len(T), T_first=T[0], T_last=T[-1], rho_first=rho[0], rho_last=rho[-1])
    p_hot, p_cold, p_fin = (os.path.join(wd, f) for f in ("run_T1.2.data", "run_T0.2.data", "run_final.data"))
    have = all(os.path.exists(p) for p in (p_hot, p_cold, p_fin))
    c1.append(("snapshots run_T1.2.data, run_T0.2.data, run_final.data exist", have))
    if have:
        sh, sc, sf = S.read_snapshot(p_hot), S.read_snapshot(p_cold), S.read_snapshot(p_fin)
        same = (sc["pos"].shape == sf["pos"].shape and np.allclose(sc["pos"], sf["pos"], atol=1e-6) and np.allclose(sc["L"], sf["L"], atol=1e-9))
        c1.append(("run_T0.2.data and run_final.data agree", bool(same)))
        c1.append((f"{len(sc['pos'])} atoms, {len(sc['bonds'])} bonds (expected {nbeads}, {nbonds})", len(sc["pos"]) == nbeads and len(sc["bonds"]) == nbonds and len(sh["pos"]) == nbeads))
        blen = max(np.linalg.norm(s_["pos"][s_["bonds"][:, 1]] - s_["pos"][s_["bonds"][:, 0]], axis=1).max() for s_ in (sh, sc))
        c1.append((f"longest bond {blen:.3f} (below 1.5)", blen < 1.5))
    c1_ok = all(ok for _, ok in c1)
    out.append(("C1", "; ".join(f"{n}: {'ok' if ok else 'FAIL'}" for n, ok in c1), c1_ok))
    rec["c1"] = c1_ok
    # ---- C2 (needs the right number of points)
    thr = threshold_for(rate)
    try:
        Tf, Yf = fold(T, rho)
        D = jump_stat(Tf, Yf)
        c2_ok = thr is not None and D <= thr
        out.append(("C2", f"D = {D:.5f}, threshold {thr}", c2_ok))
        rec.update(D=D, D_threshold=thr)
    except ValueError as e:
        c2_ok = False
        out.append(("C2", str(e), False))
        rec.update(D=np.nan, D_threshold=thr)
    rec["c2"] = c2_ok
    # ---- C3
    if have:
        m_hot, (r, g_hot) = S.metrics_from_arrays(sh["L"], sh["lo"], sh["pos"], sh["mol"], sh["bonds"], sh["ids"])
        m_cold, (_, g_cold) = S.metrics_from_arrays(sc["L"], sc["lo"], sc["pos"], sc["mol"], sc["bonds"], sc["ids"])
        rows = S.evaluate_pair(m_hot, m_cold)
        c3_ok = all(p for *_, p in rows)
        out.append(("C3", "; ".join(f"{n} {v:.3f} (limit {l:.3f}) {'ok' if p else 'FAIL'}" for n, v, l, p in rows), c3_ok))
        for k in ("p2_bond", "p2_end", "s_loc", "q6_frac", "g_max"):
            rec[k + "_T1.2"], rec[k + "_T0.2"] = m_hot[k], m_cold[k]
        rec["bond_len_max"] = max(m_hot["bond_len_max"], m_cold["bond_len_max"])
        for n, v, l, p in rows:
            rec["pass " + n] = bool(p)
        with open(os.path.join(wd, "structure_gr.csv"), "w") as fh:
            fh.write("r,g_T1.2,g_T0.2\n")
            for k in range(len(r)):
                fh.write(f"{r[k]:.4f},{g_hot[k]:.5f},{g_cold[k]:.5f}\n")
    else:
        c3_ok = False
        out.append(("C3", "snapshots missing", False))
    rec["c3"] = c3_ok
    rec["flagged"] = not (c1_ok and c2_ok and c3_ok)
    return rec, out


def selftest(csv):
    import pandas as pd
    df = pd.read_csv(csv)
    ok_all = True
    print("flex20 reference values of D (must reproduce the plan: 0.00547, 0.00388, 0.00325, 0.00238):")
    for r in sorted(df["rate"].unique(), reverse=True):
        g = df[np.isclose(df["rate"], r)]
        ds = []
        for s in sorted(g["seed"].unique()):
            gg = g[g["seed"] == s]
            Tf, Yf = fold(gg["T"].to_numpy(), gg["rho"].to_numpy())
            ds.append(jump_stat(Tf, Yf))
        ref = [v for k, v in D_FLEX20_MAX.items() if abs(k - r) <= 1e-6 * r][0]
        thr = threshold_for(r)
        good = abs(max(ds) - ref) < 6e-6 and abs(2 * max(ds) - thr) < 1.1e-5
        ok_all = ok_all and good
        print(f"  rate {r:g}: {len(ds)} runs, median {np.median(ds):.5f}, max {max(ds):.5f} (reference {ref}), 2 x max {2*max(ds):.5f} (threshold {thr})  {'OK' if good else 'MISMATCH'}")
    print("SELFTEST:", "PASS" if ok_all else "FAIL")
    return 0 if ok_all else 1


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--root", default="kg_data_stiff20")
    ap.add_argument("--system", default="stiff20")
    ap.add_argument("--rate", type=float, default=None)
    ap.add_argument("--seeds", default="1,2")
    ap.add_argument("--selftest", metavar="ALL_CURVES_CSV", default=None, help="reproduce the flex20 reference values of D from this CSV and stop")
    a = ap.parse_args()
    if a.selftest:
        sys.exit(selftest(a.selftest))
    if a.rate is None:
        ap.error("--rate is required")
    recs = []
    for s in parse_seeds(a.seeds):
        wd = os.path.join(a.root, f"{a.system}_r{a.rate:g}_s{s}")
        print(f"\n=== {a.system} rate {a.rate:g} seed {s}  ({wd})")
        if not os.path.isdir(wd):
            print("  folder not found: FAIL")
            recs.append(dict(seed=s, flagged=True, c1=False, c2=False, c3=False))
            continue
        rec, out = check_run(wd, a.rate)
        rec["seed"] = s
        for crit, detail, ok in out:
            print(f"  {crit}: {'PASS' if ok else 'FAIL'}  {detail}")
        print("  -> run", "FLAGGED" if rec["flagged"] else "passes C1 to C3")
        recs.append(rec)
    keys = []
    for r in recs:
        for k in r:
            if k not in keys:
                keys.append(k)
    outp = os.path.join(a.root, f"screen_{a.system}_r{a.rate:g}.csv")
    if os.path.isdir(a.root):
        import csv
        with open(outp, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(recs)
        print("\nwrote", outp)
    flagged = [r["seed"] for r in recs if r["flagged"]]
    print(f"\n{len(recs) - len(flagged)} of {len(recs)} runs pass C1 to C3; flagged seeds: {flagged if flagged else 'none'}")
    print("RESULT:", "ALL PASS" if not flagged else "AT LEAST ONE RUN FAILED")
    sys.exit(0 if not flagged else 1)


if __name__ == "__main__":
    main()
