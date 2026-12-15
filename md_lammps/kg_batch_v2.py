#!/usr/bin/env python3
"""
kg_batch_v2.py - run many stiff20 cooling simulations with kg_run_v2.py (snapshots at T = 1.2 and T = 0.2) and merge the curves.
Used for the stiff20 validation (analysis_plan.md, section "RQ2 independent validation on a second model").

One run = one system x one cooling rate x one seed (a seed is one independent replica).
A run counts as finished only if it has rho_T.csv AND both snapshots (run_T1.2.data, run_T0.2.data); finished runs are
skipped, so you can stop with Ctrl+C and start the same command again; a run that was cut off starts again from its beginning.

Systems (all 2,000 beads, Lennard-Jones reduced units; the bending-stiffness ladder is fixed in the plan):
  stiff20         100 chains of 20 beads, kbend = 1.5   (first choice)
  stiff20_kb1.0   100 chains of 20 beads, kbend = 1.0   (only if the pilot with 1.5 fails the acceptance criteria)
  stiff20_kb0.5   100 chains of 20 beads, kbend = 0.5   (only if 1.0 also fails)

Rates: only rates whose number of density points is a multiple of 400 are accepted (1e-3, 2e-4, 1e-4, ...), because the
frozen analysis averages every run to 400 points; 3e-4 gives 1,333 points and is refused.

Examples
  python kg_batch_v2.py --systems stiff20 --rates 1e-4 --seeds 1,2 --workers 2 --outroot kg_data_stiff20
  python kg_batch_v2.py --systems stiff20 --rates 1e-3,2e-4,1e-4 --seeds 1-10 --workers 2 --outroot kg_data_stiff20
  python kg_batch_v2.py --merge-only --outroot kg_data_stiff20       (only rebuild kg_data_stiff20/all_curves.csv)

Output: <outroot>/<system>_r<rate>_s<seed>/rho_T.csv, snapshots and <outroot>/all_curves.csv (columns system, rate, seed, T, rho).
Keep kg_run_v2.py and in.kg_cool_v2 in the same folder as this file. One system per outroot: do not use the flex20 folder kg_data.
"""
import argparse
import concurrent.futures as cf
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
SYSTEMS = {
    "stiff20": dict(nchains=100, length=20, kbend=1.5),
    "stiff20_kb1.0": dict(nchains=100, length=20, kbend=1.0),
    "stiff20_kb0.5": dict(nchains=100, length=20, kbend=0.5),
}
NEEDED = ("rho_T.csv", "run_T1.2.data", "run_T0.2.data")      # a run is finished only if all of these exist


def points_per_run(rate, thi=1.2, tlo=0.2, dt=0.005, window=500):
    """Number of density points of a run (same formula as in.kg_cool: nsteps = round((thi - tlo) / (rate * dt)), one point per 500 steps)."""
    return round((thi - tlo) / (rate * dt)) // window


def finished(wd):
    return all(os.path.exists(os.path.join(wd, f)) for f in NEEDED)


def parse_seeds(text):
    seeds = []
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-")
            seeds.extend(range(int(a), int(b) + 1))
        else:
            seeds.append(int(part))
    return seeds


def run_dir(root, system, rate, seed):
    return os.path.join(root, f"{system}_r{rate:g}_s{seed}")


def one_run(task, root, lmp, extra):
    system, rate, seed = task
    wd = os.path.abspath(run_dir(root, system, rate, seed))
    cfg = SYSTEMS[system]
    cmd = [sys.executable, os.path.join(HERE, "kg_run_v2.py"),
           "--nchains", str(cfg["nchains"]), "--length", str(cfg["length"]), "--kbend", str(cfg["kbend"]),
           "--seed", str(seed), "--rate", f"{rate:g}", "--workdir", wd] + extra
    if lmp:
        cmd += ["--lmp", lmp]
    t0 = time.time()
    os.makedirs(wd, exist_ok=True)
    r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True)
    with open(os.path.join(wd, "driver.log"), "w", errors="replace") as f:
        f.write(r.stdout + "\n" + r.stderr)
    ok = r.returncode == 0 and finished(wd)
    return task, ok, time.time() - t0


def merge(root, systems, rates, seeds):
    rows = []
    for s in systems:
        for rate in rates:
            for seed in seeds:
                p = os.path.join(run_dir(root, s, rate, seed), "rho_T.csv")
                if os.path.exists(p):
                    a = np.loadtxt(p, delimiter=",", skiprows=1)
                    for T, rho in a:
                        rows.append((s, rate, seed, T, rho))
    out = os.path.join(root, "all_curves.csv")
    os.makedirs(root, exist_ok=True)
    with open(out, "w") as f:
        f.write("system,rate,seed,T,rho\n")
        for s, rate, seed, T, rho in rows:
            f.write(f"{s},{rate:g},{seed},{T:.6f},{rho:.6f}\n")
    return out, len(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--systems", default="stiff20")
    ap.add_argument("--rates", default="1e-4")
    ap.add_argument("--seeds", default="1-10", help="e.g. 1-10 or 1,2,5")
    ap.add_argument("--workers", type=int, default=2, help="runs at the same time, one core each")
    ap.add_argument("--outroot", default="kg_data_stiff20")
    ap.add_argument("--lmp", default=None)
    ap.add_argument("--neq", type=int, default=None, help="test only: shorter equilibration")
    ap.add_argument("--merge-only", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()

    systems = a.systems.split(",")
    for s in systems:
        if s not in SYSTEMS:
            sys.exit(f"unknown system {s}; choose from {', '.join(SYSTEMS)}")
    rates = [float(x) for x in a.rates.split(",")]
    for r in rates:
        npts = points_per_run(r)
        if npts % 400 != 0:
            sys.exit(f"rate {r:g} gives {npts} density points per run, not a multiple of 400; the frozen analysis cannot use it "
                     f"(use 1e-3, 2e-4 or 1e-4)")
    seeds = parse_seeds(a.seeds)
    root = a.outroot
    if os.path.basename(os.path.normpath(root)).lower() == "kg_data":
        sys.exit("kg_data is the flex20 folder. Use a separate folder for stiff20, for example --outroot kg_data_stiff20")
    if a.merge_only:
        out, n = merge(root, systems, rates, seeds)
        print(f"wrote {out} with {n} rows")
        return

    tasks = [(s, r, seed) for s in systems for r in rates for seed in seeds]
    todo = [t for t in tasks if not finished(run_dir(root, *t))]
    print(f"{len(tasks)} runs in total, {len(tasks) - len(todo)} already done, {len(todo)} to run, "
          f"{a.workers} at a time (this computer reports {os.cpu_count()} logical processors)")
    if a.dry_run or not todo:
        for t in todo:
            print("  would run", t)
        if not todo:
            print(merge(root, systems, rates, seeds))
        return
    extra = ["--neq", str(a.neq)] if a.neq else []
    t0 = time.time()
    failed, done = [], 0
    try:
        with cf.ThreadPoolExecutor(max_workers=max(1, a.workers)) as ex:
            futs = [ex.submit(one_run, t, root, a.lmp, extra) for t in todo]
            for fut in cf.as_completed(futs):
                task, ok, sec = fut.result()
                done += 1
                if not ok:
                    failed.append(task)
                print(f"[{done}/{len(todo)}] {task[0]} rate {task[1]:g} seed {task[2]}: "
                      f"{'ok' if ok else 'FAILED (see driver.log)'} in {sec / 60:.1f} min; "
                      f"elapsed {(time.time() - t0) / 60:.1f} min", flush=True)
    except KeyboardInterrupt:
        print("\nStopped. Run the same command again to continue; finished runs are kept.")
    out, n = merge(root, systems, rates, seeds)
    print(f"wrote {out} with {n} rows; {len(failed)} failed")
    if failed:
        print("failed:", failed)


if __name__ == "__main__":
    main()
