#!/usr/bin/env python3
"""
kg_overnight.py - start a long, unattended set of cooling runs and keep Windows awake while it works.

It calls kg_batch.py (so everything is saved in kg_data\\<system>_r<rate>_s<seed>\\ as before) and, after
each stage, rebuilds kg_data\\all_curves.csv with ALL rates that exist (1e-3, 5e-4, 2e-4, 1e-4).

  python kg_overnight.py --plan 3h     rate 2e-4, seeds 1-10                      about 3 hours
  python kg_overnight.py --plan 6h     the 3h stage, then rate 1e-4, seeds 1-6    about 6 to 6.5 hours

The times are ESTIMATES: the steps of one run (about 1.06 million at 2e-4 and 2.06 million at 1e-4) times
the time per step that your laptop showed in the 1e-3 and 5e-4 batches with 2 runs at a time.
They were not measured at these rates.

If something stops (power cut, restart, Ctrl+C), start the same command again: finished runs are kept,
a run that was cut off starts again from its beginning. A run that fails is tried once more.

Files:  kg_overnight_log.txt  (everything that is printed here, with times)
        kg_data\\all_curves.csv  (system, rate, seed, T, rho; all finished runs)

Keep this file in the same folder as kg_batch.py, kg_run.py and in.kg_cool.
Before you go to sleep: plug the laptop in, keep the lid OPEN (the screen may switch off), and in
Windows Settings > System > Power set "When plugged in, put my device to sleep after" to Never.
"""
import argparse
import os
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ALL_RATES = "1e-3,5e-4,2e-4,1e-4"

PLANS = {
    # list of (rates, seeds)
    "3h": [("2e-4", "1-10")],
    "6h": [("2e-4", "1-10"), ("1e-4", "1-6")],
    "test": [("1e-1", "1-2")],          # a few seconds: only to check that this script works
}


def keep_awake():
    """Ask Windows not to go to sleep while this program runs (ends by itself when the program ends)."""
    if os.name != "nt":
        return "not Windows: nothing to do"
    try:
        import ctypes
        ES_CONTINUOUS, ES_SYSTEM_REQUIRED = 0x80000000, 0x00000001
        ok = ctypes.windll.kernel32.SetThreadExecutionState(ES_CONTINUOUS | ES_SYSTEM_REQUIRED)
        return "Windows asked to stay awake" if ok else "Windows did not accept the request (set Sleep = Never in Settings)"
    except Exception as e:                                         # never stop the runs because of this
        return f"could not ask Windows to stay awake ({e}); set Sleep = Never in Settings"


class Log:
    def __init__(self, path):
        self.f = open(path, "a", buffering=1, errors="replace")

    def __call__(self, text=""):
        line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {text}"
        print(line, flush=True)
        self.f.write(line + "\n")


def count_done(root, rate_text):
    n = 0
    if not os.path.isdir(root):
        return 0
    key = f"_r{float(rate_text):g}_s"
    for d in os.listdir(root):
        if key in d and os.path.exists(os.path.join(root, d, "rho_T.csv")):
            n += 1
    return n


def run_batch(args_list, log):
    cmd = [sys.executable, os.path.join(HERE, "kg_batch.py")] + args_list
    log("run: " + " ".join(cmd[1:]))
    p = subprocess.Popen(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         bufsize=1, errors="replace")
    for line in p.stdout:
        log("   " + line.rstrip())
    return p.wait()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--plan", choices=sorted(PLANS), required=True)
    ap.add_argument("--workers", type=int, default=2, help="runs at the same time (2 is what was timed)")
    ap.add_argument("--system", default="flex20")
    ap.add_argument("--outroot", default="kg_data")
    ap.add_argument("--lmp", default=None)
    a = ap.parse_args()

    if a.plan == "test":
        a.outroot = "kg_test"                              # never touches kg_data
    if not os.path.isabs(a.outroot):
        a.outroot = os.path.join(HERE, a.outroot)          # same place whatever folder you start it from
    log = Log(os.path.join(HERE, "kg_overnight_log.txt"))
    log(f"plan {a.plan}: " + "; ".join(f"rate {r}, seeds {s}" for r, s in PLANS[a.plan]))
    log("sleep protection: " + keep_awake())
    extra = ["--outroot", a.outroot, "--systems", a.system, "--workers", str(a.workers)]
    if a.lmp:
        extra += ["--lmp", a.lmp]
    if a.plan == "test":
        extra += ["--neq", "2000"]
    t0 = time.time()

    stop = threading.Event()

    def heartbeat():
        while not stop.wait(20 * 60):
            parts = [f"rate {r}: {count_done(a.outroot, r)} run(s) finished" for r, _ in PLANS[a.plan]]
            log(f"still running, {(time.time() - t0) / 3600:.1f} h elapsed; " + "; ".join(parts))

    threading.Thread(target=heartbeat, daemon=True).start()
    problems = []
    try:
        for rate, seeds in PLANS[a.plan]:
            for attempt in (1, 2):
                log(f"stage rate {rate}, seeds {seeds}, attempt {attempt}")
                run_batch(["--rates", rate, "--seeds", seeds] + extra, log)
                n_seeds = len(range(int(seeds.split('-')[0]), int(seeds.split('-')[1]) + 1))
                if count_done(a.outroot, rate) >= n_seeds:
                    break
            else:
                problems.append(f"rate {rate}: only {count_done(a.outroot, rate)} of {n_seeds} runs finished")
            rates_for_merge = ALL_RATES if a.plan != "test" else rate
            run_batch(["--merge-only", "--systems", a.system, "--rates", rates_for_merge, "--seeds", "1-10",
                       "--outroot", a.outroot], log)
    except KeyboardInterrupt:
        log("stopped by you (Ctrl+C). Start the same command again to continue.")
        problems.append("stopped early")
    finally:
        stop.set()
    hours = (time.time() - t0) / 3600
    if problems:
        log(f"FINISHED WITH PROBLEMS after {hours:.1f} h: " + "; ".join(problems))
    else:
        log(f"ALL DONE after {hours:.1f} h. Upload {os.path.join(a.outroot, 'all_curves.csv')} to Claude.")


if __name__ == "__main__":
    main()
