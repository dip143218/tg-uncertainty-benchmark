#!/usr/bin/env python3
"""
optionB_campaign.py - ONE command for the whole Option B simulation campaign
(100 new Flex20 replicas at cooling rate 1e-3, seeds 101-200; design: OptionB_Design_FROZEN.md).

What it does
  1. preflight: Python and numpy, the SHA-256 of the five frozen files, LAMMPS on the PATH (its version is recorded), free disk,
     seeds disjoint from the existing runs, no other campaign running;
  2. runs kg_run.py (frozen, same protocol as the 36 existing Flex20 runs) for every seed that is not finished, 2 at a time;
     a finished run (rho_T.csv and run_final.data) is never repeated, so Ctrl+C, a power cut or a restart only costs the runs that were
     in progress: start the SAME command again;
  3. a run that fails is tried once more; the campaign continues with the other seeds and lists the failures at the end;
  4. final checks (no Tg is computed anywhere in this program): row count and ranges of every curve, merge into
     optionB_data\\all_curves_optionB.csv, structural screen of the end snapshots (kg_structure_check.py, PASS/FAIL only, flagged runs
     are kept and listed), and FINALIZED.txt when at least 60 runs are finished.

Usage (Windows CMD, in this folder)
  python optionB_campaign.py --dry-run         checks only; starts nothing; writes nothing
  python optionB_campaign.py                   the campaign (about 7 h; estimate printed at the start)
  python optionB_campaign.py --finalize-only   no simulation: only the final checks and the merge
  python optionB_campaign.py --max-runs 2      smoke test: only the first 2 unfinished seeds (about 8 min); does not finalize
Exit codes: 0 all 100 runs finished and checked; 1 finished with failed runs (>= 60 finished: still finalized); 2 fewer than 60
finished; 4 preflight failed; 5 another campaign is running; 130 stopped with Ctrl+C.
"""
import argparse
import atexit
import concurrent.futures as cf
import csv
import glob
import json
import os
import platform
import shutil
import subprocess
import sys
import threading
import time

import optionB_design as D

HERE = D.HERE
os.chdir(HERE)
LOCK = os.path.join(D.OUTROOT, "campaign.lock")
LOGFILE = os.path.join(D.OUTROOT, "campaign_log.txt")
SEEDS = list(range(D.SEED_FIRST, D.SEED_LAST + 1))
EST_RUN_MIN = (7.5, 8.3)                   # minutes per run with 2 at a time (plan section 9)
HEARTBEAT_S = float(os.environ.get("KG_HEARTBEAT_S", 20 * 60))
_lock_say = threading.Lock()
_log_on = False
_children = []
_children_lock = threading.Lock()


def say(msg=""):
    line = f"[{time.strftime('%Y-%m-%d %H:%M:%S')}] {msg}" if msg else ""
    with _lock_say:
        print(line, flush=True)
        if _log_on:
            with open(LOGFILE, "a", encoding="utf-8", errors="replace") as f:
                f.write(line + "\n")


def n_finished():
    return sum(D.finished(D.run_dir(s)) for s in SEEDS)


def pid_alive(pid):
    if os.name == "nt":
        try:
            out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/FO", "CSV", "/NH"], capture_output=True, text=True, timeout=30).stdout
            return f'"{pid}"' in out
        except Exception:
            return True
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def release_lock():
    try:
        with open(LOCK) as f:
            pid = int(f.read().split()[0])
        if pid == os.getpid():
            os.remove(LOCK)
    except Exception:
        pass


def acquire_lock():
    os.makedirs(D.OUTROOT, exist_ok=True)
    for _ in range(2):
        try:
            fd = os.open(LOCK, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            with os.fdopen(fd, "w") as f:
                f.write(f"{os.getpid()}\n{time.strftime('%Y-%m-%d %H:%M:%S')}\n")
            atexit.register(release_lock)
            return True
        except FileExistsError:
            try:
                with open(LOCK) as f:
                    pid = int(f.read().split()[0])
            except Exception:
                return False
            if pid_alive(pid):
                return False
            say(f"old lock file of a finished process (PID {pid}) removed")
            try:
                os.remove(LOCK)
            except OSError:
                return False
    return False


def keep_awake(on):
    """Windows only: no automatic sleep while this program runs. Closing the lid or a manual sleep is not blocked."""
    if os.name != "nt":
        return False
    try:
        import ctypes
        flags = 0x80000000 | (0x00000001 if on else 0)          # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
        return ctypes.windll.kernel32.SetThreadExecutionState(flags) != 0
    except Exception:
        return False


def find_lmp(user):
    if user:
        return shutil.which(user) or (user if os.path.exists(user) else None)
    for name in ("lmp", "lmp_serial", "lmp.exe", "lmp_mpi", "lammps"):            # same search as the frozen kg_run.py
        p = shutil.which(name)
        if p:
            return p
    return None


def kill_all_children():
    with _children_lock:
        procs = list(_children)
    for p in procs:
        if p.poll() is None:
            try:
                if os.name == "nt":
                    subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True, timeout=60)
                else:
                    p.terminate()
            except Exception as exc:
                say(f"could not stop process {p.pid}: {exc}")


# ----------------------------------------------------------------------------- preflight
def environment_record(lmp):
    lines = [f"recorded {time.strftime('%Y-%m-%d %H:%M:%S')}",
             f"python {sys.version.split()[0]} ({sys.executable})",
             f"platform {platform.platform()}", f"machine {platform.machine()}; logical processors {os.cpu_count()}"]
    for mod in ("numpy", "scipy", "pandas"):
        try:
            m = __import__(mod)
            lines.append(f"{mod} {m.__version__}")
        except Exception as exc:
            lines.append(f"{mod} NOT AVAILABLE ({exc})")
    if os.name == "nt":
        try:
            import ctypes

            class MEM(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong), ("ullTotalPhys", ctypes.c_ulonglong),
                            ("ullAvailPhys", ctypes.c_ulonglong), ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong), ("sullAvailExtendedVirtual", ctypes.c_ulonglong)]
            ms = MEM()
            ms.dwLength = ctypes.sizeof(MEM)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms))
            lines.append(f"physical memory {ms.ullTotalPhys / 2**30:.1f} GiB")
        except Exception:
            pass
    if lmp:
        lines.append(f"lammps program {lmp}")
        try:
            h = subprocess.run([lmp, "-h"], capture_output=True, text=True, timeout=60, errors="replace").stdout
            keep = [ln.strip() for ln in h.splitlines() if any(k in ln for k in ("Large-scale", "OS:", "Compiler:", "C++ standard", "MPI v", "OpenMP", "Active compile time flags", "-DLAMMPS"))]
            lines.extend("lammps: " + ln for ln in keep[:12])
        except Exception as exc:
            lines.append(f"lammps -h failed: {exc}")
    lines.append("frozen files: " + "; ".join(f"{n} {D.sha16(os.path.join(HERE, n))}" for n in D.FROZEN if os.path.exists(os.path.join(HERE, n))))
    lines.append("optionB_design.py " + D.sha16(os.path.join(HERE, "optionB_design.py")))
    return lines


def preflight(a, write):
    ok = True

    def chk(good, text):
        nonlocal ok
        say(("  OK     " if good else "  PROBLEM ") + text)
        ok = ok and good

    say("PREFLIGHT")
    chk(sys.version_info >= (3, 8), f"Python {sys.version.split()[0]}")
    try:
        import numpy
        chk(True, f"numpy {numpy.__version__}")
    except Exception as exc:
        chk(False, f"numpy missing: {exc}")
    bad = D.check_frozen()
    chk(not bad, "the five frozen files have the recorded SHA-256" + ("" if not bad else ": " + "; ".join(bad)))
    chk(not (set(SEEDS) & D.EXISTING_SEEDS), "seeds 101 to 200 are disjoint from the existing seeds 1 to 10")
    lmp = find_lmp(a.lmp)
    chk(lmp is not None, f"LAMMPS program: {lmp if lmp else 'NOT FOUND on the PATH (give --lmp C:\\full\\path\\lmp.exe)'}")
    try:
        os.makedirs(D.OUTROOT, exist_ok=True)
        free = shutil.disk_usage(D.OUTROOT).free / 2**30
        chk(free >= 1.0, f"free disk space {free:.1f} GiB (the campaign needs about 0.1 GiB; 1 GiB required)")
    except Exception as exc:
        chk(False, f"cannot check disk space: {exc}")
    done = n_finished()
    todo = len(SEEDS) - done
    lo, hi = EST_RUN_MIN
    say(f"  runs finished {done} of {len(SEEDS)}; to do {todo}; workers {D.WORKERS}; "
        f"estimated {todo * lo / D.WORKERS / 60:.1f} to {todo * hi / D.WORKERS / 60:.1f} h (7.5 to 8.3 min per run, 2 at a time, plus a few minutes of overhead)")
    if write and lmp:
        rec = environment_record(lmp)
        with open(os.path.join(D.OUTROOT, "environment_record.txt"), "a", encoding="utf-8") as f:
            f.write("\n".join(rec) + "\n\n")
    return ok, lmp


# ----------------------------------------------------------------------------- one run
def one_run(seed, lmp):
    wd = os.path.abspath(D.run_dir(seed))
    os.makedirs(wd, exist_ok=True)
    cmd = [sys.executable, os.path.join(HERE, "kg_run.py"), "--nchains", str(D.NCHAINS), "--length", str(D.LENGTH), "--kbend", str(D.KBEND),
           "--seed", str(seed), "--rate", f"{D.RATE:g}", "--workdir", wd, "--lmp", lmp]
    t0 = time.time()
    p = subprocess.Popen(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace")
    with _children_lock:
        _children.append(p)
    out, _ = p.communicate()
    with open(os.path.join(wd, "driver.log"), "w", encoding="utf-8", errors="replace") as f:
        f.write(out or "")
    ok = p.returncode == 0 and D.finished(wd)
    return seed, ok, time.time() - t0


def run_campaign(todo, lmp, workers):
    failed, done = [], 0
    t0 = time.time()
    stop_hb = threading.Event()

    def heartbeat():
        while not stop_hb.wait(HEARTBEAT_S):
            say(f"    ... {n_finished()} of {len(SEEDS)} runs finished; {(time.time() - t0) / 60:.0f} min elapsed in this session")

    hb = threading.Thread(target=heartbeat, daemon=True)
    hb.start()
    ex = cf.ThreadPoolExecutor(max_workers=max(1, workers))
    try:
        futs = [ex.submit(one_run, s, lmp) for s in todo]
        for fut in cf.as_completed(futs):
            seed, ok, sec = fut.result()
            done += 1
            if not ok:
                failed.append(seed)
            say(f"[{done}/{len(todo)}] seed {seed}: {'ok' if ok else 'FAILED (see driver.log in its folder)'} in {sec / 60:.1f} min; "
                f"{n_finished()} of {len(SEEDS)} runs finished in total")
            with open(os.path.join(D.OUTROOT, "run_times.csv"), "a", encoding="utf-8") as f:
                f.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')},{seed},{int(ok)},{sec:.1f}\n")
    except KeyboardInterrupt:
        say("Ctrl+C: stopping the runs in progress (finished runs are kept; start the same command to continue)")
        for f_ in futs:
            f_.cancel()
        kill_all_children()
        ex.shutdown(wait=False, cancel_futures=True)
        stop_hb.set()
        raise
    ex.shutdown(wait=True)
    stop_hb.set()
    return failed


# ----------------------------------------------------------------------------- final checks (no Tg anywhere)
def read_curve(path):
    rows = []
    with open(path, newline="") as f:
        r = csv.reader(f)
        next(r)
        for row in r:
            rows.append((float(row[0]), float(row[1])))
    return rows


def finalize(lmp_unused=None):
    say("FINAL CHECKS (no Tg is computed anywhere in this program)")
    seeds = [s for s in SEEDS if D.finished(D.run_dir(s))]
    missing = [s for s in SEEDS if s not in seeds]
    say(f"  finished runs: {len(seeds)} of {len(SEEDS)}" + (f"; not finished: {missing}" if missing else ""))
    if len(seeds) < D.R_MIN:
        say(f"  fewer than {D.R_MIN} finished runs: not finalized")
        return 2, seeds, missing
    checks, allrows, problems = [], [], []
    for s in seeds:
        cur = read_curve(os.path.join(D.run_dir(s), "rho_T.csv"))
        T = [c[0] for c in cur]
        Y = [c[1] for c in cur]
        nan = sum(1 for v in T + Y if v != v)
        steps = [abs(T[i + 1] - T[i]) for i in range(len(T) - 1)]
        row = dict(seed=s, n_points=len(cur), T_first=T[0], T_last=T[-1], rho_first=Y[0], rho_last=Y[-1], max_T_step=max(steps) if steps else float("nan"), n_nan=nan)
        good = (len(cur) == D.NPTS and nan == 0 and T[0] > 1.1 and T[-1] < 0.3 and 0.6 < Y[0] < 1.0 and 0.9 < Y[-1] < 1.25)
        row["basic_check"] = "PASS" if good else "FAIL"
        if not good:
            problems.append(s)
        checks.append(row)
        for t, y in cur:
            allrows.append((D.SYSTEM, f"{D.RATE:g}", s, f"{t:.6f}", f"{y:.6f}"))
    with open(os.path.join(D.OUTROOT, "run_checks_optionB.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(checks[0].keys()))
        w.writeheader()
        w.writerows(checks)
    with open(os.path.join(D.OUTROOT, "all_curves_optionB.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["system", "rate", "seed", "T", "rho"])
        w.writerows(allrows)
    say(f"  merged {len(seeds)} curves ({len(allrows)} rows) into optionB_data\\all_curves_optionB.csv; basic range check: "
        + ("all PASS" if not problems else f"FAIL for seeds {problems} (kept in the file; reported, not removed)"))
    flagged = []
    try:
        import scipy  # noqa: F401
        pat = os.path.join(D.OUTROOT, f"{D.SYSTEM}_r{D.RATE:g}_s*", "run_final.data")
        r = subprocess.run([sys.executable, os.path.join(HERE, "kg_structure_check.py"), "--snap", pat, "--abs-check", "--quiet"],
                           capture_output=True, text=True, encoding="utf-8", errors="replace", cwd=HERE)
        with open(os.path.join(D.OUTROOT, "structure_screen_optionB.txt"), "w", encoding="utf-8") as f:
            f.write(r.stdout + "\n" + r.stderr)
        for ln in r.stdout.splitlines():
            if "FAIL" in ln and "_s" in ln:
                tag = ln.strip().split("_s")[1].split("\\")[0].split("/")[0].split(":")[0]
                if tag.isdigit():
                    flagged.append(int(tag))
        last = [ln for ln in r.stdout.splitlines() if "snapshots pass" in ln]
        say("  structural screen (end snapshot, absolute criteria S1 to S4 only): " + (last[-1].strip() if last else "no summary line; see structure_screen_optionB.txt")
            + (f"; FLAGGED seeds {sorted(flagged)} (kept; analysed with and without them, see the design)" if flagged else ""))
    except ImportError:
        say("  scipy is not installed: the structural screen was SKIPPED (install scipy and run --finalize-only again)")
    with open(os.path.join(D.OUTROOT, "flagged_runs.txt"), "w") as f:
        f.write(" ".join(str(s) for s in sorted(set(flagged) | set(problems))) + "\n")
    with open(os.path.join(D.OUTROOT, "FINALIZED.txt"), "w") as f:
        f.write(f"finalized {time.strftime('%Y-%m-%d %H:%M:%S')}\nR {len(seeds)}\nseeds {' '.join(map(str, seeds))}\nnot_finished {' '.join(map(str, missing))}\n"
                f"all_curves_optionB.csv {D.sha16(os.path.join(D.OUTROOT, 'all_curves_optionB.csv'))}\n")
    return (0 if not missing and not problems else 1), seeds, missing


def main():
    global _log_on
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--finalize-only", action="store_true")
    ap.add_argument("--max-runs", type=int, default=None, help="smoke test: run only this many unfinished seeds, no finalize")
    ap.add_argument("--workers", type=int, default=D.WORKERS)
    ap.add_argument("--lmp", default=None)
    a = ap.parse_args()

    if a.dry_run:
        ok, _ = preflight(a, write=False)
        say("DRY RUN: nothing was started and nothing was written." + ("" if ok else " Fix the problems above first."))
        sys.exit(0 if ok else 4)
    if not acquire_lock():
        print("Another Option B campaign seems to be running (optionB_data\\campaign.lock). Stop it first, or delete that file if you are sure it is not running.")
        sys.exit(5)
    _log_on = True
    say("=" * 70)
    say(f"Option B campaign start; Python {sys.version.split()[0]}; command line: {' '.join(sys.argv[1:]) or '(none)'}")
    ok, lmp = preflight(a, write=not a.finalize_only)
    if not ok and not a.finalize_only:
        say("Preflight failed: nothing was started.")
        sys.exit(4)
    if a.finalize_only:
        code, seeds, missing = finalize()
        sys.exit(code)
    aw = keep_awake(True)
    say("automatic sleep is blocked while this program runs" if aw else "could not block automatic sleep: set Windows power settings to 'never sleep' while plugged in")
    todo = [s for s in SEEDS if not D.finished(D.run_dir(s))]
    if a.max_runs:
        todo = todo[: a.max_runs]
    try:
        failed = []
        for attempt in (1, 2):
            if not todo:
                break
            say(f"ATTEMPT {attempt} of 2: {len(todo)} runs, {a.workers} at a time")
            failed = run_campaign(todo, lmp, a.workers)
            todo = [s for s in todo if not D.finished(D.run_dir(s))]
            if todo and attempt == 1:
                say(f"  {len(todo)} runs did not finish (seeds {todo}); trying them once more (same seed, same input)")
        if a.max_runs:
            say(f"SMOKE TEST ended: {n_finished()} runs finished; not finalized (run without --max-runs for the campaign).")
            sys.exit(0)
        code, seeds, missing = finalize()
        say(f"CAMPAIGN ENDED: exit code {code}; {len(seeds)} of {len(SEEDS)} runs finished" + (f"; failed seeds {missing}" if missing else ""))
        if missing:
            for s in missing:
                say(f"  last lines of driver.log of seed {s}:")
                try:
                    for ln in open(os.path.join(D.run_dir(s), "driver.log"), errors="replace").read().splitlines()[-8:]:
                        say("      " + ln)
                except OSError:
                    say("      (no driver.log)")
        sys.exit(code)
    except KeyboardInterrupt:
        sys.exit(130)
    finally:
        keep_awake(False)


if __name__ == "__main__":
    main()
