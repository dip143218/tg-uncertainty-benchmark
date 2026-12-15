#!/usr/bin/env python3
"""
kg_campaign_v2.py - ONE command for the whole stiff20 main-run campaign (analysis_plan.md: sections 6.4 and 7, amendments A4 and A5).

It only organises work that the frozen scripts already do. It changes no scientific setting and edits no other file:
  - runs kg_batch_v2.py once per cooling rate, in the frozen order 1e-3, 2e-4, 1e-4, seeds 1-10, 2 runs at a time,
    system stiff20 (100 chains x 20 beads, kbend 1.5), output folder kg_data_stiff20;
  - finished runs (rho_T.csv + run_T1.2.data + run_T0.2.data) are skipped, so the two pilot runs (rate 1e-4, seeds 1 and 2) are not repeated
    and a stopped campaign continues when the same command is started again;
  - before starting it checks: the SHA-256 of the five frozen files, LAMMPS on the PATH, free disk space, the two pilot runs, the two
    pilot backup files, and it records a hash list of the pilot run files, which is checked again at the end (nothing may have changed);
  - a run that did not finish is tried once more; if it fails again the campaign STOPS before the next rate and says which seeds failed;
  - at the end it rebuilds kg_data_stiff20/all_curves.csv from all 30 runs, checks the row count of every run, checks that the pilot rows are
    identical to the pilot backup, and runs the frozen screening (kg_pilot_check.py) for each rate. Flagged runs are kept and listed
    (plan section 7); a flagged run is a result, not an error;
  - it does NOT compute any Tg and does not run kg_rate_analysis.py.

Usage (Windows CMD, in this folder)
  python kg_campaign_v2.py --dry-run          checks only, starts nothing, writes nothing
  python kg_campaign_v2.py                    the campaign (about 7 h, see the estimate printed at the start)
  python kg_campaign_v2.py --finalize-only    no simulation: only the final checks, merge and screening (when all 30 runs exist)

Files written in kg_data_stiff20: campaign_log.txt (everything printed, appended), campaign_summary.txt (last outcome),
campaign_pilot_manifest.json, campaign_screen_r<rate>.txt (full screening text per rate), all_curves.csv, screen_stiff20_r<rate>.csv.
Exit codes: 0 all done; 2 a run failed; 3 final checks failed; 4 preflight failed; 5 another campaign is running; 130 stopped with Ctrl+C.
"""
import argparse
import atexit
import csv
import hashlib
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
sys.path.insert(0, HERE)

SYSTEM = "stiff20"
RATES = ["1e-3", "2e-4", "1e-4"]                  # frozen order
SEEDS = list(range(1, 11))
WORKERS = 2
OUTROOT = os.path.join(HERE, "kg_data_stiff20")
PILOT_RUNS = [("1e-4", 1), ("1e-4", 2)]
BACKUP_CURVES = os.path.join(OUTROOT, "all_curves_pilot_seeds1-2.csv")
BACKUP_SCREEN = os.path.join(OUTROOT, "screen_stiff20_r0.0001_pilot_seeds1-2.csv")
LOCK = os.path.join(OUTROOT, "campaign.lock")
MANIFEST = os.path.join(OUTROOT, "campaign_pilot_manifest.json")
LOGFILE = os.path.join(OUTROOT, "campaign_log.txt")
SUMMARY = os.path.join(OUTROOT, "campaign_summary.txt")
# first 16 hex digits of the SHA-256 of each frozen file, line ends normalised to LF (same check as given to the user earlier)
FROZEN = {
    "in.kg_cool_v2": "8a6d20fae962c614",
    "kg_run_v2.py": "793d381a32d5e1eb",
    "kg_batch_v2.py": "f61399a1acc8175b",
    "kg_pilot_check.py": "c895bb4a0abcb1aa",
    "kg_structure_check.py": "7ba28db22ccbcdbd",
}
EST_PER_RUN = {"1e-3": 4.32, "2e-4": 14.58, "1e-4": 28.6}   # wall minutes per run with 2 runs at a time (amendment A4: 43, 146 and 229 min for 10, 10 and 8 runs); not a promise
HEARTBEAT_S = float(os.environ.get("KG_HEARTBEAT_S", 20 * 60))

try:
    import kg_batch_v2 as KB
except Exception as exc:                            # numpy missing or a file missing
    print(f"cannot import kg_batch_v2.py: {exc}")
    sys.exit(4)

_say_lock = threading.Lock()
_log_on = False


def say(msg=""):
    line = f"[{time.strftime('%H:%M:%S')}] {msg}" if msg else ""
    line = line.encode("ascii", "replace").decode("ascii")
    with _say_lock:
        print(line, flush=True)
        if _log_on:
            try:
                with open(LOGFILE, "a", encoding="utf-8") as f:
                    f.write(time.strftime("%Y-%m-%d ") + line + "\n")
            except OSError:
                pass


def sha16(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()[:16]


def rate_dir(rate, seed):
    return KB.run_dir(OUTROOT, SYSTEM, float(rate), seed)


def n_finished_all():
    return sum(KB.finished(rate_dir(r, s)) for r in RATES for s in SEEDS)


# ---------------------------------------------------------------- lock (two campaigns at once would write into the same folders)
def pid_alive(pid):
    if os.name == "nt":
        try:
            out = subprocess.run(["tasklist", "/FI", f"PID eq {pid}", "/FO", "CSV", "/NH"],
                                 capture_output=True, text=True, timeout=30).stdout
            return f'"{pid}"' in out
        except Exception:
            return True                              # cannot tell: assume it is running (the safe answer)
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
    os.makedirs(OUTROOT, exist_ok=True)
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
    """Windows only: no automatic sleep while this program runs (it ends when the program ends). Lid-close and manual sleep are not blocked."""
    if os.name != "nt":
        return False
    try:
        import ctypes
        flags = 0x80000000 | (0x00000001 if on else 0)    # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
        return ctypes.windll.kernel32.SetThreadExecutionState(flags) != 0
    except Exception:
        return False


# ---------------------------------------------------------------- pilot protection
def pilot_manifest_now():
    m = {}
    for rate, seed in PILOT_RUNS:
        d = rate_dir(rate, seed)
        for fn in sorted(os.listdir(d)):
            p = os.path.join(d, fn)
            if fn == "structure_gr.csv" or not os.path.isfile(p):     # structure_gr.csv is rewritten by the screening
                continue
            with open(p, "rb") as f:
                m[f"{os.path.basename(d)}/{fn}"] = hashlib.sha256(f.read()).hexdigest()
    return m


def manifest_differences():
    with open(MANIFEST) as f:
        old = json.load(f)
    now = pilot_manifest_now()
    diffs = [k for k in old if k not in now] + [k for k in now if k not in old] + [k for k in old if k in now and old[k] != now[k]]
    return sorted(set(diffs))


# ---------------------------------------------------------------- preflight
def find_lammps():
    for name in ("lmp", "lmp_serial", "lmp.exe", "lmp_mpi", "lammps"):      # same search as kg_run_v2.py
        p = shutil.which(name)
        if p:
            return p
    return None


def preflight(write):
    problems = []

    def chk(ok, text):
        say(("  OK    " if ok else "  FAIL  ") + text)
        if not ok:
            problems.append(text)

    say("PREFLIGHT (nothing is started by this part)")
    for fn, want in FROZEN.items():
        p = os.path.join(HERE, fn)
        got = sha16(p) if os.path.exists(p) else "missing"
        chk(got == want, f"frozen file {fn}: SHA-256 {got} (expected {want})")
    lmp = find_lammps()
    chk(lmp is not None, f"LAMMPS program on the PATH: {lmp}")
    free_gb = shutil.disk_usage(HERE).free / 1e9
    chk(free_gb >= 2.0, f"free disk space {free_gb:.1f} GB (at least 2 GB needed)")
    pil_ok = True
    for rate, seed in PILOT_RUNS:
        d = rate_dir(rate, seed)
        fin = KB.finished(d)
        npts = 0
        if fin:
            with open(os.path.join(d, "rho_T.csv")) as f:
                npts = sum(1 for _ in f) - 1
        ok = fin and npts == KB.points_per_run(float(rate))
        pil_ok = pil_ok and ok
        chk(ok, f"pilot run {os.path.basename(d)}: finished, {npts} density points (expected {KB.points_per_run(float(rate))})")
    if pil_ok:
        if os.path.exists(MANIFEST):
            diffs = manifest_differences()
            chk(not diffs, "pilot files unchanged since the hash list was made" + (f" (changed: {diffs})" if diffs else ""))
        elif write:
            with open(MANIFEST, "w") as f:
                json.dump(pilot_manifest_now(), f, indent=1)
            say(f"  OK    hash list of the pilot run files written: {os.path.basename(MANIFEST)}")
        else:
            say("  --    hash list of the pilot run files does not exist yet (it is written when the campaign starts)")
    for p in (BACKUP_CURVES, BACKUP_SCREEN):
        chk(os.path.exists(p), f"pilot backup file exists: {os.path.relpath(p, HERE)}")
    todo = {r: [s for s in SEEDS if not KB.finished(rate_dir(r, s))] for r in RATES}
    total_todo = sum(len(v) for v in todo.values())
    say("  PLAN  " + "; ".join(f"rate {r}: {len(todo[r])} to run" for r in RATES) + f"; {total_todo} to run in total, {len(RATES) * len(SEEDS) - total_todo} already finished")
    exp = {r: KB.points_per_run(float(r)) for r in RATES}
    say("  PLAN  density points per run: " + ", ".join(f"{r}: {exp[r]}" for r in RATES)
        + f"; expected rows of all_curves.csv when all 30 runs exist: {sum(exp[r] * len(SEEDS) for r in RATES)}")
    est = sum(EST_PER_RUN[r] * len(todo[r]) for r in RATES)
    say(f"  PLAN  time estimate for what is left: about {est / 60:.1f} h (planning range {0.9 * est / 60:.1f} to {1.1 * est / 60:.1f} h), "
        f"scaled from the pilot pair (57 min); it will be longer if the laptop is hot or busy. This is not a promise.")
    return problems


# ---------------------------------------------------------------- running the batch
def kill_tree(p):
    try:
        if os.name == "nt":
            subprocess.run(["taskkill", "/F", "/T", "/PID", str(p.pid)], capture_output=True, timeout=60)
        else:
            os.killpg(os.getpgid(p.pid), signal.SIGTERM)
    except Exception as exc:
        say(f"could not stop the batch cleanly: {exc}")


def run_child(cmd, label):
    env = dict(os.environ, PYTHONUNBUFFERED="1", PYTHONIOENCODING="utf-8")
    p = subprocess.Popen(cmd, cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                         encoding="utf-8", errors="replace", env=env, start_new_session=(os.name != "nt"))

    def reader():
        for line in p.stdout:
            say("    | " + line.rstrip())

    t = threading.Thread(target=reader, daemon=True)
    t.start()
    t0 = last = time.time()
    try:
        while p.poll() is None:
            time.sleep(2)
            if time.time() - last >= HEARTBEAT_S:
                last = time.time()
                say(f"    ... {label} still running after {(time.time() - t0) / 60:.0f} min; {n_finished_all()} of {len(RATES) * len(SEEDS)} runs finished")
    except KeyboardInterrupt:
        kill_tree(p)
        raise
    t.join(timeout=15)
    return p.returncode


def tail_of(path, n=12):
    try:
        with open(path, errors="replace") as f:
            return f.read().splitlines()[-n:]
    except OSError:
        return ["(no driver.log)"]


def run_phase(idx, rate):
    for attempt in (1, 2):
        todo = [s for s in SEEDS if not KB.finished(rate_dir(rate, s))]
        if not todo:
            say(f"PHASE {idx}/{len(RATES)} rate {rate}: all {len(SEEDS)} runs are finished" + (" (second attempt not needed)" if attempt == 2 else ""))
            return []
        say(f"PHASE {idx}/{len(RATES)} rate {rate}: {len(todo)} of {len(SEEDS)} runs to do, attempt {attempt} of 2; "
            f"about {EST_PER_RUN[rate] * len(todo):.0f} min if the laptop runs as in the pilot")
        cmd = [sys.executable, os.path.join(HERE, "kg_batch_v2.py"), "--systems", SYSTEM, "--rates", rate,
               "--seeds", f"{SEEDS[0]}-{SEEDS[-1]}", "--workers", str(WORKERS), "--outroot", OUTROOT]
        t0 = time.time()
        rc = run_child(cmd, f"rate {rate}")
        todo = [s for s in SEEDS if not KB.finished(rate_dir(rate, s))]
        say(f"PHASE {idx}/{len(RATES)} rate {rate}: batch ended after {(time.time() - t0) / 60:.1f} min (exit code {rc}); "
            f"{len(SEEDS) - len(todo)} of {len(SEEDS)} runs finished")
        if not todo:
            return []
        say(f"  runs that did not finish: seeds {todo}")
        for s in todo:
            say(f"  last lines of driver.log of seed {s}:")
            for ln in tail_of(os.path.join(rate_dir(rate, s), "driver.log")):
                say("      " + ln)
        if attempt == 1:
            say("  trying the unfinished runs once more (same seed, same input; a finished run is never repeated)")
    return todo


# ---------------------------------------------------------------- final checks, merge, screening
def finalize():
    say("FINAL CHECKS (no Tg is computed anywhere in this program)")
    problems = []
    nfin = n_finished_all()
    if nfin != len(RATES) * len(SEEDS):
        problems.append(f"only {nfin} of {len(RATES) * len(SEEDS)} runs are finished")
        return problems, {}
    diffs = manifest_differences() if os.path.exists(MANIFEST) else ["hash list missing"]
    say("  " + ("OK    " if not diffs else "FAIL  ") + "pilot run files unchanged" + (f" (changed: {diffs})" if diffs else ""))
    if diffs:
        problems.append(f"pilot files changed: {diffs}")
    out, n = KB.merge(OUTROOT, [SYSTEM], [float(r) for r in RATES], SEEDS)
    exp = {f"{float(r):g}": KB.points_per_run(float(r)) for r in RATES}
    exp_total = sum(v * len(SEEDS) for v in exp.values())
    counts, bad = {}, 0
    with open(out, newline="") as f:
        rd = csv.DictReader(f)
        header_ok = rd.fieldnames == ["system", "rate", "seed", "T", "rho"]
        for row in rd:
            key = (row["rate"], int(row["seed"]))
            counts[key] = counts.get(key, 0) + 1
            try:
                if not (math.isfinite(float(row["T"])) and math.isfinite(float(row["rho"]))):
                    bad += 1
            except ValueError:
                bad += 1
    wrong = [(k, c, exp.get(k[0])) for k, c in sorted(counts.items()) if exp.get(k[0]) != c]
    ok = header_ok and n == exp_total and len(counts) == len(RATES) * len(SEEDS) and not wrong and bad == 0
    say(f"  {'OK    ' if ok else 'FAIL  '}all_curves.csv: {n} rows (expected {exp_total}), {len(counts)} runs (expected {len(RATES) * len(SEEDS)}), "
        f"rows per run " + ", ".join(f"{r}: {exp[r]}" for r in exp) + f", non-finite or unreadable rows {bad}")
    if not ok:
        problems.append(f"all_curves.csv check failed (rows {n}, wrong runs {wrong[:5]}, bad rows {bad}, header ok {header_ok})")
    with open(out) as f:
        merged = f.read().splitlines()[1:]
    with open(BACKUP_CURVES) as f:
        backup = f.read().splitlines()[1:]
    sel = [ln for ln in merged if ln.startswith(f"{SYSTEM},0.0001,1,") or ln.startswith(f"{SYSTEM},0.0001,2,")]
    same = sel == backup
    say(f"  {'OK    ' if same else 'FAIL  '}pilot rows in all_curves.csv are identical to {os.path.basename(BACKUP_CURVES)} ({len(sel)} rows)")
    if not same:
        problems.append("pilot rows differ from the pilot backup")
    result = {}
    say("  screening with the frozen kg_pilot_check.py (rate-specific D limit; flagged runs are kept)")
    for r in RATES:
        cmd = [sys.executable, os.path.join(HERE, "kg_pilot_check.py"), "--root", OUTROOT, "--system", SYSTEM,
               "--rate", r, "--seeds", f"{SEEDS[0]}-{SEEDS[-1]}"]
        env = dict(os.environ, PYTHONIOENCODING="utf-8")
        p = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True, encoding="utf-8", errors="replace", env=env)
        txt = p.stdout + (("\n" + p.stderr) if p.stderr.strip() else "")
        with open(os.path.join(OUTROOT, f"campaign_screen_r{float(r):g}.txt"), "w", encoding="utf-8") as f:
            f.write(txt)
        m = re.search(r"(\d+) of (\d+) runs pass C1 to C3; flagged seeds: (.*)", txt)
        if p.returncode not in (0, 1) or not m:
            problems.append(f"screening at rate {r} did not run properly (exit code {p.returncode})")
            say(f"  FAIL  screening at rate {r}: exit code {p.returncode}; see campaign_screen_r{float(r):g}.txt")
            continue
        result[r] = (int(m.group(1)), int(m.group(2)), m.group(3).strip())
        say(f"  rate {r}: {m.group(1)} of {m.group(2)} runs pass C1 to C3; flagged seeds: {m.group(3).strip()}")
        head, shown = "", set()
        for ln in txt.splitlines():
            if ln.startswith("==="):
                head = ln.strip()
            elif "FAIL" in ln and not ln.strip().startswith("RESULT"):
                if head not in shown:
                    shown.add(head)
                    say("      " + head[:140])
                say("        " + ln.strip()[:230])
    diffs = manifest_differences() if os.path.exists(MANIFEST) else ["hash list missing"]
    say("  " + ("OK    " if not diffs else "FAIL  ") + "pilot run files still unchanged after screening" + (f" (changed: {diffs})" if diffs else ""))
    if diffs:
        problems.append(f"pilot files changed during screening: {diffs}")
    return problems, result


def write_summary(status, lines):
    text = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {status}\n" + "\n".join(lines) + "\n"
    try:
        with open(SUMMARY, "w", encoding="utf-8") as f:
            f.write(text)
    except OSError:
        pass
    say("")
    say("=" * 78)
    for ln in [status] + lines:
        say(ln)
    say("=" * 78)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--dry-run", action="store_true", help="checks only: nothing is started and nothing is written")
    ap.add_argument("--finalize-only", action="store_true", help="no simulation: final checks, merge and screening only")
    a = ap.parse_args()
    global _log_on

    say(f"kg_campaign_v2.py ({sha16(os.path.abspath(__file__))}), stiff20 main campaign, rates {', '.join(RATES)}, seeds {SEEDS[0]}-{SEEDS[-1]}, {WORKERS} runs at a time")
    if a.dry_run:
        problems = preflight(write=False)
        say("DRY RUN: nothing was started or written. " + ("All checks passed." if not problems else f"{len(problems)} check(s) FAILED."))
        return 4 if problems else 0

    os.makedirs(OUTROOT, exist_ok=True)
    _log_on = True
    if not acquire_lock():
        say("another campaign seems to be running (lock file kg_data_stiff20\\campaign.lock exists and its process is alive or cannot be checked).")
        say("Do not start a second one: both would write into the same run folders. If you are sure nothing is running, delete that lock file and start again.")
        return 5
    awake = keep_awake(True)
    try:
        say(f"keep-awake (no automatic sleep while this program runs): {'on' if awake else 'not set (not Windows, or the call failed)'}")
        say("Leave this window open. Keep the charger plugged in. Closing the lid can still put the laptop to sleep, depending on the Windows power settings.")
        problems = preflight(write=True)
        if problems:
            write_summary("NOT STARTED: preflight failed", [f"- {p}" for p in problems] + ["Nothing was run. Send this text to Claude."])
            return 4
        t_start = time.time()
        if not a.finalize_only:
            for i, r in enumerate(RATES, 1):
                failed = run_phase(i, r)
                if failed:
                    write_summary("STOPPED: simulation failure", [
                        f"- rate {r}: seeds {failed} did not finish after two attempts.",
                        f"- {n_finished_all()} of {len(RATES) * len(SEEDS)} runs are finished; the next rates were NOT started.",
                        "- Finished runs are kept. Send the text above (and driver.log of the failed runs) to Claude; do not change any setting.",
                        "- Starting the same command again repeats only the unfinished runs."])
                    return 2
        problems, result = finalize()
        hours = (time.time() - t_start) / 3600
        if problems:
            write_summary("FINISHED WITH PROBLEMS in the final checks", [f"- {p}" for p in problems] + [f"- time of this session: {hours:.1f} h", "- No Tg was computed. Send this text to Claude."])
            return 3
        flagged = {r: v[2] for r, v in result.items() if v[2] != "none"}
        lines = [f"- all {len(RATES) * len(SEEDS)} runs finished; all_curves.csv written and checked ({sum(KB.points_per_run(float(r)) * len(SEEDS) for r in RATES)} rows)",
                 f"- time of this session: {hours:.1f} h"]
        for r in RATES:
            if r in result:
                lines.append(f"- rate {r}: {result[r][0]} of {result[r][1]} runs pass C1 to C3; flagged seeds: {result[r][2]}")
        if flagged:
            lines.append("- flagged runs are KEPT (plan section 7); the primary analysis uses all runs, a sensitivity analysis leaves them out.")
            for r, v in flagged.items():
                if v.count(",") + 1 >= 3:
                    lines.append(f"- rate {r}: three or more runs flagged: by plan section 7 no glass Tg is interpreted at this rate.")
        lines.append("- NEXT: send kg_data_stiff20\\all_curves.csv and this text to Claude. Do not run any Tg analysis yourself.")
        write_summary("ALL MAIN RUNS FINISHED" + (" (some runs flagged by the screening)" if flagged else " (no run flagged)"), lines)
        return 0
    except KeyboardInterrupt:
        say("STOPPED by Ctrl+C. Runs that were not finished start again from their beginning when the same command is started again.")
        return 130
    except Exception:
        import traceback
        say("PROGRAM ERROR (not a simulation result):")
        for ln in traceback.format_exc().splitlines():
            say("   " + ln)
        return 1
    finally:
        keep_awake(False)
        release_lock()


if __name__ == "__main__":
    sys.exit(main())
