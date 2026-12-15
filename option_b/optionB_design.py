#!/usr/bin/env python3
"""
optionB_design.py - FROZEN constants of Option B (bootstrap calibration on simulated Flex20 curves).
Written 2026-12-14, before any Option B simulation was run. Do not edit: the campaign and the analysis read these values,
and the design document (OptionB_Design_FROZEN.md) lists the SHA-256 of this file.
"""
import hashlib
import os

HERE = os.path.dirname(os.path.abspath(__file__))

# ----------------------------------------------------------------------------- simulation (same protocol as the 36 existing Flex20 runs)
SYSTEM = "flex20"            # 100 chains x 20 beads, flexible (kbend 0.0), starting density 0.85, LJ reduced units
NCHAINS, LENGTH, KBEND = 100, 20, 0.0
RATE = 1.0e-3                # epsilon/kB per tau; the fastest of the existing Flex20 rates (400 density points per run)
SEED_FIRST, SEED_LAST = 101, 200          # 100 new replicas; seeds 1 to 10 (existing runs) are NOT used
EXISTING_SEEDS = set(range(1, 11))
WORKERS = 2                  # runs at the same time (the 7.5 to 8.3 min per run of plan section 9 was measured with 2)
R_MIN = 60                   # the analysis needs at least this many finished runs
NPTS = 400

# ----------------------------------------------------------------------------- analysis
ESTIMATORS = ("bilinear_fixed", "changepoint_1", "hyperbolic", "logistic")   # the four retained estimators (RQ2 pipeline, unchanged)
N_LIST = (3, 5, 10)          # replicas per test set (the replica numbers of RQ1 up to 10; 10 = the Flex20 analysis at 1e-3)
M_SUBSETS = 200              # random test sets per N (primary design)
M_SUBSETS_FIXED = 100        # random test sets per N (secondary design, fixed split)
B_BOOT = 300                 # bootstrap resamples per test set (the same as the Flex20 and Stiff20 intervals)
MIN_BOOT_FRACTION = 0.8      # a test set is invalid for an estimator if fewer than 80 % of its bootstrap fits succeed
SUBSET_SEED = 20261215       # numpy seed for drawing test sets (stream per N: [SUBSET_SEED, N, design])
BOOT_SEED = 20261216         # numpy seed for the bootstrap (stream per test set: [BOOT_SEED, N, m, design])
TOY_SEED = 20261217
TOY_ITER = 10000
LEVEL = 0.95

# ----------------------------------------------------------------------------- decision rules (descriptive, fixed in advance)
GAP_TRANSFER = 0.10          # coverage below the plain-mean reference by at least this at N=5 and N=10, for >= 3 of 4 estimators
GAP_NO_TRANSFER = 0.05       # gap below this at N=5 and N=10, for >= 3 of 4 estimators

# ----------------------------------------------------------------------------- frozen package files (first 16 hex digits of SHA-256, line ends normalised to LF)
FROZEN = {
    "in.kg_cool": "42ccc3fa5e6d050f",
    "kg_run.py": "b67b08af5b9238bc",
    "kg_rate_analysis.py": "3a2e7aacb12f4c55",
    "kg_structure_check.py": "7ba28db22ccbcdbd",
    "tg_benchmark.py": "0ab5d4989463d456",
}

OUTROOT = os.path.join(HERE, "optionB_data")
OUTDIR = os.path.join(HERE, "optionB_out")


def sha16(path):
    with open(path, "rb") as f:
        return hashlib.sha256(f.read().replace(b"\r\n", b"\n")).hexdigest()[:16]


def check_frozen():
    """Returns a list of problems (empty if every frozen file has the recorded hash)."""
    bad = []
    for name, h in FROZEN.items():
        p = os.path.join(HERE, name)
        if not os.path.exists(p):
            bad.append(f"{name}: missing")
        elif sha16(p) != h:
            bad.append(f"{name}: hash {sha16(p)} differs from the frozen {h}")
    return bad


def run_dir(seed):
    return os.path.join(OUTROOT, f"{SYSTEM}_r{RATE:g}_s{seed}")


def finished(wd):
    return os.path.exists(os.path.join(wd, "rho_T.csv")) and os.path.exists(os.path.join(wd, "run_final.data"))
