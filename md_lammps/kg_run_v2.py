#!/usr/bin/env python3
"""
kg_run_v2.py - kg_run.py (unchanged logic) but with in.kg_cool_v2: it also saves snapshots of the melt at T = 1.2
(<workdir>/run_T1.2.data) and at the end of cooling (run_T0.2.data, run_final.data) and the potential energy per window
(run_pe.dat). Used for the stiff20 validation (analysis_plan.md, section "RQ2 independent validation on a second model").
The chain construction, seeds, rates, LAMMPS settings and the rho_T.csv output are the same as in kg_run.py.

What it does
  1. builds a random-walk polymer melt (numpy only) and writes a LAMMPS data file;
  2. calls LAMMPS (serial executable) with in.kg_cool_v2;
  3. checks that the snapshots exist, reads the log and the density file, writes <workdir>/rho_T.csv and prints a short summary.

Units are Lennard-Jones reduced units: temperature is in epsilon/kB, not in kelvin.

Examples
  python kg_run_v2.py --nchains 100 --length 20 --kbend 1.5 --seed 1 --rate 1e-4 --workdir pilot_s1
  python kg_run_v2.py --nchains 100 --length 20 --kbend 1.5 --seed 1 --rate 3e-2 --neq 2000 --workdir smoke_v2   # about 1 min

Needs: Python 3 with numpy, and LAMMPS installed (the Windows installer from packages.lammps.org
puts the serial program on the PATH; if it is not found, give it with --lmp C:\\full\\path\\lmp.exe).
Keep in.kg_cool_v2 in the same folder as this file.
"""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def find_lmp(user_choice):
    if user_choice:
        path = shutil.which(user_choice) or (user_choice if os.path.exists(user_choice) else None)
        if path:
            return path
        sys.exit(f"LAMMPS program not found: {user_choice}")
    for name in ("lmp", "lmp_serial", "lmp.exe", "lmp_mpi", "lammps"):
        path = shutil.which(name)
        if path:
            return path
    sys.exit("LAMMPS program not found on the PATH. Install LAMMPS, or pass --lmp <full path>.")


def make_chains(nchains, length, density, seed, path, bond=0.97):
    """Random-walk chains in a cubic periodic box, written as a LAMMPS data file."""
    rng = np.random.default_rng(seed)
    n = nchains * length
    box = (n / density) ** (1.0 / 3.0)
    unwrapped = np.zeros((n, 3))
    mol = np.zeros(n, dtype=int)
    bonds, angles = [], []
    k = 0
    for c in range(nchains):
        p = rng.uniform(0.0, box, 3)
        for i in range(length):
            if i > 0:
                v = rng.normal(size=3)
                p = p + bond * v / np.linalg.norm(v)
            unwrapped[k] = p
            mol[k] = c + 1
            if i > 0:
                bonds.append((k, k + 1))            # atom ids are 1-based: (k, k+1) joins atoms k and k+1
            if i > 1:
                angles.append((k - 1, k, k + 1))
            k += 1
    image = np.floor(unwrapped / box).astype(int)
    wrapped = unwrapped - image * box
    with open(path, "w", newline="\n") as f:
        f.write("Bead-spring melt made by kg_run.py\n\n")
        f.write(f"{n} atoms\n{len(bonds)} bonds\n{len(angles)} angles\n")
        f.write("1 atom types\n1 bond types\n1 angle types\n\n")
        f.write(f"0.0 {box:.6f} xlo xhi\n0.0 {box:.6f} ylo yhi\n0.0 {box:.6f} zlo zhi\n\n")
        f.write("Masses\n\n1 1.0\n\nAtoms # angle\n\n")
        for i in range(n):
            x, y, z = wrapped[i]
            ix, iy, iz = image[i]
            f.write(f"{i + 1} {mol[i]} 1 {x:.6f} {y:.6f} {z:.6f} {ix} {iy} {iz}\n")
        f.write("\nBonds\n\n")
        for j, (a, b) in enumerate(bonds, 1):
            f.write(f"{j} 1 {a} {b}\n")
        f.write("\nAngles\n\n")
        for j, (a, b, c) in enumerate(angles, 1):
            f.write(f"{j} 1 {a} {b} {c}\n")
    return box


def read_rho_T(path):
    rows = []
    with open(path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.split()
            if len(parts) == 3:                      # step, T, rho (a header line of the fix has 2 numbers)
                rows.append([float(x) for x in parts])
    return np.array(rows)


def last_performance(log_text):
    hits = re.findall(r"([\d.]+) timesteps/s", log_text)
    return float(hits[-1]) if hits else None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nchains", type=int, default=100)
    ap.add_argument("--length", type=int, default=20, help="beads per chain")
    ap.add_argument("--kbend", type=float, default=0.0, help="chain stiffness, cosine angle energy (0 = flexible)")
    ap.add_argument("--density", type=float, default=0.85, help="starting number density")
    ap.add_argument("--seed", type=int, default=1, help="one seed gives one independent replica")
    ap.add_argument("--rate", type=float, default=5e-4, help="cooling rate in epsilon/kB per tau")
    ap.add_argument("--thi", type=float, default=1.2)
    ap.add_argument("--tlo", type=float, default=0.2)
    ap.add_argument("--neq", type=int, default=40000, help="NPT equilibration steps at the high temperature")
    ap.add_argument("--workdir", default="kg_run")
    ap.add_argument("--lmp", default=None, help="LAMMPS serial program (default: look on the PATH)")
    ap.add_argument("--timing", action="store_true", help="short speed test (small, fast, not a real run)")
    a = ap.parse_args()

    if a.timing:
        a.nchains, a.length, a.neq = 50, 20, 2000
        a.rate = (a.thi - a.tlo) / (6000 * 0.005)       # exactly 6000 cooling steps
        a.workdir = "kg_timing"
        npush = 2000
    else:
        npush = 5000

    lmp = find_lmp(a.lmp)
    inp = os.path.join(HERE, "in.kg_cool_v2")
    if not os.path.exists(inp):
        sys.exit("in.kg_cool_v2 must be in the same folder as kg_run_v2.py")
    os.makedirs(a.workdir, exist_ok=True)
    data = os.path.join(a.workdir, "chains.data")
    box = make_chains(a.nchains, a.length, a.density, a.seed, data)
    n = a.nchains * a.length
    nsteps = round((a.thi - a.tlo) / (a.rate * 0.005))
    total = npush + 10000 + a.neq + nsteps
    print(f"LAMMPS: {lmp}")
    print(f"system: {a.nchains} chains x {a.length} beads = {n} beads, box {box:.2f}, stiffness {a.kbend}, seed {a.seed}")
    print(f"cooling {a.thi} -> {a.tlo} at rate {a.rate:g} per tau = {nsteps} steps; total about {total} steps")

    cmd = [lmp, "-in", inp, "-log", "log.lammps", "-screen", "none",
           "-var", "datafile", "chains.data", "-var", "out", "run",
           "-var", "seed", str(a.seed), "-var", "rate", f"{a.rate:.8g}",
           "-var", "thi", str(a.thi), "-var", "tlo", str(a.tlo),
           "-var", "neq", str(a.neq), "-var", "npush", str(npush),
           "-var", "kbend", str(a.kbend)]
    t0 = time.time()
    r = subprocess.run(cmd, cwd=a.workdir, capture_output=True, text=True)
    elapsed = time.time() - t0
    log_path = os.path.join(a.workdir, "log.lammps")
    log = open(log_path, errors="replace").read() if os.path.exists(log_path) else ""
    if r.returncode != 0 or "ERROR" in log:
        print("LAMMPS stopped with an error. Last lines of the log:")
        print("\n".join(log.splitlines()[-12:]))
        print(r.stderr[-800:])
        sys.exit(1)

    missing = [f for f in ("run_T1.2.data", "run_T0.2.data", "run_final.data", "run_pe.dat")
               if not os.path.exists(os.path.join(a.workdir, f))]
    if missing:
        print("LAMMPS finished but these output files are missing:", ", ".join(missing))
        sys.exit(1)
    perf = last_performance(log)
    rt = read_rho_T(os.path.join(a.workdir, "run_rhoT.dat"))
    np.savetxt(os.path.join(a.workdir, "rho_T.csv"), rt[:, 1:], delimiter=",", header="T,rho", comments="")
    print(f"finished in {elapsed:.0f} s ({elapsed / 60:.1f} min) for {total} steps = {total / elapsed:.0f} steps/s overall")
    if perf:
        print(f"LAMMPS speed in the cooling part: {perf:.0f} steps/s")
    print(f"density curve: {len(rt)} points, T from {rt[0, 1]:.3f} to {rt[-1, 1]:.3f}, "
          f"rho from {rt[0, 2]:.3f} to {rt[-1, 2]:.3f}  -> {os.path.join(a.workdir, 'rho_T.csv')}")
    if a.timing:
        sp = perf or (total / elapsed)
        print("\nRough time for ONE real run of 100 x 20 beads (2000 beads), if the speed scaled with the number of beads:")
        scale = 1000.0 / 2000.0   # the timing system has 1000 beads; twice the beads is about half the speed
        for rate in (1e-3, 5e-4, 2e-4):
            st = 5000 + 10000 + 40000 + round(1.0 / (rate * 0.005))
            print(f"  rate {rate:g}: {st} steps, about {st / (sp * scale) / 60:.0f} min")
        print("(an extrapolation, not a measurement)")


if __name__ == "__main__":
    main()
