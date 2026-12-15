#!/usr/bin/env python3
"""
kg_structure_check.py - structural-order screen for LAMMPS data files of the bead-spring melt (numpy + scipy only).

It reads snapshots written by LAMMPS write_data (Atoms section with image flags, Bonds section) and reports, per snapshot:

  p2_bond        global nematic order parameter of all bond vectors (largest eigenvalue of the Q tensor).
  p2_end         the same for the chain end-to-end vectors.
  s_loc          local inter-chain alignment: mean P2(cos angle) between bonds of DIFFERENT chains whose midpoints
                 are closer than 2.0 sigma (about 0 for random orientation, 1 for parallel bonds).
  q6_frac        fraction of beads with Steinhardt q6 above 0.45, neighbours closer than 1.4 sigma (positional order:
                 perfect fcc is about 0.575, hcp about 0.485, a liquid or glass mostly below 0.4).
  g_max          highest value of the radial distribution function g(r) of all beads for 1.5 <= r <= 4.0 sigma
                 (an amorphous melt or glass has second-shell values near 1; a crystal has sharp, much higher peaks).
  g1_pos, g1_h   position and height of the first peak of g(r).

HOW TO READ THEM (important):
  * P2 measures alignment of chains (nematic order). A low P2 does NOT rule out crystals made of many differently
    oriented domains, and a high P2 is not by itself crystallinity. s_loc, q6_frac and g(r) look at local order, but none
    of the four proves the absence of order: they screen for the orders they were built for.
  * The thresholds in CRITERIA were set from existing snapshots and from artificial ordered controls BEFORE any pilot
    run (see analysis_plan.md); they are not literature values.

Usage
  python kg_structure_check.py --snap run_snap_T0.2.data --label s1_T0.2 --out structure_metrics.csv
  python kg_structure_check.py --pair run_snap_T1.2.data run_snap_T0.2.data --label s1 --out structure_metrics.csv --gr s1_gr.csv
      (--pair also evaluates the pilot acceptance criteria S1 to S4 and prints PASS or FAIL)
Writes only the files given by --out and --gr.
"""
import argparse
import os
import sys

import numpy as np

try:
    from scipy.spatial import cKDTree
    from scipy.special import sph_harm_y as _sph
    def Y6(m, theta, phi):
        return _sph(6, m, theta, phi)
except ImportError:                                           # older SciPy
    from scipy.spatial import cKDTree
    from scipy.special import sph_harm as _sph_old
    def Y6(m, theta, phi):
        return _sph_old(m, 6, phi, theta)

R_NEIGH_Q6 = 1.4        # sigma, neighbour cut-off for q6
R_LOC = 2.0             # sigma, bond-midpoint distance for the local alignment
Q6_CUT = 0.45           # a bead counts as "crystal-like" above this q6
GR_DR, GR_RMAX = 0.02, 4.0

# Structure criteria S1 to S4, fixed 2026-12-13 BEFORE any stiff20 run (see analysis_plan.md, section "RQ2 independent
# validation on a second model"). A run (snapshot at T=1.2 and snapshot at T=0.2) passes only if ALL hold. The numbers are
# round conventions placed between the existing glass snapshots and artificial ordered controls; they are not literature
# values and are not changed after the pilot has started.
CRITERIA = {
    "p2_bond_T02_max": 0.10,        # S1: nematic alignment of bonds at T=0.2 (random-bond 99th percentile for 1,900 bonds is 0.037)
    "p2_end_T02_max": 0.30,         # S1: nematic alignment of end-to-end vectors at T=0.2 (random 99th percentile for 100 vectors is 0.162)
    "s_loc_T02_max": 0.10,          # S2: local alignment of bonds of different chains at T=0.2
    "s_loc_rise_max": 0.05,         # S2: s_loc(T0.2) - s_loc(T1.2)
    "q6_frac_T02_max": 0.25,        # S3: fraction of beads with q6 > 0.45 at T=0.2
    "q6_frac_rise_max": 0.08,       # S3: q6_frac(T0.2) - q6_frac(T1.2)
    "g_max_T02_max": 1.60,          # S4: highest g(r) value for 1.5 <= r <= 4.0 sigma at T=0.2
}
ABS_KEYS = ["p2_bond_T02_max", "p2_end_T02_max", "s_loc_T02_max", "q6_frac_T02_max", "g_max_T02_max"]   # criteria that need only the T=0.2 snapshot


def read_snapshot(path):
    """Return dict(L, lo, pos (unwrapped), mol, bonds (0-based pairs), ids) from a LAMMPS data file."""
    with open(path, errors="replace") as f:
        lines = [ln.rstrip("\n") for ln in f]
    lo, hi = np.zeros(3), np.zeros(3)
    sections, cur = {}, None
    names = {"Masses", "Atoms", "Velocities", "Bonds", "Angles", "Dihedrals", "Impropers", "Pair Coeffs", "Bond Coeffs", "Angle Coeffs"}
    for ln in lines:
        s = ln.strip()
        head = s.split("#")[0].strip()
        if head in names:
            cur = head
            sections[cur] = []
            continue
        if cur is None:
            parts = s.split()
            if len(parts) >= 4 and parts[2:4] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
                k = "xyz".index(parts[2][0])
                lo[k], hi[k] = float(parts[0]), float(parts[1])
        elif s:
            sections[cur].append(s.split())
    at = np.array([[float(x) for x in r[:9]] for r in sections["Atoms"]])
    order = np.argsort(at[:, 0])
    at = at[order]
    ids = at[:, 0].astype(int)
    mol = at[:, 1].astype(int)
    L = hi - lo
    pos = at[:, 3:6] + at[:, 6:9] * L            # unwrapped with the image flags
    idx = {a: i for i, a in enumerate(ids)}
    bonds = np.array([[idx[int(r[2])], idx[int(r[3])]] for r in sections["Bonds"]])
    return dict(L=L, lo=lo, pos=pos, mol=mol, bonds=bonds, ids=ids)


def p2_largest(vec):
    u = vec / np.linalg.norm(vec, axis=1, keepdims=True)
    Q = 1.5 * (u.T @ u) / len(u) - 0.5 * np.eye(3)
    return float(np.linalg.eigvalsh(Q)[-1])


def p2_random_p99(n, draws=2000, seed=7):
    rng = np.random.default_rng(seed)
    v = rng.normal(size=(draws, n, 3))
    u = v / np.linalg.norm(v, axis=2, keepdims=True)
    Q = 1.5 * np.einsum("dni,dnj->dij", u, u) / n - 0.5 * np.eye(3)
    return float(np.percentile(np.linalg.eigvalsh(Q)[:, -1], 99))


def radial_distribution(wrapped, L, rmax=GR_RMAX, dr=GR_DR):
    n = len(wrapped)
    tree = cKDTree(wrapped, boxsize=L)
    pairs = tree.query_pairs(rmax, output_type="ndarray")
    d = np.linalg.norm(wrapped[pairs[:, 0]] - wrapped[pairs[:, 1]] - L * np.round((wrapped[pairs[:, 0]] - wrapped[pairs[:, 1]]) / L), axis=1)
    edges = np.arange(0.0, rmax + dr / 2, dr)
    h, _ = np.histogram(d, bins=edges)
    r = 0.5 * (edges[1:] + edges[:-1])
    rho = n / np.prod(L)
    g = 2.0 * h / (n * rho * 4.0 * np.pi * r ** 2 * dr)
    return r, g


def steinhardt_q6(wrapped, L, rc=R_NEIGH_Q6):
    n = len(wrapped)
    tree = cKDTree(wrapped, boxsize=L)
    pairs = tree.query_pairs(rc, output_type="ndarray")
    i = np.concatenate([pairs[:, 0], pairs[:, 1]])
    j = np.concatenate([pairs[:, 1], pairs[:, 0]])
    d = wrapped[j] - wrapped[i]
    d -= L * np.round(d / L)
    rr = np.linalg.norm(d, axis=1)
    theta = np.arccos(np.clip(d[:, 2] / rr, -1, 1))
    phi = np.arctan2(d[:, 1], d[:, 0])
    nb = np.bincount(i, minlength=n).astype(float)
    acc = np.zeros(n)
    for m in range(-6, 7):
        y = Y6(m, theta, phi)
        re = np.bincount(i, weights=y.real, minlength=n)
        im = np.bincount(i, weights=y.imag, minlength=n)
        acc += re ** 2 + im ** 2
    with np.errstate(invalid="ignore", divide="ignore"):
        q6 = np.sqrt(4.0 * np.pi / 13.0 * acc) / nb
    q6[nb == 0] = np.nan
    return q6, nb


def metrics_from_arrays(L, lo, pos, mol, bonds, ids=None):
    """All screen metrics for one configuration. pos are unwrapped positions; bonds are 0-based index pairs."""
    wrapped = np.mod(pos - lo, L)
    bv = pos[bonds[:, 1]] - pos[bonds[:, 0]]
    mid = np.mod(pos[bonds[:, 0]] + 0.5 * bv - lo, L)
    out = {"n_beads": len(pos), "n_bonds": len(bonds), "box": float(L[0]), "bond_len_mean": float(np.linalg.norm(bv, axis=1).mean()),
           "bond_len_max": float(np.linalg.norm(bv, axis=1).max())}
    out["p2_bond"] = p2_largest(bv)
    out["p2_bond_random_p99"] = p2_random_p99(len(bv))
    # end-to-end vectors
    first, last = {}, {}
    order = np.arange(len(pos)) if ids is None else np.argsort(ids)
    for k in order:
        m = mol[k]
        first.setdefault(m, k)
        last[m] = k
    ee = np.array([pos[last[m]] - pos[first[m]] for m in first])
    out["p2_end"] = p2_largest(ee)
    out["p2_end_random_p99"] = p2_random_p99(len(ee))
    # local inter-chain alignment of bonds
    u = bv / np.linalg.norm(bv, axis=1, keepdims=True)
    mb = mol[bonds[:, 0]]
    tree = cKDTree(mid, boxsize=L)
    pr = tree.query_pairs(R_LOC, output_type="ndarray")
    pr = pr[mb[pr[:, 0]] != mb[pr[:, 1]]]
    c = np.einsum("ij,ij->i", u[pr[:, 0]], u[pr[:, 1]])
    out["s_loc"] = float(np.mean(0.5 * (3 * c ** 2 - 1))) if len(c) else float("nan")
    out["s_loc_pairs"] = int(len(c))
    q6, nb = steinhardt_q6(wrapped, L)
    ok = np.isfinite(q6)
    out["q6_frac"] = float(np.mean(q6[ok] > Q6_CUT))
    out["q6_median"] = float(np.median(q6[ok]))
    out["q6_p95"] = float(np.percentile(q6[ok], 95))
    out["neigh_mean"] = float(nb.mean())
    r, g = radial_distribution(wrapped, L)
    sel = (r >= 1.5) & (r <= GR_RMAX)
    out["g_max"] = float(g[sel].max())
    p = (r >= 0.8) & (r <= 1.4)
    out["g1_pos"] = float(r[p][np.argmax(g[p])])
    out["g1_h"] = float(g[p].max())
    return out, (r, g)


def metrics_from_file(path):
    s = read_snapshot(path)
    return metrics_from_arrays(s["L"], s["lo"], s["pos"], s["mol"], s["bonds"], s["ids"])


def evaluate_pair(m_hot, m_cold):
    """Pilot acceptance criteria S1 to S4 for one run: (T=1.2 snapshot, T=0.2 snapshot). Returns list of (name, value, limit, pass)."""
    c = CRITERIA
    rows = [
        ("S1 p2_bond(T0.2)", m_cold["p2_bond"], c["p2_bond_T02_max"], m_cold["p2_bond"] <= c["p2_bond_T02_max"]),
        ("S1 p2_end(T0.2)", m_cold["p2_end"], c["p2_end_T02_max"], m_cold["p2_end"] <= c["p2_end_T02_max"]),
        ("S2 s_loc(T0.2)", m_cold["s_loc"], c["s_loc_T02_max"], m_cold["s_loc"] <= c["s_loc_T02_max"]),
    ]
    if m_hot is not None:
        d = m_cold["s_loc"] - m_hot["s_loc"]
        rows.append(("S2 s_loc rise", d, c["s_loc_rise_max"], d <= c["s_loc_rise_max"]))
    rows.append(("S3 q6_frac(T0.2)", m_cold["q6_frac"], c["q6_frac_T02_max"], m_cold["q6_frac"] <= c["q6_frac_T02_max"]))
    if m_hot is not None:
        d = m_cold["q6_frac"] - m_hot["q6_frac"]
        rows.append(("S3 q6_frac rise", d, c["q6_frac_rise_max"], d <= c["q6_frac_rise_max"]))
    rows.append(("S4 g_max(T0.2)", m_cold["g_max"], c["g_max_T02_max"], m_cold["g_max"] <= c["g_max_T02_max"]))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--snap", nargs="+", help="one or more data files")
    ap.add_argument("--pair", nargs=2, metavar=("T12_FILE", "T02_FILE"), help="snapshot at T=1.2 and at T=0.2 of ONE run; evaluates the pilot criteria")
    ap.add_argument("--abs-check", action="store_true", help="with --snap: also evaluate the criteria that need only a T=0.2 snapshot")
    ap.add_argument("--quiet", action="store_true", help="with --abs-check: one line per file and a count (for many files)")
    ap.add_argument("--label", default="run")
    ap.add_argument("--out", default=None, help="CSV with one row per snapshot")
    ap.add_argument("--gr", default=None, help="CSV with g(r) of each snapshot")
    a = ap.parse_args()
    if not a.snap and not a.pair:
        ap.error("give --snap or --pair")
    if a.snap:                                     # Windows does not expand * for Python: do it here
        import glob
        exp = []
        for p in a.snap:
            exp.extend(sorted(glob.glob(p)) if any(c in p for c in "*?[") else [p])
        if not exp:
            ap.error("no file matches " + " ".join(a.snap))
        a.snap = exp
    files = list(a.snap or []) + (list(a.pair) if a.pair else [])
    labels = [os.path.join(os.path.basename(os.path.dirname(os.path.abspath(f))), os.path.basename(f)) for f in files]   # folder/file, so equal file names stay distinct
    res, grs = [], {}
    for f, lab in zip(files, labels):
        m, (r, g) = metrics_from_file(f)
        m["file"] = lab
        m["label"] = a.label
        res.append(m)
        grs[lab] = g
        if not a.quiet:
            print(f"{lab}: p2_bond {m['p2_bond']:.3f} (random p99 {m['p2_bond_random_p99']:.3f}), p2_end {m['p2_end']:.3f} (random p99 {m['p2_end_random_p99']:.3f}), "
                  f"s_loc {m['s_loc']:.3f}, q6_frac {m['q6_frac']:.3f}, g_max {m['g_max']:.2f}, g1 {m['g1_pos']:.2f}/{m['g1_h']:.2f}, max bond {m['bond_len_max']:.3f}")
    if a.out:
        import csv
        keys = list(res[0].keys())
        with open(a.out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(res)
    if a.gr:
        with open(a.gr, "w") as fh:
            fh.write("r," + ",".join(labels) + "\n")
            for k in range(len(r)):
                fh.write(f"{r[k]:.4f}," + ",".join(f"{grs[l][k]:.5f}" for l in labels) + "\n")
    if a.pair or a.abs_check:
        if a.pair:
            rows = evaluate_pair(res[0], res[1])
            print("\nStructure criteria S1 to S4 for", a.label, "(T=1.2 snapshot and T=0.2 snapshot)")
        else:
            print("\nStructure criteria that need only the T=0.2 snapshot (the two rise criteria are NOT checked):")
        n_pass = 0
        for k in ([] if a.pair else range(len(res))):
            rows = evaluate_pair(None, res[k])
            ok = all(p for *_, p in rows)
            n_pass += ok
            if a.quiet:
                bad = "; ".join(f"{n} {v:.3f} > {l:.3f}" for n, v, l, p in rows if not p)
                print(f"  {res[k]['file']}: {'PASS' if ok else 'FAIL (' + bad + ')'}")
                continue
            print(" ", res[k]["file"])
            for name, val, lim, p in rows:
                print(f"    {name:20s} {val:8.3f}   limit {lim:6.3f}   {'PASS' if p else 'FAIL'}")
            print("    ->", "PASS" if ok else "FAIL")
        if not a.pair:
            print(f"{n_pass} of {len(res)} snapshots pass the absolute criteria")
        if a.pair:
            ok = True
            for name, val, lim, p in rows:
                print(f"  {name:20s} {val:8.3f}   limit {lim:6.3f}   {'PASS' if p else 'FAIL'}")
                ok = ok and p
            print("STRUCTURE SCREEN:", "PASS" if ok else "FAIL")


if __name__ == "__main__":
    main()
