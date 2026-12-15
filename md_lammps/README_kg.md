# Bead-spring cooling run for LAMMPS (first step toward real density-temperature curves)

Purpose: produce real MD density-temperature curves, many independent replicas, so the
analysis in `tg_benchmark_v02.py` can later be tried on curves that have noise, relaxation and
replica-to-replica scatter that come from a simulation instead of from my generators.

What this is not: a polymer you can compare with experiment. The model is a coarse-grained
Kremer-Grest-type bead-spring melt in Lennard-Jones reduced units. Temperature is in epsilon/kB,
so a "Tg" from it has no kelvin value. It can test how Tg estimators behave on a real simulation,
not what any real polymer does. The "true" Tg of a simulated curve is not known, so these runs
can show spread (replicas, estimator choice, cooling rate) but not bias.

## Files

| File | What it is |
|---|---|
| `in.kg_cool` | LAMMPS input: push-off, equilibration, cooling at zero pressure, density output |
| `kg_run.py` | builds one random chain melt, runs LAMMPS, writes `rho_T.csv` |

## What I measured in the cloud sandbox (2 cores, LAMMPS 22 Jul 2025 build)

- 1,000 beads, 20,000 steps: 15 s, about 1,360 steps/s.
- 2,000 beads, rate 1e-3 (255,000 steps): 5.8 min each, two runs at the same time on the two cores,
  about 725 steps/s each. Two replicas (seeds 1 and 2) gave smooth, nearly identical density curves
  (`sample_rho_T_seed1.csv`, `sample_rho_T_seed2.csv`, figure `kg_sample_curves.png`).
- No jump in density was visible in these two curves, so no sign of crystallization at this rate.
  Two curves at one rate do not rule it out for slower rates or other seeds.
- The v0.1 estimators on these two curves, after multiplying T by 1000 (they were written for T of a
  few hundred K): five of six gave 0.38 to 0.44 (bilinear_fixed 0.383 and 0.432, changepoint_1 0.437
  and 0.415, hyperbolic 0.437 and 0.407, logistic 0.430 and 0.393). `changepoint_bic` gave 0.622 on both
  and `bilinear_auto` failed on seed 1 and gave 1.098 on seed 2. Two curves are a pipeline test, not
  a result, and `bilinear_auto` and `changepoint_bic` are my own rules.

## Plan for the full set (not started; fix it before the runs, change it only in writing)

- Systems: `flex20` first (100 flexible chains of 20 beads). Two more variants are in `kg_batch.py`:
  `stiff20` (bending stiffness 1.5) and `flex10` (200 chains of 10 beads). In the cloud I ran one
  replica of each at rate 1e-3: both ran without errors and gave smooth curves with no density jump
  (figure `kg_variants_curves.png`). With one replica per system the differences between systems
  (changepoint_1 gave 0.437, 0.473 and 0.430) are no bigger than the replica-to-replica scatter, so
  the three variants are not yet shown to be different. Calling them "three chemistries" would
  overstate what they are: they are three coarse-grained model settings.
- 10 replicas per system (seeds 1 to 10), cooling rates 1e-3 and 5e-4.
- Cost on your laptop, measured for rate 1e-3 (2,000 beads, one run at a time): 5.4 min (seed 1) and
  4.2 min (seed 2). The rate 5e-4 run needs 1.8 times as many steps, so I expect about 7.5 to 10 min
  (an extrapolation). Three systems x 10 replicas x both rates is then about 6 to 7.5 hours of one
  core. How well two or more runs at the same time scale on your laptop is not measured yet.

## Step 1. Install LAMMPS on Windows (one time)

1. Go to https://packages.lammps.org/windows.html and download the 64-bit Windows installer.
   The serial program is enough; the MPI package is only needed to run one job on several cores.
   Download only from that address. The page says its installers are not signed and Windows or a
   virus scanner may warn about them, so decide for yourself whether to continue.
2. Run the installer.
3. Open a new "Anaconda Prompt", run `conda activate tg`, then `where lmp`. If it prints a path,
   LAMMPS is found. If it prints nothing, find `lmp.exe` through the Start Menu entry of LAMMPS
   and use its full path with `--lmp` in step 2.

## Step 2. Speed test (about 1 minute)

```
cd /d <path-to-repository>
mkdir lammps_kg
```

Put `in.kg_cool` and `kg_run.py` in that `lammps_kg` folder, then:

```
cd lammps_kg
python kg_run.py --timing
```

With `--lmp` if LAMMPS was not found: `python kg_run.py --timing --lmp "C:\path\to\lmp.exe"`.
Copy the whole printed text and send it back. It says how many steps per second your laptop does and
gives a rough time for one real run.

## Step 3 (after the speed test): one real run

```
python kg_run.py --seed 1 --rate 1e-3 --workdir run_s1
```

Each `--seed` is one independent replica. The result is `run_s1\rho_T.csv` (columns T, rho).

## Step 4. Ten replicas of one system with the batch runner

Put `kg_batch.py` in the same folder as `kg_run.py`, then:

```
python kg_batch.py --systems flex20 --rates 1e-3 --seeds 1-10 --workers 2
```

It runs the seeds two at a time, skips runs that are already finished, and writes
`kg_data\all_curves.csv` (columns system, rate, seed, T, rho) at the end. You can stop it with
Ctrl+C and start the same command again. The first line it prints says how many logical processors
your computer reports; `--workers` should not be larger than the number of physical cores.
Expected time at 2 workers: about 25 to 30 minutes if two runs do not slow each other down, up to
about 50 minutes if they do.

