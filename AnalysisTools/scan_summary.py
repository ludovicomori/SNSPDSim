#!/usr/bin/env python3
"""Combine the jobs of a scan into one efficiency with an error bar.

    scan_summary.py outputs/<...>_scan          # a scan directory
    scan_summary.py outputs/*_C_meander1mm_scan_s*   # or explicit run dirs

WHAT IT READS
-------------
Only each job's config/efficiency.txt (written by phonon_arrival_time.py), and
from it only three numbers per job:

    A_i  weighted phonon energy absorbed at the wire     [eV]
    P_i  energy put into the phonon system (denominator) [eV]
    e_i  that job's own efficiency, A_i / P_i

It never opens the ROOT or hits files, so it produces no combined plot.

THE METHOD
----------
Central value — the POOLED efficiency, a ratio of sums:

    R = sum(A_i) / sum(P_i)

  This is "the fraction of all the energy deposited in the phonon system, over
  every proton in the scan, that reached the wire". Jobs that put more energy
  into the phonon system count for more, which is what the question asks.

Uncertainty — the standard error of that ratio (ratio estimator / delta method,
e.g. Cochran, "Sampling Techniques", eq. 6.9):

    r_i       = A_i - R * P_i                        residual of job i
    sigma_R^2 = sum(r_i^2) / (n - 1) / n / mean(P)^2

  r_i asks "how much more or less did job i collect than the pooled efficiency
  predicts for its energy?". If every job had exactly efficiency R, every r_i
  would be zero and so would the error. Dividing by (n-1) is the usual sample
  variance, by n turns it into an error on a mean, and by mean(P)^2 converts
  eV back into a dimensionless efficiency.

Cross-check — the plain standard error of the per-job efficiencies:

    sem = std(e_i, ddof=1) / sqrt(n)

  This belongs to a slightly different estimator (the unweighted mean of the
  e_i), so it is printed for comparison only. When the jobs agree closely the
  two errors agree closely; a large difference means energetic and quiet
  protons collect differently, which is worth knowing in itself.

Every job must be run at a distinct seed (scan_local.sh does this): without
--seed Geant4 is bit-identical on every start, and n copies of one event would
give a zero error bar that means nothing.
"""
import argparse
import os
import re
import sys

import numpy as np

# Pattern -> the number it captures, as written by phonon_arrival_time.py.
PATTERNS = {
    "absorbed": r"phonon KE absorbed \(weighted\)\s*:\s*([0-9.eE+-]+)",
    "primary":  r"energy into the phonon system:\s*([0-9.eE+-]+)",
    "eff":      r"ENERGY COLLECTION EFFICIENCY\s*:\s*([0-9.eE+-]+)",
    "nev":      r"EFFICIENCY.*\(\s*([0-9]+)\s+events?\s*\)",
    "maxb":     r"max boundary steps on one track:\s*([0-9]+)",
}


def read_job(run_dir):
    """Return the numbers from one job's efficiency.txt, or None if unusable."""
    path = os.path.join(run_dir, "config", "efficiency.txt")
    if not os.path.isfile(path):
        return None
    text = open(path).read()
    job = {"dir": run_dir}
    for key, pattern in PATTERNS.items():
        match = re.search(pattern, text)
        job[key] = float(match.group(1)) if match else float("nan")
    if not (np.isfinite(job["primary"]) and job["primary"] > 0):
        return None                       # no denominator: nothing to pool
    return job


def find_jobs(paths):
    """Expand a scan directory into its job directories; pass run dirs through."""
    jobs = []
    for p in (p.rstrip("/") for p in paths):
        if os.path.isdir(os.path.join(p, "config")):      # already a run dir
            jobs.append(p)
        elif os.path.isdir(p):                            # a scan dir
            jobs.extend(sorted(e.path for e in os.scandir(p)
                               if os.path.isdir(os.path.join(e.path, "config"))))
    return jobs


def pooled_efficiency(absorbed, primary):
    """Ratio of sums and its standard error (see the module docstring).

    Returns (R, sigma_R). sigma_R is nan with fewer than two jobs.
    """
    n = len(absorbed)
    R = absorbed.sum() / primary.sum()
    if n < 2:
        return R, float("nan")

    residuals = absorbed - R * primary                  # eV, one per job
    variance_of_residuals = (residuals ** 2).sum() / (n - 1)
    sigma_R = np.sqrt(variance_of_residuals / n) / primary.mean()
    return R, sigma_R


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+", help="scan directory or run directories")
    ap.add_argument("--quiet", action="store_true", help="omit the per-job table")
    args = ap.parse_args()

    dirs = find_jobs(args.paths)
    jobs = [j for j in map(read_job, dirs) if j is not None]
    skipped = sorted(set(dirs) - {j["dir"] for j in jobs})
    if not jobs:
        print("scan_summary: no usable jobs (need config/efficiency.txt "
              "with a non-zero denominator)", file=sys.stderr)
        return 1

    absorbed = np.array([j["absorbed"] for j in jobs])   # A_i
    primary  = np.array([j["primary"]  for j in jobs])   # P_i
    per_job  = absorbed / primary                        # e_i
    n        = len(jobs)

    if not args.quiet:
        print(f"{'job':<46} {'events':>6} {'eff %':>8} {'absorbed eV':>12} {'primary eV':>12}")
        print("-" * 88)
        for j, e in zip(jobs, per_job):
            print(f"{os.path.basename(j['dir'])[-46:]:<46} {j['nev']:>6.0f} "
                  f"{100*e:>8.3f} {j['absorbed']:>12.0f} {j['primary']:>12.0f}")
        print("-" * 88)

    R, sigma_R = pooled_efficiency(absorbed, primary)

    print(f"\njobs pooled                : {n}   "
          f"({np.nansum([j['nev'] for j in jobs]):.0f} events)")
    print(f"energy absorbed at wire    : {absorbed.sum():.0f} eV")
    print(f"energy into phonon system  : {primary.sum():.0f} eV")

    if n < 2:
        print(f"\nENERGY COLLECTION EFFICIENCY : {100*R:.3f} %   "
              f"(one job: no error available)")
    else:
        sem = per_job.std(ddof=1) / np.sqrt(n)
        print(f"\nENERGY COLLECTION EFFICIENCY : {100*R:.3f} +- {100*sigma_R:.3f} %")
        print(f"  central value : pooled ratio sum(A)/sum(P) over {n} jobs")
        print(f"  error         : standard error of that ratio (delta method)")
        print(f"  cross-check   : plain s.e.m. of per-job efficiencies = "
              f"+- {100*sem:.3f} %   (mean {100*per_job.mean():.3f} %)")
        print(f"  per-job range : {100*per_job.min():.3f} .. {100*per_job.max():.3f} %")

        # The denominator is not a constant between protons (docs/TODO.md A10).
        spread_P = primary.std(ddof=1) / primary.mean()
        print(f"\ndenominator scatter        : {100*spread_P:.1f} % r.m.s. between jobs "
              f"({primary.min():.0f} .. {primary.max():.0f} eV)")
        if spread_P > 0.10:
            print("  NB: absolute energies fluctuate this much per proton; compare")
            print("  efficiencies between configurations, not absolute energies.")

    print(f"\nmax boundary steps seen    : {np.nanmax([j['maxb'] for j in jobs]):.0f}   "
          f"(all boundary steps incl. transmissions; the $G4CMP_PHON_BOUNCES cap counts\n"
          f"                              reflections only, so this can exceed it harmlessly)")

    if skipped:
        print(f"\nskipped {len(skipped)} job(s) with no usable efficiency.txt:",
              file=sys.stderr)
        for d in skipped:
            print(f"  {d}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
