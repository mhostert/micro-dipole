"""Simulate the HNL mass grid.

One SIREN campaign per mass at a reference coupling, reweighted afterwards to
any coupling (``bnb_dipole.reweight``).  Each mass is split into independent
runs, with different seeds and neutrino-cone half-angles, that run in parallel
and are pooled on loading (``bnb_dipole.events.load``).  The DarkNews cross-section
tables of each mass are filled once, before its runs, and shared read-only by
all of them (``bnb_dipole.tables``).

Usage::

    python scripts/run_scan.py                          # the default grid
    python scripts/run_scan.py --masses 0.08 0.47
    python scripts/run_scan.py --attempts 400000 --seeds 2 4 4 --jobs 12
    python scripts/run_scan.py --delta 0.2              # 3+2, nu -> N5 -> N4 gamma

Runs are cached: an existing output file is reused.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTDIR = os.path.join(REPO, "data", "sim", "v3")

DEFAULT_MASSES = [0.01, 0.015, 0.02, 0.03, 0.05, 0.065, 0.08, 0.10, 0.12, 0.15,
                  0.20, 0.25, 0.30, 0.38, 0.47, 0.53, 0.60, 0.80, 1.0]
"""HNL masses [GeV].  Brackets the 80-470 MeV range of arXiv:2501.09840 and
both MiniBooNE-excess benchmarks."""

DEFAULT_MASSES_32 = [0.05, 0.08, 0.12, 0.20, 0.30, 0.47]


def build_model(spec: dict):
    from bnb_dipole.model import DipoleModel, Dipole32Model

    if "delta" in spec:
        return Dipole32Model(m4=spec["m4"], delta=spec["delta"],
                             d_mu5=spec["d_mu5"], d_45=spec["d_45"],
                             hnl_type=spec["hnl_type"])
    return DipoleModel(m4=spec["m4"], d_mu=spec["d_ref"],
                       hnl_type=spec["hnl_type"])


def one_run(spec: dict, job: tuple, attempts: int, outdir: str,
            overwrite: bool) -> tuple:
    """One SIREN run, in its own process (DarkNews caches its model globally)."""

    from bnb_dipole.simulate import SimulationConfig, run

    seed, cone = job
    start = time.time()
    config = SimulationConfig(model=build_model(spec), n_attempts=attempts,
                              seed=seed, cone_angle=cone)
    stem = run(config, outdir=outdir, overwrite=overwrite, verbose=False)
    return spec["m4"], job, stem, time.time() - start


def one_tables(spec: dict, outdir: str) -> tuple:
    """Fill the frozen cross-section tables of one mass, if missing."""

    from bnb_dipole.simulate import SimulationConfig, ensure_tables

    start = time.time()
    config = SimulationConfig(model=build_model(spec))
    ensure_tables(config, os.path.join(outdir, "darknews_tables"), verbose=False)
    return spec["m4"], time.time() - start


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masses", type=float, nargs="+", default=None)
    parser.add_argument("--outdir", default=DEFAULT_OUTDIR)
    parser.add_argument("--attempts", type=int, default=200000,
                        help="injection attempts per run")
    parser.add_argument("--cones", type=float, nargs="+",
                        default=[0.005, 0.02, 0.08],
                        help="half-angles of the neutrino cones [rad]")
    parser.add_argument("--seeds", type=int, nargs="+", default=[2, 3, 3],
                        help="number of runs for each cone")
    parser.add_argument("--first-seed", type=int, default=0)
    parser.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    parser.add_argument("--hnl-type", default="dirac", choices=["dirac", "majorana"])
    parser.add_argument("--delta", type=float, default=None,
                        help="mass splitting (m5 - m4)/m4; selects the 3+2 model")
    parser.add_argument("--coupling-ratio", type=float, default=1.0,
                        help="3+2 only: d_45 / d_mu5, held fixed along the scan")
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--manifest", default=None)
    args = parser.parse_args()

    from bnb_dipole.model import reference_coupling, reference_coupling_32

    three_plus_two = args.delta is not None
    masses = args.masses or (DEFAULT_MASSES_32 if three_plus_two else DEFAULT_MASSES)
    if three_plus_two:
        manifest_path = args.manifest or os.path.join(
            args.outdir, f"scan32_manifest_D{args.delta:.4g}.json")
    else:
        manifest_path = args.manifest or os.path.join(
            args.outdir, f"scan_manifest_{args.hnl_type}.json")

    specs = {}
    for m4 in masses:
        if three_plus_two:
            d5 = reference_coupling_32(m4, delta=args.delta,
                                       coupling_ratio=args.coupling_ratio)
            specs[m4] = {"m4": m4, "delta": args.delta, "d_mu5": d5,
                         "d_45": d5 * args.coupling_ratio,
                         "coupling_ratio": args.coupling_ratio,
                         "hnl_type": args.hnl_type}
        else:
            specs[m4] = {"m4": m4,
                         "d_ref": reference_coupling(m4, hnl_type=args.hnl_type),
                         "hnl_type": args.hnl_type}

    manifest = {}
    if os.path.exists(manifest_path):
        with open(manifest_path) as handle:
            manifest = json.load(handle)

    if len(args.seeds) != len(args.cones):
        parser.error("--seeds needs one entry per cone")
    # (seed, cone) for every run of a mass; seeds are unique across cones
    runs, seed = [], args.first_seed
    for cone, count in zip(args.cones, args.seeds):
        for _ in range(count):
            runs.append((seed, cone))
            seed += 1

    os.makedirs(args.outdir, exist_ok=True)
    results = {m4: {} for m4 in masses}
    failures = []
    start = time.time()

    def record(m4):
        key = f"{m4:.6g}"
        entry = dict(specs[m4])
        old = manifest.get(key, {})
        same = all(old.get(k) == v for k, v in entry.items())
        stems = set(old.get("stems", [])) if same else set()
        stems.update(os.path.relpath(s, REPO) for s in results[m4].values())
        entry.update(stems=sorted(stems), cones=list(args.cones),
                     attempts_per_run=args.attempts)
        manifest[key] = entry
        with open(manifest_path, "w") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)

    def submit(pool, jobs):
        futures = {pool.submit(one_run, specs[m4], job, args.attempts,
                               args.outdir, args.overwrite): (m4, job)
                   for m4, job in jobs}
        for future in as_completed(futures):
            m4, job = futures[future]
            try:
                _, _, stem, seconds = future.result()
            except Exception:
                failures.append((m4, job))
                print(f"[bnb-dipole] m={m4} seed={job[0]} FAILED", flush=True)
                traceback.print_exc()
                continue
            results[m4][job] = stem
            record(m4)
            print(f"[bnb-dipole] m={m4:.4g} seed={job[0]} cone={1e3 * job[1]:.0f} mrad "
                  f"done in {seconds / 60:.1f} min (elapsed "
                  f"{(time.time() - start) / 60:.1f} min)", flush=True)

    # Each task gets a fresh interpreter.
    with ProcessPoolExecutor(max_workers=args.jobs, max_tasks_per_child=1) as pool:
        built = set()
        tables = {pool.submit(one_tables, specs[m4], args.outdir): m4
                  for m4 in masses}
        for future in as_completed(tables):
            m4 = tables[future]
            try:
                _, seconds = future.result()
            except Exception:
                failures.append((m4, "tables"))
                print(f"[bnb-dipole] m={m4} tables FAILED", flush=True)
                traceback.print_exc()
                continue
            built.add(m4)
            print(f"[bnb-dipole] m={m4:.4g} tables ready in {seconds / 60:.1f} min",
                  flush=True)
        submit(pool, [(m4, job) for job in runs for m4 in masses if m4 in built])

    print(f"wrote {manifest_path}  ({len(manifest)} mass points)")
    if failures:
        print(f"FAILED: {failures}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
