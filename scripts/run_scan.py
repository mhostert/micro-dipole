"""Simulate the HNL mass grid that the notebook analyses.

One SIREN campaign per mass -- three region-isolating runs, see
``bnb_dipole.simulate.run_regions`` -- at a reference coupling chosen so that
the sample can afterwards be reweighted to any coupling.

Usage::

    python scripts/run_scan.py                 # the default grid
    python scripts/run_scan.py --masses 0.08 0.47
    python scripts/run_scan.py --n-full 60000  # more statistics

Runs are cached: re-running skips any mass whose output files already exist.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from bnb_dipole.geometry import BNBGeometry
from bnb_dipole.model import DipoleModel, reference_coupling
from bnb_dipole.simulate import run_regions

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTDIR = os.path.join(REPO, "data", "sim")

DEFAULT_MASSES = [0.02, 0.05, 0.08, 0.12, 0.20, 0.30, 0.40, 0.47, 0.60]
"""HNL masses [GeV].  Brackets the 80-470 MeV range of arXiv:2501.09840 and
both MiniBooNE-excess benchmarks."""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masses", type=float, nargs="+", default=DEFAULT_MASSES)
    parser.add_argument("--outdir", default=DEFAULT_OUTDIR)
    parser.add_argument("--n-full", type=int, default=30000)
    parser.add_argument("--n-dump", type=int, default=8000)
    parser.add_argument("--n-detector", type=int, default=8000)
    parser.add_argument("--hnl-type", default="dirac", choices=["dirac", "majorana"])
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--manifest", default=None,
                        help="manifest path; defaults to one per HNL type. "
                             "Give each parallel job its own, then merge with "
                             "scripts/merge_manifests.py")
    args = parser.parse_args()

    geometry = BNBGeometry()
    manifest_path = args.manifest or os.path.join(
        args.outdir, f"scan_manifest_{args.hnl_type}.json")
    manifest = {}
    if os.path.exists(manifest_path) and not args.overwrite:
        with open(manifest_path) as handle:
            manifest = json.load(handle)

    global_start = time.time()
    failures = []
    for i, m4 in enumerate(args.masses):
        d_ref = reference_coupling(m4, hnl_type=args.hnl_type)
        model = DipoleModel(m4=m4, d_mu=d_ref, hnl_type=args.hnl_type)

        print("=" * 72, flush=True)
        print(f"[{i + 1}/{len(args.masses)}] {model.describe()}", flush=True)
        print("=" * 72, flush=True)

        start = time.time()
        try:
            stems = run_regions(
                model,
                outdir=args.outdir,
                n_full=args.n_full,
                n_dump=args.n_dump,
                n_detector=args.n_detector,
                geometry=geometry,
                seed=args.seed,
                overwrite=args.overwrite,
            )
        except Exception:
            # One mass failing must not take the rest of a long batch with it.
            failures.append(m4)
            print(f"\n[bnb-dipole] m={m4} FAILED after "
                  f"{(time.time() - start) / 60:.1f} min:", flush=True)
            traceback.print_exc()
            print(flush=True)
            continue
        elapsed = time.time() - start

        manifest[f"{m4:.6g}"] = {
            "m4": m4,
            "d_ref": d_ref,
            "hnl_type": args.hnl_type,
            "stems": {k: os.path.relpath(v, REPO) for k, v in stems.items()},
            "n_full": args.n_full,
            "n_dump": args.n_dump,
            "n_detector": args.n_detector,
            "seconds": elapsed,
        }
        os.makedirs(args.outdir, exist_ok=True)
        with open(manifest_path, "w") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)
        print(f"\n[bnb-dipole] m={m4} done in {elapsed / 60:.1f} min "
              f"(total {(time.time() - global_start) / 60:.1f} min)\n", flush=True)

    print(f"wrote {manifest_path}  ({len(manifest)} mass points)")
    if failures:
        print(f"FAILED masses: {failures}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
