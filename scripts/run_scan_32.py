"""Simulate the 3+2 dipole grid: nu_mu -> N5 -> N4 gamma.

Same structure as ``run_scan.py`` but with two heavy states split by
``delta = (m5 - m4)/m4``.  The production coupling ``d_mu5`` and the decay
coupling ``d_45`` are held at a fixed ratio along the scan, so the limit stays
one-dimensional; see ``bnb_dipole.model.Dipole32Model``.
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
from bnb_dipole.model import Dipole32Model, reference_coupling_32
from bnb_dipole.simulate import run_regions

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DEFAULT_OUTDIR = os.path.join(REPO, "data", "sim")
DEFAULT_MASSES = [0.05, 0.08, 0.12, 0.20, 0.30, 0.47]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--masses", type=float, nargs="+", default=DEFAULT_MASSES)
    parser.add_argument("--delta", type=float, default=0.2)
    parser.add_argument("--coupling-ratio", type=float, default=1.0,
                        help="d_45 / d_mu5, held fixed along the scan")
    parser.add_argument("--outdir", default=DEFAULT_OUTDIR)
    parser.add_argument("--n-full", type=int, default=30000)
    parser.add_argument("--n-dump", type=int, default=8000)
    parser.add_argument("--n-detector", type=int, default=8000)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--overwrite", action="store_true")
    parser.add_argument("--manifest", default=None)
    args = parser.parse_args()

    geometry = BNBGeometry()
    manifest_path = args.manifest or os.path.join(
        args.outdir, f"scan32_manifest_D{args.delta:.4g}.json")
    manifest = {}
    if os.path.exists(manifest_path) and not args.overwrite:
        with open(manifest_path) as handle:
            manifest = json.load(handle)

    failures = []
    global_start = time.time()
    for i, m4 in enumerate(args.masses):
        d_mu5 = reference_coupling_32(m4, delta=args.delta,
                                      coupling_ratio=args.coupling_ratio)
        model = Dipole32Model(m4=m4, delta=args.delta, d_mu5=d_mu5,
                              d_45=d_mu5 * args.coupling_ratio)
        print("=" * 72, flush=True)
        print(f"[{i + 1}/{len(args.masses)}] {model.describe()}", flush=True)
        print("=" * 72, flush=True)

        start = time.time()
        try:
            stems = run_regions(
                model, outdir=args.outdir, n_full=args.n_full,
                n_dump=args.n_dump, n_detector=args.n_detector,
                geometry=geometry, seed=args.seed, overwrite=args.overwrite,
            )
        except Exception:
            failures.append(m4)
            print(f"\n[bnb-dipole] m4={m4} FAILED:", flush=True)
            traceback.print_exc()
            continue
        elapsed = time.time() - start

        manifest[f"{m4:.6g}"] = {
            "m4": m4, "delta": args.delta, "d_mu5": d_mu5,
            "d_45": d_mu5 * args.coupling_ratio,
            "coupling_ratio": args.coupling_ratio, "hnl_type": "dirac",
            "stems": {k: os.path.relpath(v, REPO) for k, v in stems.items()},
            "n_full": args.n_full, "seconds": elapsed,
        }
        os.makedirs(args.outdir, exist_ok=True)
        with open(manifest_path, "w") as handle:
            json.dump(manifest, handle, indent=2, sort_keys=True)
        print(f"\n[bnb-dipole] m4={m4} done in {elapsed / 60:.1f} min "
              f"(total {(time.time() - global_start) / 60:.1f} min)\n", flush=True)

    print(f"wrote {manifest_path}  ({len(manifest)} mass points)")
    if failures:
        print(f"FAILED: {failures}")
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
