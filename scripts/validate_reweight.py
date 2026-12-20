"""Validate coupling reweighting against direct SIREN runs at one mass.

Each direct run is an independent simulation at its own coupling.  The
reweighted rate is the reference run moved to that coupling.

    python scripts/validate_reweight.py --jobs 4
"""
import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "data", "sim", "v3", "validation")
M4 = 0.08
D_TEST = [1.0e-7, 2.5e-7, 6.0e-7, 1.5e-6]
D_REF = 2.5e-7


def one(args):
    d, attempts, seed, cone = args
    from bnb_dipole.model import DipoleModel
    from bnb_dipole.simulate import SimulationConfig, run

    config = SimulationConfig(model=DipoleModel(m4=M4, d_mu=d),
                              n_attempts=attempts, seed=seed, cone_angle=cone)
    return d, run(config, outdir=OUT, verbose=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--attempts", type=int, default=150000)
    parser.add_argument("--seeds", type=int, default=2)
    parser.add_argument("--cone", type=float, default=0.04)
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    from bnb_dipole.events import load
    from bnb_dipole.model import DipoleModel
    from bnb_dipole.reweight import reweight
    from bnb_dipole import constants as c

    jobs = [(d, args.attempts, s, args.cone) for s in range(args.seeds)
            for d in D_TEST]
    stems = {d: [] for d in D_TEST}
    with ProcessPoolExecutor(max_workers=args.jobs, max_tasks_per_child=1) as pool:
        # the first job fills the tables that all couplings share
        for batch in (jobs[:1], jobs[1:]):
            for d, stem in pool.map(one, batch):
                stems[d].append(stem)

    reference = DipoleModel(m4=M4, d_mu=D_REF)
    ref_events = load(stems[D_REF])
    pot = c.POT_PHOTON_SEARCH

    rows = []
    for d in D_TEST:
        target = DipoleModel(m4=M4, d_mu=d)
        direct = load(stems[d])
        w = reweight(ref_events, reference, target) * pot
        row = dict(d=d, direct=direct.rate(), direct_error=direct.rate_error(),
                   reweighted=float(w.sum()),
                   reweighted_error=float(np.sqrt(np.sum(w**2))),
                   n_fid_direct=len(direct), n_fid_ref=len(ref_events))
        row["ratio"] = row["reweighted"] / row["direct"]
        row["pull"] = ((row["reweighted"] - row["direct"])
                       / np.hypot(row["direct_error"], row["reweighted_error"]))
        rows.append(row)
        print(f"d={d:.3g}  direct={row['direct']:10.3f} +- {row['direct_error']:.3f}  "
              f"reweighted={row['reweighted']:10.3f} +- {row['reweighted_error']:.3f}  "
              f"ratio={row['ratio']:.3f}  pull={row['pull']:+.2f}", flush=True)

    with open(os.path.join(REPO, "data", "sim", "v3", "reweight_validation.json"), "w") as fh:
        json.dump(rows, fh, indent=2)
    print("\nwrote data/sim/v3/reweight_validation.json")


if __name__ == "__main__":
    main()
