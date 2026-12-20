"""Validate coupling reweighting at high mass, near the limit couplings.

At 470 MeV and 1 GeV the limit sits where the HNL decays within centimeters of
its production vertex, while the reference run spreads the decays along the
chord.  The comparison tests the photon conversion averaged over the decay
position (bnb_dipole.reweight.mean_conversion).  Runs with the same seed
contain the same events, so the comparison is paired.

    python scripts/validate_reweight_high_mass.py
"""
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
import numpy as np

OUT = os.path.join(REPO, "data", "sim", "v3", "validation")
POINTS = {0.47: 1.9e-6, 1.0: 9.0e-6}

def one(args):
    m, d, seed = args
    from bnb_dipole.model import DipoleModel
    from bnb_dipole.simulate import SimulationConfig, run
    cfg = SimulationConfig(model=DipoleModel(m4=m, d_mu=d), n_attempts=150000, seed=seed, cone_angle=0.04)
    return m, d, run(cfg, outdir=OUT, verbose=False)

def main():
    from bnb_dipole import constants as c
    from bnb_dipole.events import load
    from bnb_dipole.model import DipoleModel, reference_coupling
    from bnb_dipole.reweight import reweight
    jobs = []
    for m, d in POINTS.items():
        for s in range(3):
            jobs += [(m, reference_coupling(m), s), (m, d, s)]
    stems = {}
    with ProcessPoolExecutor(max_workers=12, max_tasks_per_child=1) as pool:
        for m, d, stem in pool.map(one, jobs):
            stems.setdefault((m, d), []).append(stem)
    rows = []
    for m, d in POINTS.items():
        dref = reference_coupling(m)
        ref = load(stems[(m, dref)])
        direct = load(stems[(m, d)])
        w = reweight(ref, DipoleModel(m4=m, d_mu=dref), DipoleModel(m4=m, d_mu=d)) * c.POT_PHOTON_SEARCH
        row = dict(m=m, d=d, d_ref=dref, direct=direct.rate(), direct_error=direct.rate_error(),
                   reweighted=float(w.sum()), reweighted_error=float(np.sqrt((w**2).sum())),
                   n_direct=len(direct), n_ref=len(ref)
                   )
        row["ratio"] = row["reweighted"] / row["direct"]
        row["pull"] = float((row["reweighted"] - row["direct"]) / np.hypot(row["direct_error"], row["reweighted_error"]))
        rows.append(row)
        print(row, flush=True)
    json.dump(rows, open(os.path.join(REPO, "data/sim/v3/reweight_validation_high_mass.json"), "w"), indent=2)

if __name__ == "__main__":
    main()
