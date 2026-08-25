"""Validate coupling reweighting against direct SIREN runs at m_N = 80 MeV."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
from bnb_dipole.model import DipoleModel
from bnb_dipole.simulate import SimulationConfig, run
from bnb_dipole.events import load
from bnb_dipole.reweight import rate, reweight
from bnb_dipole import constants as c

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "sim")
M4 = 0.08
D_REF = 1.7e-7
D_TEST = [1.7e-7, 3.4e-7, 8.5e-7, 1.7e-6]
N = 4000

stems = {}
for d in D_TEST:
    m = DipoleModel(m4=M4, d_mu=d)
    cfg = SimulationConfig(model=m, n_events=N, seed=1)
    stems[d] = run(cfg, outdir=OUT)

ref_model = DipoleModel(m4=M4, d_mu=D_REF)
ref_ev = load(stems[D_REF], model=ref_model)

rows = []
for d in D_TEST:
    tgt = DipoleModel(m4=M4, d_mu=d)
    # Each direct run is loaded with its OWN model, so each gets its own
    # survival correction -- the factor SIREN's weight omits.
    direct_ev = load(stems[d], model=tgt)
    direct = direct_ev.fiducial().rate()
    rw = rate(ref_ev, ref_model, tgt)
    rows.append(dict(d=d, direct=direct, reweighted=rw,
                     ratio=(rw/direct if direct else float("nan")),
                     n_fid_direct=int(direct_ev.in_fiducial.sum()),
                     n_fid_ref=int(ref_ev.in_fiducial.sum())))
    print(f"d={d:.3g}  direct={direct:10.3f}  reweighted={rw:10.3f}  "
          f"ratio={rows[-1]['ratio']:.3f}  (n_fid direct={rows[-1]['n_fid_direct']})", flush=True)

with open(os.path.join(OUT, "reweight_validation.json"), "w") as fh:
    json.dump(rows, fh, indent=2)
print("\nwrote reweight_validation.json")
