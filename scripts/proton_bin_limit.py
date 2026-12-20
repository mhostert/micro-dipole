"""Counting limit from the one-proton bin of the proton multiplicity.

MicroBooNE publishes no 1gammaNp spectrum with a constrained covariance.  The
proton multiplicity of the inclusive sample (Fig. 3 of arXiv:2502.06064) is
public with its unconstrained systematic error.  We test its one-proton bin as
a single count: 161 events against 186.4 +- 45.7 (syst).  The signal is the
upscattering on a proton in the active argon with a recoil above 35 MeV,
passed through the inclusive 1gammaXp efficiency.  The limit is one-sided,
with the signal bounded at zero.

    python scripts/proton_bin_limit.py
"""
import json
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(REPO)
sys.path.insert(0, REPO)
from bnb_dipole import analysis, hepdata
from bnb_dipole.model import DipoleModel
from bnb_dipole.response import default_response
from bnb_dipole.reweight import reweight

man = json.load(open("data/sim/v3/scan_manifest_dirac.json"))
lim = json.load(open("data/limits.json"))["binnings"]
search = hepdata.inclusive_search()
resp = default_response(efficiency=search["efficiency"], energy_resolution=0.15)
edges = np.array([0.0, 3.0]) if search["spectrum"].edges.max() < 100 else np.array([0.0, 3000.0])
data, pred, syst = 161.0, 186.369, 45.6756
stat2 = 3.0 / (1.0 / data + 2.0 / pred)          # combined Neyman-Pearson
sig = np.hypot(syst, np.sqrt(stat2))
gap = pred - data
s95 = np.sqrt(gap**2 + 2.71 * sig**2) - gap
s95_exp = np.sqrt(2.71) * sig
print(f"1p bin: data {data:.0f}, prediction {pred:.1f} +- {syst:.1f} (syst), sigma {sig:.1f}; s95 = {s95:.1f} observed, {s95_exp:.1f} expected")
dgrid = np.geomspace(1e-7, 1e-4, 121)
out = {"data": data, "prediction": pred, "systematic": syst, "sigma": float(sig), "s95": float(s95), "s95_expected": float(s95_exp), "masses": [], "limit_95": [], "n_at_0p_limit": []}
print("m[MeV]  d95(1p count)  d95(1g0p 7 bins)  ratio   N_1p at the 0p limit   proton share of selected Xp there")
for key, m, d0 in zip(man, lim["coarse"]["masses"], lim["coarse"]["limit_95"]):
    e = man[key]
    ref = DipoleModel(m4=e["m4"], d_mu=e["d_ref"])
    ev = analysis.load_mass_point(e["stems"], ref)
    vis = ev.visible_proton
    def n(d, mask):
        w = reweight(ev, ref, DipoleModel(m4=e["m4"], d_mu=d), warn=False) * mask
        return float(resp.energy_spectrum(ev, edges, weights=w, inclusive=True).sum())
    N = np.array([n(d, vis) for d in dgrid])
    above = np.nonzero(N > s95)[0]
    if len(above) and above[0] > 0:
        i = above[0]
        d95 = np.exp(np.interp(np.log(s95), np.log(N[i-1:i+1]), np.log(dgrid[i-1:i+1])))
    else:
        d95 = np.inf
    n1 = n(d0, vis)
    nall = n(d0, np.ones(len(vis)))
    out["masses"].append(m)
    out["limit_95"].append(None if not np.isfinite(d95) else float(d95))
    out["n_at_0p_limit"].append(n1)
    print(f"{1e3*m:6.0f}  {d95:10.2e}  {d0:10.2e}  {d95/d0:6.2f}  {n1:8.2f}  {n1/nall:6.3f}   max N_1p {N.max():.1f}", flush=True)
json.dump(out, open("data/limits_one_proton.json", "w"), indent=1)
print("wrote data/limits_one_proton.json")
