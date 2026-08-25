"""Check bnb_dipole's analytic HNL decay width against DarkNews.

The two must agree exactly; a factor of two here rescales every decay length
and silently biases the dirt and dump contributions.  Run after upgrading
DarkNews or SIREN.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np

from bnb_dipole.compat import patch_darknews_interpolation
patch_darknews_interpolation()
import siren
from bnb_dipole.geometry import BNBGeometry
from bnb_dipole.model import DipoleModel, decay_width, reference_coupling
from bnb_dipole.simulate import make_controller

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(REPO, "data", "sim")


def main():
    det, mat = BNBGeometry().write(os.path.join(OUT, "geometry"))
    ok = True
    # One mass per process: DarkNews caches its model globally and refuses to
    # be reconfigured within a single interpreter.
    m4 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.08
    model = DipoleModel(m4, reference_coupling(m4))
    ctrl = make_controller(1, det, mat, 0)
    ctrl.InputDarkNewsModel(
        siren.dataclasses.Particle.ParticleType.NuMu,
        os.path.join(OUT, "darknews_tables", model.tag),
        **model.darknews_kwargs(),
    )
    ours, theirs = decay_width(model), ctrl.DN_min_decay_width
    ratio = ours / theirs
    ok = abs(ratio - 1.0) < 1e-6
    print(f"m_N = {m4} GeV, d_mu = {model.d_mu:.4g} GeV^-1")
    print(f"  bnb_dipole.decay_width  {ours:.8e} GeV")
    print(f"  DarkNews                {theirs:.8e} GeV")
    print(f"  ratio                   {ratio:.8f}   {'OK' if ok else 'MISMATCH'}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
