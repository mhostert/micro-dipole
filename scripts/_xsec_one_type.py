"""Print the coherent upscattering cross section for one HNL type.

A helper for ``check_decay_kinematics.py``: DarkNews caches its model globally
within a process, so the Dirac and Majorana cases have to be built in separate
interpreters.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from bnb_dipole.compat import patch_darknews_interpolation
patch_darknews_interpolation()
from DarkNews.ModelContainer import ModelContainer

hnl = sys.argv[1]
mc = ModelContainer(m4=0.08, mu_tr_mu4=2e-7, HNLtype=hnl, noHC=True,
                    decay_product="photon", nuclear_targets=["Ar40"],
                    UD4=0, Umu4=0, epsilon=0.0, gD=0.0)
for ups in mc.ups_cases.values():
    if ups.scattering_regime == "coherent":
        for E in (0.5, 1.0, 2.0):
            print(f"XSEC {hnl} {E} {ups.total_xsec(E):.8e}")
