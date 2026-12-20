"""Validate the two-state shortcut against a direct DarkNews and SIREN run.

``bnb_dipole.two_state`` builds ``nu_mu A -> N5 A, N5 -> N4 gamma`` from a
single-HNL run at ``m_N = m5`` by scaling the photon four-momentum by
``f = 1 - m4^2/m5^2``.  Here a direct two-state run with the same seed, cone,
and number of attempts is compared with one single-HNL run of the grid.  The
decay coupling is chosen so that both have the same width, and the events are
then paired one to one.

    python scripts/validate_two_state.py
"""
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import numpy as np

M5, DELTA = 0.47, 0.2
REFERENCE = os.path.join(REPO, "data", "sim", "v3",
                         "m0.47_d6.908e-09_dirac_c20mrad_n200000_s2")
OUT = os.path.join(REPO, "data", "sim", "v3", "validation")


def main() -> int:
    from bnb_dipole import two_state
    from bnb_dipole.events import load
    from bnb_dipole.model import Dipole32Model
    from bnb_dipole.simulate import SimulationConfig, run

    meta = json.loads(str(np.load(REFERENCE + ".npz")["meta"]))
    d = float(meta["model"]["d_mu"])
    fraction = float(two_state.photon_fraction(DELTA))
    model = Dipole32Model(m4=M5 / (1 + DELTA), delta=DELTA, d_mu5=d,
                          d_45=d / fraction**1.5)
    config = SimulationConfig(model=model, n_attempts=meta["n_attempts"],
                              seed=meta["seed"], cone_angle=meta["cone_angle"])
    stem = run(config, outdir=OUT, verbose=False)

    one, two = load(REFERENCE), load(stem)
    print(f"events: {len(one)} single-HNL, {len(two)} two-state")
    if len(one) != len(two):
        print("the runs are not paired")
        return 1
    scaled = two_state.scaled_photon(one, fraction)
    rows = {
        "upscattering vertex [m]": np.abs(one.up_vertex - two.up_vertex).max(),
        "N5 four-momentum [GeV]": np.abs(one.hnl_p4 - two.hnl_p4).max(),
        "decay vertex [m]": np.abs(one.decay_vertex - two.decay_vertex).max(),
        "SIREN weight, relative": np.abs(two.weight_siren / one.weight_siren - 1).max(),
        "photon four-momentum against f times single-HNL, relative to E":
            (np.abs(two.photon_p4 - scaled.photon_p4).max(axis=1) / two.photon_p4[:, 0]).max(),
        "optical depth of the chord, relative":
            np.nanmax(np.abs(two.tau_chord / one.tau_chord - 1)),
    }
    for name, value in rows.items():
        print(f"max difference, {name}: {value:.3g}")
    print(f"rate: single-HNL {one.rate():.6g}, two-state {two.rate():.6g}, "
          f"ratio {two.rate() / one.rate():.4f} (the conversion length depends on the photon energy)")
    ok = (rows["photon four-momentum against f times single-HNL, relative to E"] < 1e-6
          and rows["SIREN weight, relative"] < 1e-6)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
