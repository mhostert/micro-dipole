"""Check bnb_dipole's analytic HNL decay width against DarkNews.

The two must agree exactly.  A factor of two here rescales every decay length
and biases the dirt and dump contributions.  Run after upgrading DarkNews or
SIREN: DarkNews 1.0 doubled the width relative to earlier releases.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from siren.DNModelContainer import ModelContainer

from bnb_dipole.model import (DipoleModel, Dipole32Model, decay_width,
                              reference_coupling)


def main():
    # One model per process: DarkNews caches its model globally.
    m4 = float(sys.argv[1]) if len(sys.argv) > 1 else 0.08
    delta = float(sys.argv[2]) if len(sys.argv) > 2 else None
    hnl_type = sys.argv[3] if len(sys.argv) > 3 else "dirac"
    d = reference_coupling(m4)
    if delta is None:
        model = DipoleModel(m4, d, hnl_type=hnl_type)
    else:
        model = Dipole32Model(m4=m4, delta=delta, d_mu5=d, d_45=d,
                              hnl_type=hnl_type)
    container = ModelContainer(None, nuclear_targets=["Ar40"],
                               **model.darknews_kwargs())
    ours = model.total_width()
    ok = True
    print(model.describe())
    for key, case in container.dec_cases.items():
        theirs = float(case.total_width())
        ratio = ours / theirs
        good = abs(ratio - 1.0) < 1e-9
        ok &= good
        print(f"  h = {key[2]:+d}: bnb_dipole {ours:.8e} GeV, DarkNews "
              f"{theirs:.8e} GeV, ratio {ratio:.8f}  {'OK' if good else 'MISMATCH'}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
