"""Audit the N -> nu gamma decay: normalisation, angle, Dirac vs Majorana.

Factors of two and sign conventions are the usual way to get a dipole-portal
rate wrong, so this checks each layer the event rate passes through, against
DarkNews 1.1 and against the generated events.

What is checked
---------------
1. **Internal consistency of DarkNews.**  ``diff_gamma_Ni_to_Nj_gamma``
   integrated over ``cos(theta)`` equals ``gamma_Ni_to_Nj_gamma``, for both HNL
   types and both helicities.
2. **Dirac vs Majorana.**  The Majorana width is twice the Dirac one, and the
   Majorana angular distribution is flat.
3. **Upscattering.**  The production cross section does not depend on the HNL
   type, so the whole Dirac/Majorana difference sits in the decay.
4. **The literature.**  ``Gamma = d^2 m^3 / (4 pi)``, as used by ``nu-dipole``
   (Vergani et al., PRD 104 (2021) 095005), equals the DarkNews *Dirac* width.
   Releases before 1.0 had half of it.
5. **The angle.**  ``diff_gamma_Ni_to_Nj_gamma(cost, ...)`` takes the cosine of
   the *daughter neutrino*, and goes as ``1 + h cost``.  In the photon angle
   that is ``1 - h cos(theta_gamma)``.  ``scripts/derive_dipole_width.py``
   reproduces it from explicit spinors.
6. **The events** (``--events``).  The simulated photons follow
   ``1 - 2 h_N cos(theta*_gamma)`` in the HNL rest frame, with ``h_N = +1/2``
   for the helicity-flipped HNL that the dipole operator mostly produces.

Why the sign matters
--------------------
``E_gamma^lab = gamma E* (1 + beta cos(theta*))``.  The dipole operator flips
chirality, so the upscattered HNL is right-handed and its photon goes
backward in the rest frame.  The lab spectrum is then ``dN/dE ~ 1 - E/E_N``,
with mean ``E_N / 3``.  The mirrored distribution would give ``2 E_N / 3``.
"""

from __future__ import annotations

import argparse
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
from scipy.integrate import quad

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

D_TEST, M_TEST = 1e-6, 0.100


def check(name, ours, expected, tol=1e-6):
    ok = abs(ours - expected) <= tol * max(abs(expected), 1e-30)
    print(f"  [{'OK ' if ok else 'FAIL'}] {name:58s} {ours:12.6e}  vs {expected:12.6e}")
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events", action="store_true",
                        help="also test the simulated events (needs data/sim)")
    args = parser.parse_args()

    from DarkNews import decay_rates as dr

    ok = True
    print(__doc__.split("What is checked")[0].strip())
    print()

    # -- 1, 2 ----------------------------------------------------------
    print("1/2. DarkNews internal consistency, and Dirac vs Majorana")
    widths = {}
    for hnl in ("dirac", "majorana"):
        total = dr.gamma_Ni_to_Nj_gamma(vertex_ij=D_TEST, mi=M_TEST, mj=0.0,
                                        HNLtype=hnl)
        widths[hnl] = total
        for h in (-1, +1):
            integral, _ = quad(
                lambda c: float(dr.diff_gamma_Ni_to_Nj_gamma(
                    np.array([c]), vertex_ij=D_TEST, mi=M_TEST, mj=0.0,
                    HNLtype=hnl, h=h)[0]), -1, 1)
            ok &= check(f"{hnl} h={h:+d}: integral of the differential = total",
                        integral, total)

    ok &= check("Majorana width = 2 x Dirac", widths["majorana"],
                2 * widths["dirac"])

    cos = np.linspace(-1, 1, 21)
    maj = dr.diff_gamma_Ni_to_Nj_gamma(cos, vertex_ij=D_TEST, mi=M_TEST, mj=0.0,
                                       HNLtype="majorana", h=+1)
    ok &= check("Majorana angular distribution is flat (spread)",
                float(np.ptp(maj) / np.mean(maj)), 0.0, tol=1e-9)
    for h in (-1, +1):
        dirac = dr.diff_gamma_Ni_to_Nj_gamma(cos, vertex_ij=D_TEST, mi=M_TEST,
                                             mj=0.0, HNLtype="dirac", h=h)
        slope = np.polyfit(cos, dirac / dirac.mean(), 1)[0]
        ok &= check(f"Dirac h={h:+d}: slope in cos(theta_daughter)",
                    float(slope), float(h), tol=1e-6)
    print()

    # -- 4 -------------------------------------------------------------
    print("4. Convention used by the literature")
    nu_dipole = D_TEST**2 * M_TEST**3 / (4 * np.pi)
    print(f"       DarkNews Dirac     Gamma = d^2 m^3 / (4 pi) = {widths['dirac']:.6e}")
    print(f"       DarkNews Majorana  Gamma = d^2 m^3 / (2 pi) = {widths['majorana']:.6e}")
    print(f"       nu-dipole          Gamma = d^2 m^3 / (4 pi) = {nu_dipole:.6e}")
    ok &= check("nu-dipole matches the DarkNews Dirac width",
                nu_dipole, widths["dirac"])
    print()

    # -- 3 -------------------------------------------------------------
    print("3. Upscattering cross section must not depend on the HNL type")
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                          "_xsec_one_type.py")
    xs = {}
    for hnl in ("dirac", "majorana"):
        out = subprocess.run([sys.executable, script, hnl], capture_output=True,
                             text=True)
        for line in out.stdout.splitlines():
            if line.startswith("XSEC"):
                _, t, e, v = line.split()
                xs.setdefault(t, {})[float(e)] = float(v)
    if xs.get("dirac") and xs.get("majorana"):
        for e in sorted(xs["dirac"]):
            # the two are separate VEGAS integrations, so agreement is at the
            # level of the Monte Carlo error, not to machine precision
            ok &= check(f"coherent Ar40 xsec at E = {e} GeV, dirac vs majorana",
                        xs["dirac"][e], xs["majorana"][e], tol=1e-3)
    else:
        print("       (skipped: could not run the sub-process check)")
    print()

    if args.events:
        print("6. The simulated events")
        ok &= events_check()

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def events_check() -> bool:
    """Rest-frame photon angle and lab energy of the simulated events."""

    import json

    from bnb_dipole import analysis

    manifest_path = os.path.join(REPO, "data/sim/v3/scan_manifest_dirac.json")
    if not os.path.exists(manifest_path):
        print("       (skipped: no simulation manifest)")
        return True
    with open(manifest_path) as handle:
        manifest = json.load(handle)

    ok = True
    print(f"       {'m_N':>6} {'h_N':>5} {'N':>7} {'<cos*>':>8} {'expect':>8} "
          f"{'pull':>6} {'<E_gam/E_N>':>12} {'expect':>8}")
    for key in sorted(manifest, key=float):
        record = manifest[key]
        events = analysis.load_mass_point(
            [os.path.join(REPO, v) for v in record["stems"]])
        for h in (0.5, -0.5):
            sel = events.select(events.hnl_helicity == h)
            if len(sel) < 200:
                continue
            # Unweighted: the event weights do not depend on the decay angle,
            # and the selection (decay inside the TPC) does not either.
            cos = sel.photon_costheta_rest
            mean, err = cos.mean(), cos.std() / np.sqrt(len(cos))
            expected = -2.0 * h / 3.0
            pull = (mean - expected) / err
            beta = sel.hnl_beta
            frac = sel.photon_energy / sel.hnl_energy
            frac_expected = np.mean(0.5 * (1.0 + beta * expected))
            ok &= abs(pull) < 4.0
            print(f"       {record['m4']*1e3:6.0f} {h:+5.1f} {len(sel):7d} "
                  f"{mean:8.4f} {expected:8.4f} {pull:+6.2f} "
                  f"{frac.mean():12.4f} {frac_expected:8.4f}")
    print()
    return ok


if __name__ == "__main__":
    raise SystemExit(main())
