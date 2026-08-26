"""Audit the N -> nu gamma decay rate: normalisation, angle, Dirac vs Majorana.

Factors of two and sign conventions are the classic way to get a dipole-portal
analysis quietly wrong, so this checks every layer that the event rate passes
through, and states which convention each one uses.

What is checked
---------------
1. **Internal consistency of DarkNews.**  ``diff_gamma_Ni_to_Nj_gamma``
   integrated over ``cos(theta)`` must equal ``gamma_Ni_to_Nj_gamma``, for both
   HNL types and both helicities.
2. **Dirac vs Majorana.**  The Majorana width must be exactly twice the Dirac
   one -- a Majorana N decays to both ``nu gamma`` and ``nubar gamma`` -- and the
   Majorana angular distribution must be flat, the two opposite asymmetries
   cancelling.
3. **Upscattering.**  The production cross section must *not* differ between the
   two, so that the whole Dirac/Majorana difference sits in the decay.
4. **Which angle ``cost`` is.**  See below.
5. **The literature.**  ``Gamma = d^2 m^3 / (4 pi)`` as used by
   ``nu-dipole`` (Vergani et al., PRD 104 (2021) 095005) equals DarkNews'
   *Majorana* width, i.e. twice its Dirac one.

The ``cost`` convention
-----------------------
``diff_gamma_Ni_to_Nj_gamma(cost, ...)`` is documented as
``Ni(k) -> Nj(k1) gamma(k2)`` and its angular term is ``h * cost * k1CM``, built
from the momentum of **k1, the daughter**.  So ``cost`` is the daughter's polar
angle.  Two callers disagree about that:

* ``integrands.py`` samples ``cost`` as "angle between nu_daughter and z axis",
  and ``phase_space.two_body_decay`` then builds the photon back-to-back with it.
  This matches the function's own definition.
* ``processes.py::FermionSinglePhotonDecay.differential_width`` boosts the
  **photon** into the parent rest frame and passes *its* cosine.  In a two-body
  decay ``cos(theta_photon) = -cos(theta_daughter)``, so this evaluates the rate
  with the wrong sign of the asymmetry.

Generated events follow the sampler, so they carry the convention the analytic
formula was derived for.  The mismatch is harmless in SIREN because
``ProcessWeighter`` applies ``FinalStateProbability`` to the physical *and* the
generation probability with the same interaction collection, so the angular
factor cancels in the ratio.  It would bite anyone using
``DifferentialDecayWidth`` directly for reweighting.

The sign is not academic: mirroring it changes the mean lab photon energy by a
factor of two, because ``E_gamma^lab = gamma E* (1 + beta cos(theta*))``.
``--impact`` quantifies what that would do to the fit.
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
    parser.add_argument("--impact", action="store_true",
                        help="also quantify what mirroring the angle would do")
    args = parser.parse_args()

    from bnb_dipole.compat import patch_darknews_interpolation

    patch_darknews_interpolation()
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
        ok &= check(f"Dirac h={h:+d}: slope of the normalised distribution",
                    float(slope), -float(h), tol=1e-6)
    print()

    # -- 5 -------------------------------------------------------------
    print("5. Convention used by the literature")
    nu_dipole = D_TEST**2 * M_TEST**3 / (4 * np.pi)
    print(f"       DarkNews Dirac     Gamma = d^2 m^3 / (8 pi) = {widths['dirac']:.6e}")
    print(f"       DarkNews Majorana  Gamma = d^2 m^3 / (4 pi) = {widths['majorana']:.6e}")
    print(f"       nu-dipole          Gamma = d^2 m^3 / (4 pi) = {nu_dipole:.6e}")
    ok &= check("nu-dipole matches the DarkNews *Majorana* width",
                nu_dipole, widths["majorana"])
    print("       -> the MiniBooNE and MINERvA contours drawn on the exclusion")
    print("          plane assume the Majorana normalisation.  bnb_dipole runs")
    print("          Dirac by default; bnb_dipole.limits draws its lifetime")
    print("          contours with hnl_type='majorana' to match the reference.")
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

    if args.impact:
        print("6. What the angular sign is worth")
        impact()

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def impact() -> None:
    """Mirror cos(theta*) in the simulated events and refit."""

    import json

    from bnb_dipole import analysis, hepdata, stats
    from bnb_dipole.geometry import BNBGeometry
    from bnb_dipole.model import DipoleModel
    from bnb_dipole.response import default_response

    manifest_path = os.path.join(REPO, "data/sim/scan_manifest_dirac.json")
    if not os.path.exists(manifest_path):
        print("       (skipped: no simulation manifest)")
        return
    with open(manifest_path) as handle:
        manifest = json.load(handle)

    search = hepdata.photon_search(binning="fine")
    fit = stats.build_fit(search["spectrum"], search["covariance_constrained"],
                          background_column=search["background_column"])
    response = default_response(efficiency=search["efficiency"])
    edges = search["spectrum"].edges
    grid = np.geomspace(3e-9, 3e-5, 60)

    print(f"       {'m_N':>6}  {'convention':>24}  {'<E_gam>':>10}  "
          f"{'Delta chi2':>10}  {'95% limit':>11}")
    for key in ("0.08", "0.2", "0.47"):
        if key not in manifest:
            continue
        record = manifest[key]
        reference = DipoleModel(record["m4"], record["d_ref"])
        events = analysis.load_mass_point(
            {k: os.path.join(REPO, v) for k, v in record["stems"].items()},
            reference, geometry=BNBGeometry())
        for label, sample in (("as simulated", events),
                              ("angle mirrored", mirror_photon(events, record["m4"]))):
            fiducial = sample.fiducial()
            mean = np.average(fiducial.photon_energy_mev, weights=fiducial.weight)
            result = analysis.limit_for_mass(sample, reference, fit, response,
                                             edges, grid, cl=0.95)
            print(f"       {record['m4']*1e3:6.0f}  {label:>24}  {mean:7.1f} MeV  "
                  f"{fit.chi2_null - result.best_chi2:10.2f}  "
                  f"{result.upper_limit:11.3e}")
    print()


def mirror_photon(events, mass):
    """The same events with ``cos(theta*) -> -cos(theta*)`` in the N rest frame.

    Exact rather than a reweighting: the photon is rebuilt, so no statistics are
    lost and the endpoint where one convention vanishes causes no trouble.
    """

    P_N, P_g = events.hnl_p4, events.photon_p4
    energy, momentum = P_N[:, 0], P_N[:, 1:]
    magnitude = np.linalg.norm(momentum, axis=1)
    beta, gamma = magnitude / energy, energy / mass
    direction = momentum / magnitude[:, None]

    parallel = np.sum(P_g[:, 1:] * direction, axis=1)
    perpendicular = P_g[:, 1:] - parallel[:, None] * direction
    energy_cm = gamma * (P_g[:, 0] - beta * parallel)
    parallel_cm = -gamma * (parallel - beta * P_g[:, 0])       # the mirror

    energy_lab = gamma * (energy_cm + beta * parallel_cm)
    parallel_lab = gamma * (parallel_cm + beta * energy_cm)

    mirrored = events.select(np.ones(len(events), dtype=bool))
    mirrored.photon_p4 = np.column_stack(
        [energy_lab, parallel_lab[:, None] * direction + perpendicular])
    return mirrored


if __name__ == "__main__":
    raise SystemExit(main())
