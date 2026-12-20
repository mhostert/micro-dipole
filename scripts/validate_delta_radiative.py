"""Closure test of the selection normalization with NC Delta radiative photons.

MicroBooNE predicts 124.1 NC Delta -> N gamma events in the active TPC for
6.80e20 POT (arXiv:2110.00409, Table I), and 19 +- 21 of them selected by the
inclusive single-photon search for 6.34e20 POT (arXiv:2502.06064v3, Table II).
The ratio fixes what "efficiency" means in the release: its denominator, the
fiducial volume, and the exposure.

We push a toy sample of Delta radiative photons through the same chain as the
HNL signal: conversion inside the fiducial volume, then a selection efficiency.
Three efficiencies are compared:

* the NC Delta efficiency of Supplemental Fig. 4 of arXiv:2502.06064, read off
  the figure in its three energy bins,
* the published 2D efficiency of the inclusive 1gammaXp sample,
* the published 2D efficiency of the 1gamma0p sample, which the HNL analysis
  uses.

The toy
-------
A free nucleon at rest, the Delta mass from a Breit-Wigner, ``Q^2`` from a
dipole of mass 1 GeV to the fourth power, the cross section rising from
threshold as phase space, and an isotropic decay.  No Fermi motion and no
final-state interactions.  It sets the photon spectrum only, since the
normalization is MicroBooNE's.  The mean efficiency depends on the spectrum at
the 10% level, which bounds what this test can resolve.
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from bnb_dipole import constants as c
from bnb_dipole import hepdata
from bnb_dipole.events import conversion_probability
from bnb_dipole.flux import load_bnb_flux
from bnb_dipole.geometry import FIDUCIAL_INSET, fiducial_half_widths, fiducial_path
from bnb_dipole.response import PHOTON_THRESHOLD_MEV

N_ACTIVE_680 = 124.1
"""NC Delta -> N gamma events in the active TPC for 6.80e20 POT, 2110.00409."""

SELECTED = (19.0, 21.0)
"""Selected NC Delta 1gamma events and uncertainty, 2502.06064v3 Table II."""

DELTA_EFFICIENCY = ((300.0, 0.21), (600.0, 0.225), (np.inf, 0.165))
"""NC Delta 1gamma efficiency by true shower energy [MeV], read off
Supplemental Fig. 4 of 2502.06064 to about 0.01."""

M_N, M_DELTA, W_DELTA = 0.939, 1.232, 0.117


def toy_photons(n: int, rng) -> tuple[np.ndarray, np.ndarray]:
    """Photon energy [MeV] and direction cosines for NC Delta radiative decay."""

    flux = load_bnb_flux("FHC")
    energy, phi = flux.centers, flux.columns["numu"] * np.diff(flux.edges)
    threshold = (M_DELTA**2 - M_N**2) / (2 * M_N)
    sigma = np.where(energy > threshold,
                     (1 - (threshold / np.maximum(energy, 1e-9)) ** 2) ** 2, 0.0)
    prob = phi * sigma
    e_nu = rng.choice(energy, size=4 * n, p=prob / prob.sum())

    w = M_DELTA + 0.5 * W_DELTA * np.tan(np.pi * (rng.random(4 * n) - 0.5))
    # Q^2 from (1 + Q^2/M_A^2)^-4 on [0, 3] GeV^2 by inversion
    u = rng.random(4 * n)
    q2 = (1 - u * (1 - 4.0**-3)) ** (-1 / 3) - 1

    nu = (w**2 - M_N**2 + q2) / (2 * M_N)
    e_out = e_nu - nu
    with np.errstate(invalid="ignore", divide="ignore"):
        cos_out = 1 - q2 / (2 * e_nu * e_out)
    ok = (w > M_N + 0.05) & (w < 1.6) & (e_out > 0) & (np.abs(cos_out) <= 1)
    e_nu, w, q2, nu, e_out, cos_out = (a[ok][:n] for a in (e_nu, w, q2, nu, e_out, cos_out))
    n = len(e_nu)

    # the Delta moves along q = k - k'
    q = np.sqrt(nu**2 + q2)
    cos_q = (e_nu - e_out * cos_out) / q
    sin_q = np.sqrt(np.clip(1 - cos_q**2, 0, 1))
    phi_q = 2 * np.pi * rng.random(n)
    axis = np.column_stack((sin_q * np.cos(phi_q), sin_q * np.sin(phi_q), cos_q))

    # isotropic decay in the Delta frame, boosted along the axis
    e_star = (w**2 - M_N**2) / (2 * w)
    cos_star = 2 * rng.random(n) - 1
    phi_star = 2 * np.pi * rng.random(n)
    gamma, beta_gamma = (nu + M_N) / w, q / w
    p_par = gamma * e_star * cos_star + beta_gamma * e_star
    p_perp = e_star * np.sqrt(1 - cos_star**2)
    e_gamma = gamma * e_star + beta_gamma * e_star * cos_star

    # two unit vectors orthogonal to the axis
    helper = np.where(np.abs(axis[:, [2]]) < 0.9, [[0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0]])
    e1 = np.cross(axis, helper)
    e1 /= np.linalg.norm(e1, axis=1, keepdims=True)
    e2 = np.cross(axis, e1)
    momentum = (p_par[:, None] * axis
                + p_perp[:, None] * (np.cos(phi_star)[:, None] * e1
                                     + np.sin(phi_star)[:, None] * e2))
    direction = momentum / np.linalg.norm(momentum, axis=1, keepdims=True)
    return 1e3 * e_gamma, direction


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events", type=int, default=400000)
    parser.add_argument("--seed", type=int, default=1)
    args = parser.parse_args()
    rng = np.random.default_rng(args.seed)

    energy, direction = toy_photons(args.events, rng)
    n = len(energy)
    costheta = direction[:, 2]

    # vertices uniform in the active TPC; the photon converts in the fiducial volume
    half = fiducial_half_widths(0.0)
    vertex = (2 * rng.random((n, 3)) - 1) * half
    entry, chord = fiducial_path(vertex, direction, inset=FIDUCIAL_INSET)
    conversion = conversion_probability(100.0 * c.DENSITY_LAR * entry, chord,
                                        1e-3 * energy)
    conversion = np.where(energy >= PHOTON_THRESHOLD_MEV, conversion, 0.0)

    n_active = N_ACTIVE_680 * c.POT_PHOTON_SEARCH / 6.80e20
    n_signal = n_active * conversion.mean()

    eff_0p = hepdata.load_efficiency("1_gamma_0p_2D_Efficiency")
    eff_xp = hepdata.load_efficiency("1_gamma_Xp_2D_Efficiency")
    from bnb_dipole.response import MicroBooNEResponse

    class Photons:
        photon_energy_mev = energy
        photon_costheta = costheta

    by_category = np.select([energy < upper for upper, _ in DELTA_EFFICIENCY],
                            [value for _, value in DELTA_EFFICIENCY])
    rows = (
        ("NC Delta, Suppl. Fig. 4", by_category),
        ("inclusive 1gXp 2D map", eff_xp.evaluate(energy, costheta, fill="edge")),
        ("1g0p 2D map, extrapolated",
         MicroBooNEResponse(efficiency=eff_0p).selection_efficiency(Photons)),
    )

    print(f"toy NC Delta radiative photons: {n} events")
    print(f"  <E_gamma> = {np.average(energy):.0f} MeV, "
          f"median {np.median(energy):.0f} MeV, <cos theta> = {costheta.mean():.2f}")
    print(f"  in the active TPC for {c.POT_PHOTON_SEARCH:.3g} POT: {n_active:.1f}")
    print(f"  photon converts in the fiducial volume: {conversion.mean():.3f}"
          f"  ->  {n_signal:.1f} signal events")
    print(f"\npublished selected NC Delta 1gamma: {SELECTED[0]:.0f} +- {SELECTED[1]:.0f}"
          f"  (implied efficiency {SELECTED[0] / n_signal:.3f})\n")
    print(f"{'efficiency':<28}{'mean':>8}{'selected':>10}{'ratio to 19':>13}")
    for name, eff in rows:
        mean = float(np.sum(eff * conversion) / np.sum(conversion))
        print(f"{name:<28}{mean:>8.3f}{n_signal * mean:>10.1f}"
              f"{n_signal * mean / SELECTED[0]:>13.2f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
