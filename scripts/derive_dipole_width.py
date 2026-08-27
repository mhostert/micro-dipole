r"""Derive dGamma/dcos(theta) for N -> nu gamma from explicit spinors.

Motivation
----------
The dipole portal is a minefield of factors of two and sign conventions, and
``scripts/check_decay_kinematics.py`` turned up a disagreement inside DarkNews
about which particle's angle its differential rate is a function of.  Settling
that needs an independent calculation rather than an appeal to either caller, so
this builds the amplitude out of explicit gamma matrices and spinors and
evaluates it numerically.  Nothing is taken from DarkNews except, at the very
end, the numbers to compare against.

The Lagrangian
--------------
The transition magnetic moment couples a light neutrino to a heavy neutral
lepton through the field strength.  Written with a definite chirality,

.. math::  \mathcal{L} = d\,\bar\nu\,\sigma^{\mu\nu} P_R N\, F_{\mu\nu}
           + \mathrm{h.c.},
           \qquad \sigma^{\mu\nu} = \tfrac{i}{2}[\gamma^\mu, \gamma^\nu].

Two features of this operator drive everything below.

* ``sigma^{mu nu}`` connects opposite chiralities, so the operator is
  chirality-flipping: the ``P_R`` picks out ``N_R`` and, because
  ``ubar_nu sigma P_R = (P_L u_nu)^dagger gamma^0 sigma``, the outgoing neutrino
  is **left-handed**.  The decay therefore knows about the spin of the parent,
  and the photon angular distribution is *not* isotropic.
* ``d`` has mass dimension -1.  DarkNews stores ``t_aj = mu_tr/2``, and what the
  literature calls ``d_mu`` is that same ``t_aj``, so ``mu_tr = 2 d``.

For an outgoing photon ``A_mu -> eps*_mu e^{iqx}``, so
``F_{mu nu} -> i(q_mu eps*_nu - q_nu eps*_mu)``, and antisymmetry of
``sigma^{mu nu}`` collapses the two terms into one:

.. math::  \mathcal{M} = 2 i d\; \bar u_\nu\, \sigma^{\mu\nu} q_\mu
           \epsilon^*_\nu\, P_R\, u_N .

**Dirac vs Majorana.**  For a Dirac ``N`` only the first term contributes to
``N -> nu gamma``; the conjugate term drives the separate process
``Nbar -> nubar gamma``.  For a Majorana ``N`` the field is self-conjugate, so
*both* terms drive the decay of the same particle, into ``nu gamma`` and
``nubar gamma``.  Those two final states carry opposite chirality projections
and therefore opposite angular asymmetries, so the Majorana rate is twice the
Dirac one and flat in ``cos(theta)``.  That is computed here, not assumed: the
``P_L`` operator is evaluated separately and added.

Conventions
-----------
Weyl (chiral) basis, mostly-plus-free metric ``(+,-,-,-)``.  The parent is taken
at rest with its spin along ``+z``, which is the rest-frame image of a parent
that was moving along ``+z`` with helicity ``h = +1``.  Angles are measured from
``+z``; the photon and the daughter are back to back, so
``cos(theta_gamma) = -cos(theta_daughter)`` and reporting both is the whole point.
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

# ---------------------------------------------------------------------------
# Dirac algebra, Weyl basis
# ---------------------------------------------------------------------------
I2 = np.eye(2, dtype=complex)
PAULI = [
    np.array([[0, 1], [1, 0]], dtype=complex),
    np.array([[0, -1j], [1j, 0]], dtype=complex),
    np.array([[1, 0], [0, -1]], dtype=complex),
]


def _block(a, b, c, d):
    return np.block([[a, b], [c, d]])


GAMMA = [
    _block(np.zeros((2, 2)), I2, I2, np.zeros((2, 2))),
    *[
        _block(np.zeros((2, 2)), s, -s, np.zeros((2, 2)))
        for s in PAULI
    ],
]
GAMMA5 = _block(-I2, np.zeros((2, 2)), np.zeros((2, 2)), I2)
P_L = 0.5 * (np.eye(4) - GAMMA5)
P_R = 0.5 * (np.eye(4) + GAMMA5)
METRIC = np.diag([1.0, -1.0, -1.0, -1.0])


def sigma_munu(mu, nu):
    """``sigma^{mu nu} = (i/2)[gamma^mu, gamma^nu]``."""

    return 0.5j * (GAMMA[mu] @ GAMMA[nu] - GAMMA[nu] @ GAMMA[mu])


def slash(p):
    """``p_slash = p_mu gamma^mu``, with ``p`` given contravariant."""

    return sum(METRIC[m, m] * p[m] * GAMMA[m] for m in range(4))


def bar(spinor):
    return spinor.conj() @ GAMMA[0]


# ---------------------------------------------------------------------------
# Spinors
# ---------------------------------------------------------------------------
def helicity_2spinor(theta, phi, sign):
    """Two-component eigenvector of ``sigma . nhat`` with eigenvalue ``sign``."""

    if sign > 0:
        return np.array([np.cos(theta / 2), np.exp(1j * phi) * np.sin(theta / 2)])
    return np.array([-np.exp(-1j * phi) * np.sin(theta / 2), np.cos(theta / 2)])


def u_spinor(p, mass, theta, phi, sign):
    """Positive-energy Dirac spinor in the Weyl basis.

    ``u = (sqrt(p.sigma) xi, sqrt(p.sigmabar) xi)`` with ``xi`` a helicity
    eigenvector along ``(theta, phi)``.  For ``mass = 0`` this reduces to a pure
    chirality, as it must.
    """

    xi = helicity_2spinor(theta, phi, sign)
    energy = p[0]
    momentum = np.sqrt(max(energy**2 - mass**2, 0.0))
    # p.sigma and p.sigmabar are diagonal on a helicity eigenvector:
    #   p.sigma      xi = (E - sign |p|) xi
    #   p.sigmabar   xi = (E + sign |p|) xi
    lower = np.sqrt(max(energy - sign * momentum, 0.0))
    upper = np.sqrt(max(energy + sign * momentum, 0.0))
    return np.concatenate([lower * xi, upper * xi])


def photon_polarisations(theta, phi):
    """Two transverse linear polarisations for a photon along ``(theta, phi)``."""

    e_theta = np.array([np.cos(theta) * np.cos(phi),
                        np.cos(theta) * np.sin(phi), -np.sin(theta)])
    e_phi = np.array([-np.sin(phi), np.cos(phi), 0.0])
    return [np.concatenate([[0.0], e]) for e in (e_theta, e_phi)]


# ---------------------------------------------------------------------------
# The amplitude
# ---------------------------------------------------------------------------
def amplitude(u_daughter, eps, q, u_parent, projector):
    """``M = 2 d ubar_j sigma^{mu nu} q_mu eps*_nu P u_i``, with ``d = 1``."""

    total = 0.0 + 0.0j
    for mu in range(4):
        for nu in range(4):
            coefficient = (METRIC[mu, mu] * q[mu]) * (METRIC[nu, nu] * np.conj(eps[nu]))
            if coefficient == 0:
                continue
            total += coefficient * (bar(u_daughter) @ sigma_munu(mu, nu)
                                    @ projector @ u_parent)
    return 2.0 * total


def differential_width(cos_photon, m_parent, m_daughter, spin_sign=+1,
                       hnl_type="dirac", coupling=1.0):
    """``dGamma/dcos(theta_photon)``, parent at rest with spin along ``+z``.

    Summed over the daughter spin and the photon polarisation; the parent spin
    is fixed, which is the point -- averaging over it would wash out exactly the
    asymmetry being tested.
    """

    theta = np.arccos(np.clip(cos_photon, -1.0, 1.0))
    energy_photon = (m_parent**2 - m_daughter**2) / (2.0 * m_parent)
    energy_daughter = (m_parent**2 + m_daughter**2) / (2.0 * m_parent)
    momentum = energy_photon

    # photon along theta; daughter back to back
    q = np.array([energy_photon,
                  momentum * np.sin(theta), 0.0, momentum * np.cos(theta)])
    theta_daughter, phi_daughter = np.pi - theta, np.pi
    k = np.array([energy_daughter,
                  -momentum * np.sin(theta), 0.0, -momentum * np.cos(theta)])

    parent = u_spinor(np.array([m_parent, 0, 0, 0]), m_parent, 0.0, 0.0, spin_sign)

    projectors = [P_R] if hnl_type == "dirac" else [P_R, P_L]

    total = 0.0
    for projector in projectors:
        for daughter_sign in (+1, -1):
            u_d = u_spinor(k, m_daughter, theta_daughter, phi_daughter,
                           daughter_sign)
            for eps in photon_polarisations(theta, 0.0):
                total += abs(amplitude(u_d, eps, q, parent, projector)) ** 2

    # two-body phase space:  dGamma/dcos = |M|^2 |k| / (16 pi m^2)
    return coupling**2 * total * momentum / (16.0 * np.pi * m_parent**2)


# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------
def check(name, ours, expected, tol=1e-8, absolute=False):
    scale = 1.0 if absolute else max(abs(expected), 1e-30)
    ok = abs(ours - expected) <= tol * scale
    print(f"  [{'OK ' if ok else 'FAIL'}] {name:56s} {ours:14.8e} vs {expected:14.8e}")
    return ok


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", type=float, default=0.1)
    parser.add_argument("--ratio", type=float, default=0.0,
                        help="m_daughter / m_parent")
    args = parser.parse_args()

    ok = True
    m, mj = args.mass, args.ratio * args.mass

    print(__doc__.split("Motivation")[0].strip())
    print()

    # -- sanity of the spinor machinery --------------------------------
    print("0. Spinor conventions")
    p = np.array([1.3, 0.4, -0.2, 0.5])
    mass = np.sqrt(p[0] ** 2 - p[1:] @ p[1:])
    th = np.arccos(p[3] / np.linalg.norm(p[1:]))
    ph = np.arctan2(p[2], p[1])
    completeness = sum(np.outer(u_spinor(p, mass, th, ph, s),
                                bar(u_spinor(p, mass, th, ph, s)))
                       for s in (+1, -1))
    ok &= check("sum_s u ubar = pslash + m  (max deviation)",
                float(np.max(np.abs(completeness - (slash(p) + mass * np.eye(4))))),
                0.0, tol=1e-9, absolute=True)
    u_test = u_spinor(p, mass, th, ph, +1)
    ok &= check("ubar u = 2m", float(np.real(bar(u_test) @ u_test)), 2 * mass,
                tol=1e-9)
    print()

    # -- independent cross-check of |M|^2 via traces --------------------
    print("0b. Spin-summed |M|^2: explicit spinors vs the trace formula")
    ok &= check("max relative deviation over a set of angles",
                trace_crosscheck(m, mj), 0.0, tol=1e-8, absolute=True)
    print("     The trace uses only completeness relations, so agreement means")
    print("     the amplitude and the spinor sums are right independently of")
    print("     how the polarisation vectors were constructed.")
    print()

    # -- the angular distribution --------------------------------------
    print(f"1. dGamma/dcos, m_parent = {m} GeV, m_daughter/m_parent = {args.ratio}")
    cosines = np.linspace(-0.99, 0.99, 9)
    for hnl in ("dirac", "majorana"):
        for spin in (+1, -1):
            values = np.array([differential_width(c, m, mj, spin, hnl)
                               for c in cosines])
            slope = np.polyfit(cosines, values / values.mean(), 1)[0]
            print(f"     {hnl:9s} spin {spin:+d} along +z:  "
                  f"slope in cos(theta_photon) = {slope:+.6f}")
    print()
    print("     A Dirac parent gives a maximally asymmetric photon distribution;")
    print("     a Majorana parent gives a flat one.  Both come out of the sum over")
    print("     projectors, not from any assumption.")
    print()

    # -- totals ---------------------------------------------------------
    print("2. Total width, integrated over cos(theta)")
    from scipy.integrate import quad

    totals = {}
    r = mj / m
    reference = m**3 / (4 * np.pi) * (1 - r**2) ** 3      # d^2 m^3 (1-r^2)^3 / 4 pi
    for hnl in ("dirac", "majorana"):
        totals[hnl], _ = quad(lambda c: differential_width(c, m, mj, +1, hnl),
                              -1, 1)
        print(f"     {hnl:9s}: {totals[hnl]:.8e}"
              f"   = {totals[hnl] / reference:.4f} x d^2 m^3 (1-r^2)^3 / (4 pi)")
    ok &= check("Dirac matches the literature normalisation, d^2 m^3 / (4 pi)",
                totals["dirac"], reference, tol=1e-6)
    ok &= check("Majorana / Dirac", totals["majorana"] / totals["dirac"], 2.0,
                tol=1e-9)
    print()
    print("     For the Lagrangian at the top of this file, the Dirac width is")
    print("     d^2 m^3 (1-r^2)^3 / (4 pi).  That is the value used by nu-dipole")
    print("     and quoted in the dipole-portal literature.  DarkNews' *Dirac*")
    print("     width is half of it, and its *Majorana* width equals it -- so the")
    print("     two differ by which HNL type the literature normalisation is")
    print("     attached to, not by the physics of the ratio, which both get right.")
    print()

    # -- which angle is DarkNews' cost? ---------------------------------
    print("3. Which angle does DarkNews' differential depend on?")
    try:
        from bnb_dipole.compat import patch_darknews_interpolation

        patch_darknews_interpolation()
        from DarkNews import decay_rates as dr
    except Exception as exc:                                  # pragma: no cover
        print(f"     (skipped, DarkNews unavailable: {exc})")
        print("PASS" if ok else "FAIL")
        return 0 if ok else 1

    for spin in (+1, -1):
        ours = np.array([differential_width(c, m, mj, spin, "dirac")
                         for c in cosines])
        theirs_photon = np.array([
            float(dr.diff_gamma_Ni_to_Nj_gamma(np.array([c]), vertex_ij=1.0,
                                               mi=m, mj=mj, HNLtype="dirac",
                                               h=spin)[0]) for c in cosines])
        theirs_daughter = np.array([
            float(dr.diff_gamma_Ni_to_Nj_gamma(np.array([-c]), vertex_ij=1.0,
                                               mi=m, mj=mj, HNLtype="dirac",
                                               h=spin)[0]) for c in cosines])
        # normalise: the question here is which *argument* reproduces the
        # shape, not the overall constant, which section 2 handles separately
        n_ours = ours / ours.mean()
        dev_photon = np.max(np.abs(theirs_photon / theirs_photon.mean() - n_ours))
        dev_daughter = np.max(np.abs(theirs_daughter / theirs_daughter.mean() - n_ours))
        print(f"     spin {spin:+d}:  DarkNews evaluated at cos(theta_photon)  "
              f"-> max deviation {dev_photon:8.2e}")
        print(f"              DarkNews evaluated at cos(theta_daughter) "
              f"-> max deviation {dev_daughter:8.2e}")
    print()
    print("     Whichever of the two is ~0 identifies the argument DarkNews'")
    print("     formula was derived for.")
    print()

    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


def trace_crosscheck(m_parent, m_daughter):
    """Spin-summed ``|M|^2`` two ways; returns the max relative deviation.

    Summing over the parent spin as well lets the completeness relations be used,
    so the trace

    .. math::  \\sum |M|^2 = 4 d^2 (-g^{\\nu\\beta})\\,
               \\mathrm{Tr}\\big[(k\\!\\!/ + m_j)\\,\\sigma^{\\mu\\nu} q_\\mu P_R
               (p\\!\\!/ + m_i)\\, P_L\\, \\sigma^{\\alpha}{}_{\\beta} q_\\alpha\\big]

    can be evaluated with no spinors at all.  Agreement with the explicit sum
    validates the polarisation vectors, the spinor normalisation and the
    projector placement in one go.
    """

    worst = 0.0
    for cos_photon in (-0.8, -0.3, 0.0, 0.4, 0.9):
        theta = np.arccos(cos_photon)
        e_gamma = (m_parent**2 - m_daughter**2) / (2.0 * m_parent)
        e_daughter = (m_parent**2 + m_daughter**2) / (2.0 * m_parent)
        mom = e_gamma
        q = np.array([e_gamma, mom * np.sin(theta), 0.0, mom * np.cos(theta)])
        k = np.array([e_daughter, -mom * np.sin(theta), 0.0, -mom * np.cos(theta)])
        p = np.array([m_parent, 0.0, 0.0, 0.0])

        # explicit spinors, summed over the parent spin too
        explicit = 0.0
        for parent_sign in (+1, -1):
            parent = u_spinor(p, m_parent, 0.0, 0.0, parent_sign)
            for daughter_sign in (+1, -1):
                u_d = u_spinor(k, m_daughter, np.pi - theta, np.pi, daughter_sign)
                for eps in photon_polarisations(theta, 0.0):
                    explicit += abs(amplitude(u_d, eps, q, parent, P_R)) ** 2

        # trace form
        traced = 0.0
        for nu in range(4):
            for beta in range(4):
                if nu != beta:
                    continue
                gnb = -METRIC[nu, nu]           # -g^{nu beta}, diagonal metric
                inner = np.zeros((4, 4), dtype=complex)
                for mu in range(4):
                    for alpha in range(4):
                        cmu = METRIC[mu, mu] * q[mu]
                        cal = METRIC[alpha, alpha] * q[alpha]
                        if cmu == 0 or cal == 0:
                            continue
                        inner += (cmu * cal
                                  * (sigma_munu(mu, nu) @ P_R
                                     @ (slash(p) + m_parent * np.eye(4)) @ P_L
                                     @ sigma_munu(alpha, beta)))
                traced += gnb * np.trace(
                    (slash(k) + m_daughter * np.eye(4)) @ inner).real
        traced *= 4.0

        worst = max(worst, abs(explicit - traced) / abs(explicit))
    return worst


if __name__ == "__main__":
    raise SystemExit(main())
