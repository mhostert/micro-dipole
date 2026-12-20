"""The model with two heavy states from the single-HNL simulation.

In ``nu_mu A -> N5 A``, ``N5 -> N4 gamma`` the upscattering is that of the
single-HNL dipole portal with ``m_N = m5`` and coupling ``d_mu5``.  DarkNews
gives the decay the same angular distribution as ``N -> nu gamma``,
``dGamma/dcos(theta_gamma) ~ 1 - h cos(theta_gamma)`` for a Dirac ``N5`` of
helicity ``h``, whatever the mass of ``N4``.  The photon energy in the ``N5``
rest frame is ``(m5/2) f`` with

    f = 1 - m4^2 / m5^2 ,

and the width is ``d_45^2 m5^3 f^3 / (4 pi)``.  A boost is linear, so the lab
photon four-momentum of a single-HNL event times ``f`` is the photon of the
two-state model, in the same direction.  The lifetime is a free parameter,
set by ``d_45``.

A single-HNL sample at ``m_N = m5`` therefore gives the two-state prediction
for any ``(f, d_mu5, d_45)``: scale the photon, and reweight the decay
probability to the new width.  ``scripts/validate_two_state.py`` tests this
against a direct DarkNews and SIREN run.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np

from .events import EventSet
from .model import DipoleModel
from .reweight import reweight

HBAR_C = 1.973269804593025e-16  # GeV m


def photon_fraction(delta):
    """``f = 1 - m4^2/m5^2`` for ``delta = (m5 - m4)/m4``."""

    delta = np.asarray(delta, dtype=float)
    return 1.0 - 1.0 / (1.0 + delta) ** 2


def delta_from_fraction(fraction):
    """Inverse of :func:`photon_fraction`.  ``f = 1`` gives infinity."""

    fraction = np.asarray(fraction, dtype=float)
    with np.errstate(divide="ignore"):
        return 1.0 / np.sqrt(1.0 - fraction) - 1.0


def scaled_photon(events: EventSet, fraction: float) -> EventSet:
    """The events with the photon four-momentum multiplied by ``fraction``.

    The conversion profile is dropped, since the conversion length depends on
    the photon energy.  The reweighting rebuilds it.
    """

    return replace(events, photon_p4=events.photon_p4 * float(fraction),
                   conversion_profile=None)


def decay_coupling(m5: float, fraction: float, ctau: float) -> float:
    """``d_45`` [GeV^-1] of a Dirac ``N5`` with proper decay length ``ctau`` [m]."""

    width = HBAR_C / ctau
    return float(np.sqrt(4.0 * np.pi * width / (m5**3 * fraction**3)))


def proper_decay_length(m5: float, fraction: float, d_45: float) -> float:
    """Proper decay length [m] of a Dirac ``N5``."""

    return HBAR_C * 4.0 * np.pi / (d_45**2 * m5**3 * fraction**3)


def weights(events: EventSet, reference: DipoleModel, ctau: float,
            proton_veto: bool = True) -> np.ndarray:
    """Event weights at ``d_mu5 = reference.d_mu`` and proper decay length ``ctau``.

    ``events`` come from the single-HNL run at ``reference``, with the photon
    already scaled by :func:`scaled_photon`.  The rate at another production
    coupling is the result times ``(d_mu5 / reference.d_mu)^2``.
    """

    width = HBAR_C / ctau
    scale = width / reference.total_width()
    target = DipoleModel(m4=reference.m4, d_mu=reference.d_mu * np.sqrt(scale),
                         hnl_type=reference.hnl_type)
    out = reweight(events, reference, target, warn=False) / scale
    if proton_veto and events.recoil_pdg is not None:
        out = out * ~events.visible_proton
    return out
