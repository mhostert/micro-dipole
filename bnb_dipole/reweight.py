"""Reweight one SIREN run in the dipole coupling.

Both the upscattering cross section and the decay width scale as ``d_mu^2``, so
the *shapes* of every distribution -- and the whole DarkNews cross-section
table -- are independent of the coupling.  Only two things change with
``d_mu``: an overall ``d^2`` from the production cross section, and the
probability that the HNL decays inside the fiducial volume, which depends on
``d`` through the lab-frame decay length ``lambda ~ 1/d^2``.

That makes it possible to scan the coupling from a single simulation per mass::

    w(d) = w(d_ref) * (d/d_ref)^2 * P(d) / P(d_ref)

with the geometric decay probability

.. math::  P(d) = e^{-L/\\lambda(d)}\\left(1 - e^{-\\ell/\\lambda(d)}\\right),

where ``L`` is the distance from the production vertex to where the HNL enters
the fiducial volume and ``ell`` is the chord it cuts through that volume.  Both
are pure geometry and do not move with the coupling.

Validity
--------
SIREN only samples upscattering vertices out to
``decay_range_multiplier x lambda(d_ref)`` upstream of the detector, capped at
the target distance.  Reweighting **up** in coupling is always safe --- the
production region shrinks.  Reweighting **down** is only safe if the reference
run was not decay-length limited to begin with, i.e. if the range was already
capped at the full baseline.  :func:`check_reference_coupling` tests exactly
that, and :func:`reweight` warns when it fails.
"""

from __future__ import annotations

import warnings

import numpy as np

from . import constants as c
from .events import EventSet
from .geometry import fiducial_path as _fiducial_path
from .model import DipoleModel, decay_length, decay_width

HBAR_C = 1.973269804593025e-16  # metres per GeV^-1


# Ray geometry lives in bnb_dipole.geometry; re-exported here for convenience.
fiducial_path = _fiducial_path


def decay_probability(events: EventSet, model: DipoleModel,
                      inset: float = 0.0) -> np.ndarray:
    """Probability that each HNL decays inside the fiducial volume."""

    entry, chord = fiducial_path(
        events.up_vertex, events.hnl_p4[:, 1:], inset=inset
    )

    width = model.total_width()
    beta_gamma = (np.linalg.norm(events.hnl_p4[:, 1:], axis=1)
                  / max(model.propagating_mass, 1e-12))
    lam = beta_gamma * HBAR_C / width

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        survive = np.exp(-entry / lam)
        decay_in = -np.expm1(-chord / lam)
    return np.where(chord > 0, survive * decay_in, 0.0)


def check_reference_coupling(model: DipoleModel, baseline: float = c.TARGET_TO_UBOONE,
                             multiplier: float = 5.0,
                             energy: float = 1.0) -> bool:
    """True if the reference run sampled the full beamline.

    Compares ``multiplier x`` the lab-frame decay length at a typical BNB
    energy against the baseline.  When this holds, the reference simulation was
    not truncated by the HNL lifetime and reweighting downwards in coupling is
    safe.
    """

    return multiplier * decay_length(model, energy) >= baseline


def reweight(events: EventSet, reference: DipoleModel, target: DipoleModel,
             inset: float = 0.0, warn: bool = True) -> np.ndarray:
    """Weights of ``events`` under ``target`` given they were generated at
    ``reference``.

    Only fiducial events carry signal, so non-fiducial events are given zero
    weight.  Returns an array of events per POT, aligned with ``events``.
    """

    if not events.survival_applied:
        warnings.warn(
            "reweighting an EventSet whose weights are not survival-corrected. "
            "SIREN omits the exp(-L/lambda) factor, so production outside the "
            "detector is over-counted, badly at large coupling.  Load with "
            "bnb_dipole.events.load(..., model=...) instead.",
            RuntimeWarning,
            stacklevel=2,
        )

    if not np.isclose(reference.propagating_mass, target.propagating_mass):
        raise ValueError(
            f"reweighting cannot change the mass "
            f"({reference.propagating_mass} -> {target.propagating_mass}); "
            f"run a new simulation"
        )

    if warn and target.d_mu < reference.d_mu and not check_reference_coupling(reference):
        warnings.warn(
            f"reweighting down from d_mu={reference.d_mu:.3g} to "
            f"{target.d_mu:.3g}, but the reference run was decay-length "
            f"limited, so production far upstream was never sampled and the "
            f"result will be an underestimate.  Regenerate at a smaller "
            f"reference coupling.",
            RuntimeWarning,
            stacklevel=2,
        )

    p_ref = decay_probability(events, reference, inset=inset)
    p_new = decay_probability(events, target, inset=inset)

    # Production scales with the square of the *production* coupling: d_mu for
    # the 3+1 model, d_mu5 for 3+2.  The decay coupling enters only through the
    # decay lengths inside P(d), which decay_probability already handles.
    coupling_ratio = (target.production_coupling / reference.production_coupling) ** 2

    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(p_ref > 0, p_new / p_ref, 0.0)

    return events.weight * events.in_fiducial * coupling_ratio * ratio


def rate(events: EventSet, reference: DipoleModel, target: DipoleModel,
         pot: float = c.POT_PHOTON_SEARCH, inset: float = 0.0,
         warn: bool = True) -> float:
    """Total expected counts under ``target``."""

    return float(np.sum(reweight(events, reference, target, inset, warn)) * pot)
