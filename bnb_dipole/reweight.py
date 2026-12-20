"""Reweight one SIREN run in the dipole coupling.

The upscattering cross section and the decay width both scale as ``d_mu^2``, so
the shape of every distribution is independent of the coupling.  Two things
change with ``d_mu``: an overall ``d^2`` from production, and the probability
that the HNL reaches the fiducial volume and decays inside it,

.. math::  P(d) = e^{-L/\\lambda(d)}\\left(1 - e^{-\\ell/\\lambda(d)}\\right),
           \\qquad \\lambda \\propto 1/d^2,

where ``L`` is the distance from the production vertex to the fiducial volume
and ``ell`` the chord through it.  One simulation per mass then covers the
whole coupling axis::

    w(d) = w(d_ref) * (d/d_ref)^2 * P(d) / P(d_ref)

The two optical depths ``L/lambda`` and ``ell/lambda`` at the simulated
coupling are stored with each event, taken from SIREN's own survival and decay
probabilities (:attr:`EventSet.tau_entry`, :attr:`EventSet.tau_chord`).  They
scale as the decay width, so no geometry is recomputed here.

Validity
--------
The simulation samples the whole beamline at any coupling, so the reweighting
is exact in both directions.  Its statistical power is not: events simulated
with ``L/lambda >> 1`` carry almost no weight at the reference coupling and
dominate after reweighting down.  :func:`bnb_dipole.model.reference_coupling`
picks a reference with ``lambda`` of order twice the baseline to avoid this.
"""

from __future__ import annotations

import warnings

import numpy as np

from . import constants as c
from .events import EventSet
from .geometry import decay_path
from .geometry import fiducial_path as _fiducial_path

HBAR_C = 1.973269804593025e-16  # metres per GeV^-1

# Ray geometry lives in bnb_dipole.geometry; re-exported here for convenience.
fiducial_path = _fiducial_path


def width_ratio(reference, target) -> float:
    """``Gamma(target) / Gamma(reference)`` of the propagating state."""

    return target.total_width() / reference.total_width()


def decay_probability(events: EventSet, reference, target=None) -> np.ndarray:
    """``exp(-L/lambda) (1 - exp(-l/lambda))`` for each event under ``target``.

    ``reference`` is the simulated model, at which the stored optical depths
    hold.  With ``target`` omitted the probability is evaluated at the
    reference itself.
    """

    scale = 1.0 if target is None else width_ratio(reference, target)
    with np.errstate(over="ignore", invalid="ignore"):
        return np.exp(-scale * events.tau_entry) * -np.expm1(-scale * events.tau_chord)


def geometric_decay_probability(events: EventSet, model,
                                inset: float = 0.0) -> np.ndarray:
    """The same probability from ray geometry and the analytic width.

    Independent of SIREN's transport, and used to cross-check it.
    """

    entry, chord = decay_path(events.up_vertex, events.hnl_p4[:, 1:])
    beta_gamma = (np.linalg.norm(events.hnl_p4[:, 1:], axis=1)
                  / max(model.propagating_mass, 1e-12))
    lam = beta_gamma * HBAR_C / model.total_width()
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        return np.where(chord > 0, np.exp(-entry / lam) * -np.expm1(-chord / lam), 0.0)


def conversion_profile(events: EventSet) -> np.ndarray:
    """Photon conversion probability along the HNL chord, shape (N, J).

    The decay vertex moves along the chord through the decay volume as the
    coupling changes, and the photon conversion probability moves with it.  We
    evaluate it at :data:`bnb_dipole.events.PROFILE_FRACTIONS` of the chord,
    with the photon direction and energy of the event.  We assume liquid argon
    between the decay vertex and the fiducial volume, which reproduces the
    conversion from the SIREN column depth at the simulated vertex to 1% in
    rate.
    """

    from .events import PROFILE_FRACTIONS, conversion_length
    from .geometry import decay_path, fiducial_path

    if events.conversion_profile is not None \
            and len(events.conversion_profile) == len(events.weight):
        return events.conversion_profile

    momentum = events.hnl_p4[:, 1:]
    unit = momentum / np.linalg.norm(momentum, axis=1, keepdims=True)
    entry, chord = decay_path(events.up_vertex, unit)
    lam = events.conversion_scale * conversion_length(events.photon_p4[:, 0])
    profile = np.empty((len(lam), len(PROFILE_FRACTIONS)))
    for j, fraction in enumerate(PROFILE_FRACTIONS):
        point = events.up_vertex + (entry + fraction * chord)[:, None] * unit
        gap, path = fiducial_path(point, events.photon_p4[:, 1:])
        profile[:, j] = np.exp(-gap / lam) * -np.expm1(-path / lam)
    events.conversion_profile = profile
    return profile


def mean_conversion(events: EventSet, scale: float = 1.0) -> np.ndarray:
    """Conversion probability averaged over the decay position.

    The decay position follows ``exp(-x/lambda)`` on the chord, with
    ``ell/lambda = scale * tau_chord``.
    """

    from .events import PROFILE_EDGES

    profile = conversion_profile(events)
    tau = np.minimum(scale * events.tau_chord, 1e6)[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        mass = -np.diff(np.exp(-tau * PROFILE_EDGES[None, :]), axis=1) / -np.expm1(-tau)
    uniform = np.diff(PROFILE_EDGES)[None, :]
    mass = np.where(tau > 1e-9, mass, uniform)
    return np.sum(mass * profile, axis=1)


def reweight(events: EventSet, reference, target, inset: float = 0.0,
             warn: bool = True) -> np.ndarray:
    """Weights of ``events`` under ``target``, given generation at ``reference``.

    Returns an array of events per POT, aligned with ``events``.
    """

    if not events.survival_applied and warn:
        warnings.warn(
            "reweighting an EventSet whose weights are not survival-corrected. "
            "Load with bnb_dipole.events.load(..., apply_survival=True).",
            RuntimeWarning, stacklevel=2)

    if not np.isclose(reference.propagating_mass, target.propagating_mass):
        raise ValueError(
            f"reweighting cannot change the mass "
            f"({reference.propagating_mass} -> {target.propagating_mass}); "
            f"run a new simulation")

    # Production scales with the square of the production coupling: d_mu for
    # the 3+1 model, d_mu5 for 3+2.  The decay coupling enters through the
    # width ratio inside decay_probability.
    coupling_ratio = (target.production_coupling / reference.production_coupling) ** 2

    p_ref = decay_probability(events, reference)
    p_new = decay_probability(events, reference, target)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = np.where(p_ref > 0, p_new / p_ref, 0.0)

    weights = events.weight * events.in_fiducial * coupling_ratio * ratio

    # The stored conversion probability belongs to the simulated decay vertex.
    # Replace it by its average over the decay position at the target width.
    if events.conversion is not None and not np.all(events.conversion == 1.0):
        scale = width_ratio(reference, target)
        weights = weights * mean_conversion(events, scale) / events.conversion
    return weights


def rate(events: EventSet, reference, target,
         pot: float = c.POT_PHOTON_SEARCH, inset: float = 0.0,
         warn: bool = True) -> float:
    """Total expected counts under ``target``."""

    return float(np.sum(reweight(events, reference, target, inset, warn)) * pot)
