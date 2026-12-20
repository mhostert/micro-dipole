"""Fold truth-level photons through the MicroBooNE 1gamma0p selection.

What the collaboration released
-------------------------------
HEPData record ins2878293 gives the selection efficiency on a 2D grid of
**true** shower energy and **true** ``cos(theta)``, and the data and prediction
binned in **reconstructed** shower energy and angle.  It does *not* give a
migration matrix between the two.

So the response implemented here is

1. multiply each simulated photon by the published efficiency
   ``eps(E_true, cos(theta)_true)``;
2. smear true energy into reconstructed energy with a Gaussian of width
   ``energy_resolution x E``, integrated analytically over each bin rather than
   sampled, so the prediction carries no extra Monte Carlo noise;
3. optionally smear the angle the same way.

Step 2 is the one genuine modelling assumption in the chain, and it is the
reason :class:`MicroBooNEResponse` exposes ``energy_resolution`` --- the
notebook varies it to show how little the exclusion moves.

The 1gamma0p efficiency grid spans 150-1250 MeV, while the data start at 0 MeV
and the signal definition at 20 MeV.  ``efficiency_fill`` sets what happens
outside the grid:

``"extrapolated"`` (default)
    No efficiency below 20 MeV.  From 20 to 150 MeV, the 150-250 MeV row times
    ``LOW_ENERGY_SCALE``, the fall of the inclusive 1gammaXp efficiency towards
    low energy in its most forward bin, which HEPData tabulates from 0 MeV.
    Above 1250 MeV, the last row: the inclusive map is flat there within its
    errors.  We assume the 0p efficiency has the same energy dependence as the
    inclusive one outside its grid.
``"edge"``
    The nearest row at all energies.
``"zero"``
    No efficiency outside the grid.

Which efficiency
----------------
Supplemental Fig. 4 of arXiv:2502.06064 gives the inclusive efficiency by
signal category: about 21% for NC Delta radiative photons and 4% for photons
from outside the fiducial volume, against 6 to 10% overall.  The 0p map used
here is for photons with no other particle and sits between the two.  A photon
from an HNL decay has no vertex activity and converts anywhere in the volume.
We assume the 0p map applies to it.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.special import erf

from . import constants as c
from .events import EventSet
from .hepdata import Efficiency2D


PHOTON_THRESHOLD_MEV = 20.0
"""True photon energy below which a shower is not signal [MeV]."""

LOW_ENERGY_SCALE = ((100.0, 0.65), (150.0, 0.80))
"""``(upper energy [MeV], efficiency relative to the 150-250 MeV row)``.

From the ``cos(theta) > 0.8`` column of the 1gammaXp 2D efficiency: 0.042,
0.053 and 0.078 in the 0-100, 100-200 and 200-300 MeV rows, so 0.066 for
150-250 MeV.
"""


def _gaussian_bin_fractions(mu: np.ndarray, sigma: np.ndarray,
                            edges: np.ndarray) -> np.ndarray:
    """Fraction of each Gaussian that falls in each bin.

    Returns shape ``(len(mu), len(edges) - 1)``.  Rows sum to at most one; the
    deficit is the probability of landing outside the histogram range.
    """

    mu = np.asarray(mu, dtype=float)[:, None]
    sigma = np.asarray(sigma, dtype=float)[:, None]
    edges = np.asarray(edges, dtype=float)[None, :]

    sigma = np.maximum(sigma, 1e-12)
    cdf = 0.5 * (1.0 + erf((edges - mu) / (np.sqrt(2.0) * sigma)))
    return np.diff(cdf, axis=1)


@dataclass
class MicroBooNEResponse:
    """The 1gamma0p selection applied to truth-level photons."""

    efficiency: Efficiency2D

    energy_resolution: float = 0.15
    """Fractional Gaussian energy resolution, ``sigma_E / E``.

    MicroBooNE does not publish a smearing matrix for this search.  0.15 is a
    representative Wire-Cell electromagnetic shower resolution; the notebook
    scans it between 0 and 0.30 to show the effect.
    """

    energy_scale: float = 1.0
    """Multiplicative bias of reconstructed on true energy."""

    angular_resolution: float = 0.0
    """Gaussian resolution on ``cos(theta)``, in ``cos(theta)`` units.

    Zero reproduces the truth angle, which is a good approximation here: the
    published angular bins are 0.22 wide in ``cos(theta)`` while MicroBooNE
    reconstructs shower directions to a few degrees.
    """

    efficiency_fill: str = "extrapolated"
    """How to treat photons outside the published efficiency grid."""

    high_energy_scale: float = 1.0
    """Efficiency above the grid relative to its last row (``"extrapolated"``)."""

    inclusive_efficiency: Efficiency2D | None = None
    """The 1gammaXp efficiency, for events with a visible proton."""

    # ------------------------------------------------------------------
    def selection_efficiency(self, events: EventSet) -> np.ndarray:
        """Published efficiency for each event."""

        energy = events.photon_energy_mev
        if self.efficiency_fill != "extrapolated":
            return self.efficiency.evaluate(energy, events.photon_costheta,
                                            fill=self.efficiency_fill)

        eff = self.efficiency.evaluate(energy, events.photon_costheta, fill="edge")
        grid = self.efficiency.energy_edges
        scale = np.ones_like(eff)
        upper_previous = PHOTON_THRESHOLD_MEV
        for upper, value in LOW_ENERGY_SCALE:
            scale = np.where((energy >= upper_previous) & (energy < min(upper, grid[0])),
                             value, scale)
            upper_previous = upper
        scale = np.where(energy < PHOTON_THRESHOLD_MEV, 0.0, scale)
        scale = np.where(energy >= grid[-1], self.high_energy_scale, scale)
        return eff * scale

    def inclusive_selection_efficiency(self, events: EventSet) -> np.ndarray:
        """Efficiency into the inclusive 1gammaXp sample.

        A photon with no visible proton keeps the 0p efficiency: the 0p sample
        is the inclusive selection with no reconstructed proton.  An event with
        a visible proton gets the published 1gammaXp efficiency.
        """

        eff = self.selection_efficiency(events)
        if self.inclusive_efficiency is None or events.recoil_pdg is None:
            return eff
        with_proton = self.inclusive_efficiency.evaluate(
            events.photon_energy_mev, events.photon_costheta, fill="edge")
        with_proton = np.where(events.photon_energy_mev < PHOTON_THRESHOLD_MEV,
                               0.0, with_proton)
        return np.where(events.visible_proton, with_proton, eff)

    def energy_spectrum(self, events: EventSet, edges: np.ndarray,
                        weights: np.ndarray | None = None,
                        pot: float = c.POT_PHOTON_SEARCH,
                        inclusive: bool = False) -> np.ndarray:
        """Predicted counts per reconstructed-energy bin.

        Parameters
        ----------
        events:
            The simulated events.  Only their photon kinematics are used, so
            pass the fiducial subset (or supply ``weights`` that already
            vanish for non-fiducial events).
        edges:
            Reconstructed shower-energy bin edges [MeV].
        weights:
            Per-event weights in events/POT.  Defaults to ``events.weight``
            zeroed outside the fiducial volume.
        """

        if len(events) == 0:
            return np.zeros(len(edges) - 1)

        if weights is None:
            weights = events.weight * events.in_fiducial

        efficiency = (self.inclusive_selection_efficiency(events) if inclusive
                      else self.selection_efficiency(events))
        weights = np.asarray(weights, dtype=float) * efficiency

        mu = self.energy_scale * events.photon_energy_mev
        sigma = self.energy_resolution * mu
        fractions = _gaussian_bin_fractions(mu, sigma, edges)
        return pot * (weights[:, None] * fractions).sum(axis=0)

    def angle_spectrum(self, events: EventSet, edges: np.ndarray,
                       weights: np.ndarray | None = None,
                       pot: float = c.POT_PHOTON_SEARCH) -> np.ndarray:
        """Predicted counts per reconstructed ``cos(theta)`` bin."""

        if len(events) == 0:
            return np.zeros(len(edges) - 1)

        if weights is None:
            weights = events.weight * events.in_fiducial

        weights = np.asarray(weights, dtype=float) * self.selection_efficiency(events)

        mu = events.photon_costheta
        if self.angular_resolution <= 0:
            counts, _ = np.histogram(mu, bins=edges, weights=weights)
            return pot * counts

        sigma = np.full_like(mu, self.angular_resolution)
        fractions = _gaussian_bin_fractions(mu, sigma, edges)
        return pot * (weights[:, None] * fractions).sum(axis=0)

    def selected_rate(self, events: EventSet,
                      weights: np.ndarray | None = None,
                      pot: float = c.POT_PHOTON_SEARCH) -> float:
        """Total selected counts, before any binning."""

        if weights is None:
            weights = events.weight * events.in_fiducial
        weights = np.asarray(weights, dtype=float) * self.selection_efficiency(events)
        return float(np.sum(weights) * pot)

    def spectrum_by_region(self, events: EventSet, edges: np.ndarray,
                           weights: np.ndarray | None = None,
                           pot: float = c.POT_PHOTON_SEARCH) -> dict:
        """Predicted energy spectrum split by production region."""

        if weights is None:
            weights = events.weight * events.in_fiducial
        weights = np.asarray(weights, dtype=float)

        out = {}
        for region in np.unique(events.region):
            mask = events.region == region
            if not np.any(mask):
                continue
            out[region] = self.energy_spectrum(
                events.select(mask), edges, weights=weights[mask], pot=pot
            )
        return out


def default_response(efficiency: Efficiency2D | None = None,
                     **kwargs) -> MicroBooNEResponse:
    """A :class:`MicroBooNEResponse` using the published 1gamma0p efficiency."""

    if efficiency is None:
        from .hepdata import load_efficiency

        efficiency = load_efficiency("1_gamma_0p_2D_Efficiency")
    if "inclusive_efficiency" not in kwargs:
        from .hepdata import load_efficiency

        kwargs["inclusive_efficiency"] = load_efficiency("1_gamma_Xp_2D_Efficiency")
    return MicroBooNEResponse(efficiency=efficiency, **kwargs)
