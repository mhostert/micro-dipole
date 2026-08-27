"""Tie the simulation, the detector response and the MicroBooNE data together.

The entry points are :func:`load_mass_point`, which turns a pair of SIREN runs
into one combined event sample, :func:`predict`, which folds that sample
through the 1gamma0p selection at an arbitrary coupling, and
:func:`limit_for_mass`, which scans the coupling to find the 90% CL upper
limit.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy import optimize, stats

from . import constants as c
from .events import EventSet, load
from .geometry import BNBGeometry
from .model import DipoleModel
from .response import MicroBooNEResponse
from .reweight import reweight
from .stats import SpectrumFit

#: Which run each production region is taken from.  See
#: :func:`bnb_dipole.simulate.run_regions` for why this splicing is exact.
REGION_SOURCE = {
    "dirt": "full",
    "pipe": "full",
    "dump": "dump",
    "detector": "detector",
}


def concatenate(sets: list[EventSet]) -> EventSet:
    """Concatenate event samples that describe disjoint physical processes."""

    sets = [s for s in sets if len(s) > 0]
    if not sets:
        raise ValueError("nothing to concatenate")

    def cat(attr):
        return np.concatenate([getattr(s, attr) for s in sets], axis=0)

    # The survival correction is all-or-nothing: mixing corrected and
    # uncorrected samples would be silently wrong, so refuse it.
    applied = {s.survival_applied for s in sets}
    if len(applied) > 1:
        raise ValueError(
            "cannot concatenate survival-corrected and uncorrected event sets"
        )

    return EventSet(
        weight_siren=(cat("weight_siren")
                      if all(s.weight_siren is not None for s in sets) else None),
        survival_applied=applied.pop(),
        weight=cat("weight"),
        in_fiducial=cat("in_fiducial"),
        region=cat("region"),
        nu_energy=cat("nu_energy"),
        up_vertex=cat("up_vertex"),
        decay_vertex=cat("decay_vertex"),
        hnl_p4=cat("hnl_p4"),
        photon_p4=cat("photon_p4"),
        target=cat("target"),
        model_tag=sets[0].model_tag,
        n_generated=sum(s.n_generated for s in sets),
    )


def load_mass_point(stems: dict, reference: DipoleModel,
                    geometry: BNBGeometry | None = None,
                    model_tag: str = "") -> EventSet:
    """Combine the region-isolating runs of one mass point into one sample.

    Each production region is taken from the run that samples it best: the
    dirt from the full geometry, the dump from the dirt-free geometry and the
    detector from the geometry with neither.  The regions are disjoint, so the
    combined sample is their concatenation and the weights need no rescaling.

    ``reference`` is the model that was simulated; it is needed to apply the
    HNL survival correction that SIREN's weight omits (see
    :mod:`bnb_dipole.events`).

    Falls back gracefully: any region whose dedicated run is missing from
    ``stems`` is taken from the full-geometry run instead.
    """

    geometry = geometry or BNBGeometry()

    variants = {
        "full": geometry,
        "dump": replace(geometry, include_dirt=False, include_dump=True),
        "detector": replace(geometry, include_dirt=False, include_dump=False),
    }

    loaded = {
        key: load(stems[key], geometry=variants[key], model=reference,
                  model_tag=model_tag)
        for key in variants
        if key in stems
    }
    if "full" not in loaded:
        raise KeyError("stems must contain at least the 'full' run")

    pieces = []
    for region, source in REGION_SOURCE.items():
        events = loaded.get(source, loaded["full"])
        mask = events.region == region
        if np.any(mask):
            pieces.append(events.select(mask))

    return concatenate(pieces)


def region_consistency(stems: dict, reference: DipoleModel,
                       geometry: BNBGeometry | None = None,
                       pot: float = c.POT_PHOTON_SEARCH) -> dict:
    """Compare each region's rate between its dedicated run and the full run.

    The full-geometry run measures all three regions at once, with far poorer
    precision for the dump and the detector.  Agreement within its (large)
    Monte Carlo uncertainty is the check that justifies splicing the dedicated
    runs together.  Returns, per region, the rate and MC error from each run.
    """

    geometry = geometry or BNBGeometry()
    variants = {
        "full": geometry,
        "dump": replace(geometry, include_dirt=False, include_dump=True),
        "detector": replace(geometry, include_dirt=False, include_dump=False),
    }
    loaded = {
        key: load(stems[key], geometry=variants[key], model=reference)
        for key in variants
        if key in stems
    }

    def summarise(events, region):
        mask = (events.region == region) & events.in_fiducial
        w = events.weight[mask]
        return {
            "rate": float(w.sum() * pot),
            "error": float(np.sqrt(np.sum(w**2)) * pot),
            "n_events": int(mask.sum()),
        }

    out = {}
    for region, source in REGION_SOURCE.items():
        if region == "pipe":
            continue
        entry = {"full": summarise(loaded["full"], region)}
        if source in loaded and source != "full":
            entry["dedicated"] = summarise(loaded[source], region)
        out[region] = entry
    return out


# ---------------------------------------------------------------------------
# Predictions
# ---------------------------------------------------------------------------
def predict(events: EventSet, reference: DipoleModel, target: DipoleModel,
            response: MicroBooNEResponse, edges: np.ndarray,
            pot: float = c.POT_PHOTON_SEARCH, warn: bool = False) -> np.ndarray:
    """Selected counts per reconstructed-energy bin at coupling ``target``."""

    weights = reweight(events, reference, target, warn=warn)
    return response.energy_spectrum(events, edges, weights=weights, pot=pot)


def predict_by_region(events: EventSet, reference: DipoleModel,
                      target: DipoleModel, response: MicroBooNEResponse,
                      edges: np.ndarray, pot: float = c.POT_PHOTON_SEARCH,
                      warn: bool = False) -> dict:
    """The same prediction, split by production region."""

    weights = reweight(events, reference, target, warn=warn)
    out = {}
    for region in np.unique(events.region):
        mask = events.region == region
        if not np.any(mask):
            continue
        out[str(region)] = response.energy_spectrum(
            events.select(mask), edges, weights=weights[mask], pot=pot
        )
    return out


def predict_angle(events: EventSet, reference: DipoleModel, target: DipoleModel,
                  response: MicroBooNEResponse, edges: np.ndarray,
                  pot: float = c.POT_PHOTON_SEARCH, warn: bool = False) -> np.ndarray:
    """Selected counts per reconstructed ``cos(theta)`` bin."""

    weights = reweight(events, reference, target, warn=warn)
    return response.angle_spectrum(events, edges, weights=weights, pot=pot)


def total_rate(events: EventSet, reference: DipoleModel, target: DipoleModel,
               response: MicroBooNEResponse | None = None,
               pot: float = c.POT_PHOTON_SEARCH, warn: bool = False) -> float:
    """Total signal counts, with or without the selection efficiency."""

    weights = reweight(events, reference, target, warn=warn)
    if response is None:
        return float(np.sum(weights) * pot)
    return response.selected_rate(events, weights=weights, pot=pot)


# ---------------------------------------------------------------------------
# Limits
# ---------------------------------------------------------------------------
@dataclass
class MassPointResult:
    """Outcome of the coupling scan at one HNL mass."""

    m4: float
    d_grid: np.ndarray
    rates: np.ndarray
    """Total selected counts at each coupling."""

    chi2: np.ndarray
    """``chi^2`` of background+signal at each coupling."""

    chi2_null: float
    upper_limit: float
    """Upper limit on ``d_mu`` at the primary CL, or inf if unconstrained."""

    best_d: float
    """Coupling minimising ``chi^2``; equals 0 if no signal is preferred."""

    best_chi2: float

    upper_limits: dict = None
    """Upper limit keyed by confidence level, for every CL that was requested."""


def limit_for_mass(events: EventSet, reference: DipoleModel,
                   fit: SpectrumFit, response: MicroBooNEResponse,
                   edges: np.ndarray, d_grid: np.ndarray,
                   pot: float = c.POT_PHOTON_SEARCH,
                   cl: float = 0.90, cls=None) -> MassPointResult:
    """Scan the coupling at fixed mass and extract the upper limit.

    The limit is the smallest coupling above the best fit at which the
    one-sided profile ``delta chi^2`` crosses ``Phi^-1(cl)^2`` --- 1.64 at 90%
    CL for one degree of freedom.  Scanning rather than assuming a ``d^4``
    scaling matters because the rate turns over once the HNL becomes short
    lived enough to decay before reaching the detector.

    ``cls`` requests several confidence levels at once.  The cost of this
    function is the ``len(d_grid)`` calls to :func:`predict` that build the
    ``chi^2`` curve, and that curve does not depend on the confidence level, so
    asking for 90% and 95% together is barely more expensive than one alone.

    :attr:`MassPointResult.chi2` is the whole curve, which is what lets the
    *preferred* region be contoured in the ``(m_N, d_mu)`` plane rather than
    only the upper limit being drawn.
    """

    levels = tuple(dict.fromkeys((cl,) + tuple(cls or ())))

    d_grid = np.asarray(d_grid, dtype=float)
    rates = np.zeros_like(d_grid)
    chi2 = np.zeros_like(d_grid)

    for i, d in enumerate(d_grid):
        target = reference.rescaled(d)
        spectrum = predict(events, reference, target, response, edges, pot)
        rates[i] = spectrum.sum()
        chi2[i] = fit.chi2(spectrum)

    chi2_null = fit.chi2_null
    i_best = int(np.argmin(chi2))
    if chi2[i_best] < chi2_null:
        best_d, best_chi2 = float(d_grid[i_best]), float(chi2[i_best])
    else:
        best_d, best_chi2 = 0.0, chi2_null

    def crossing(level):
        threshold = stats.norm.ppf(level) ** 2
        delta = chi2 - best_chi2 - threshold
        start = i_best if best_d > 0 else 0
        for i in range(start, len(d_grid) - 1):
            if delta[i] <= 0 < delta[i + 1]:
                def excess(log_d):
                    target = reference.rescaled(np.exp(log_d))
                    spectrum = predict(events, reference, target, response,
                                       edges, pot)
                    return fit.chi2(spectrum) - best_chi2 - threshold

                return float(np.exp(optimize.brentq(
                    excess, np.log(d_grid[i]), np.log(d_grid[i + 1]), xtol=1e-10)))
        return np.inf

    upper_limits = {level: crossing(level) for level in levels}

    return MassPointResult(
        m4=reference.m4,
        d_grid=d_grid,
        rates=rates,
        chi2=chi2,
        chi2_null=chi2_null,
        upper_limit=upper_limits[cl],
        upper_limits=upper_limits,
        best_d=best_d,
        best_chi2=best_chi2,
    )
