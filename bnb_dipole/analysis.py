"""Tie the simulation, the detector response and the MicroBooNE data together.

The entry points are :func:`load_mass_point`, which pools the SIREN runs of one
mass into one event sample, :func:`predict`, which folds that sample
through the 1gamma0p selection at an arbitrary coupling, and
:func:`limit_for_mass`, which scans the coupling to find the 90% CL upper
limit.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from scipy import optimize, stats

from . import constants as c
from .events import EventSet, load, read_meta
from .events import concatenate as _concatenate
from .geometry import BNBGeometry
from .model import DipoleModel
from .response import MicroBooNEResponse
from .reweight import reweight
from .stats import SpectrumFit


def concatenate(sets: list[EventSet]) -> EventSet:
    """Concatenate event samples that describe disjoint physical processes."""

    return _concatenate(sets)


def load_mass_point(stems, reference=None, geometry: BNBGeometry | None = None,
                    model_tag: str = "", flux_model="default") -> EventSet:
    """Pool the SIREN runs of one mass point into one sample.

    ``stems`` is a list of path stems, one per run.  The runs are independent
    samples of the same model, with different seeds and neutrino cones, and
    are pooled as described in :func:`bnb_dipole.events.load`.
    """

    return load(stems, geometry=geometry, model=reference, model_tag=model_tag,
                flux_model=flux_model)


def seed_consistency(stems, pot: float = c.POT_PHOTON_SEARCH) -> list:
    """Rate and Monte Carlo error of each run, by production region.

    The runs are independent.  Runs with the same cone should scatter by their
    errors.  A wider cone gives a larger rate, since it holds more neutrinos.
    """

    out = []
    for stem in stems:
        events = load(stem)
        row_cone = read_meta(stem)["cone_angle"]
        row = {"stem": stem, "n_events": len(events), "cone_angle": row_cone}
        for region in ("detector", "dirt", "dump"):
            sel = events.by_region(region)
            row[region] = (sel.rate(pot), sel.rate_error(pot), len(sel))
        out.append(row)
    return out


def selection_weights(events: EventSet, reference, target,
                      proton_veto: bool = True, warn: bool = False) -> np.ndarray:
    """Event weights under ``target``, before the photon efficiency.

    ``proton_veto`` removes upscattering in the argon with a proton above the
    35 MeV visibility threshold, which the collaboration assigns to 1gammaNp.
    """

    weights = reweight(events, reference, target, warn=warn)
    if proton_veto and events.recoil_pdg is not None:
        weights = weights * ~events.visible_proton
    return weights


# ---------------------------------------------------------------------------
# Predictions
# ---------------------------------------------------------------------------
def predict(events: EventSet, reference: DipoleModel, target: DipoleModel,
            response: MicroBooNEResponse, edges: np.ndarray,
            pot: float = c.POT_PHOTON_SEARCH, warn: bool = False,
            proton_veto: bool = True) -> np.ndarray:
    """Selected counts per reconstructed-energy bin at coupling ``target``."""

    weights = selection_weights(events, reference, target, warn=warn,
                                proton_veto=proton_veto)
    return response.energy_spectrum(events, edges, weights=weights, pot=pot)


def predict_by_region(events: EventSet, reference: DipoleModel,
                      target: DipoleModel, response: MicroBooNEResponse,
                      edges: np.ndarray, pot: float = c.POT_PHOTON_SEARCH,
                      warn: bool = False) -> dict:
    """The same prediction, split by production region."""

    weights = selection_weights(events, reference, target, warn=warn)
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
                  pot: float = c.POT_PHOTON_SEARCH, warn: bool = False,
                  proton_veto: bool = True) -> np.ndarray:
    """Selected 1gamma0p counts per reconstructed ``cos(theta)`` bin.

    The released angle spectrum holds showers of all energies.
    """

    weights = selection_weights(events, reference, target, warn=warn,
                                proton_veto=proton_veto)
    return response.angle_spectrum(events, edges, weights=weights, pot=pot)


def predict_inclusive(events: EventSet, reference: DipoleModel,
                      target: DipoleModel, response: MicroBooNEResponse,
                      edges: np.ndarray, pot: float = c.POT_PHOTON_SEARCH,
                      warn: bool = False, proton_veto: bool = False) -> np.ndarray:
    """Selected counts per reconstructed-energy bin of the inclusive sample.

    The inclusive 1gammaXp sample keeps events with any number of protons, so
    there is no proton veto.  ``proton_veto`` is accepted and ignored.
    """

    weights = selection_weights(events, reference, target, warn=warn,
                                proton_veto=False)
    return response.energy_spectrum(events, edges, weights=weights, pot=pot,
                                    inclusive=True)


PREDICTORS = {"energy": predict, "angle": predict_angle,
              "inclusive": predict_inclusive}
"""Spectrum predicted for each released observable."""


def total_rate(events: EventSet, reference: DipoleModel, target: DipoleModel,
               response: MicroBooNEResponse | None = None,
               pot: float = c.POT_PHOTON_SEARCH, warn: bool = False) -> float:
    """Total signal counts, with or without the selection efficiency."""

    weights = selection_weights(events, reference, target, warn=warn)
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
                   cl: float = 0.90, cls=None, proton_veto: bool = True,
                   hnl_type: str | None = None,
                   observable: str = "energy") -> MassPointResult:
    """Scan the coupling at fixed mass and extract the upper limit.

    The limit is the smallest coupling above the best fit at which the
    one-sided profile ``delta chi^2`` crosses ``Phi^-1(cl)^2`` --- 1.64 at 90%
    CL for one degree of freedom.  Scanning rather than assuming a ``d^4``
    scaling matters because the rate turns over once the HNL becomes short
    lived enough to decay before reaching the detector.

    ``observable`` selects the spectrum that is fitted: the 1gamma0p shower
    energy (``"energy"``), the 1gamma0p shower angle (``"angle"``), or the
    shower energy of the inclusive 1gammaXp sample (``"inclusive"``).  ``fit``
    and ``edges`` must belong to it.

    ``cls`` requests several confidence levels at once.  The cost of this
    function is the ``len(d_grid)`` calls to :func:`predict` that build the
    ``chi^2`` curve, and that curve does not depend on the confidence level, so
    asking for 90% and 95% together is barely more expensive than one alone.

    :attr:`MassPointResult.chi2` is the whole curve, which is what lets the
    *preferred* region be contoured in the ``(m_N, d_mu)`` plane rather than
    only the upper limit being drawn.
    """

    levels = tuple(dict.fromkeys((cl,) + tuple(cls or ())))
    predict = PREDICTORS[observable]

    def at(d):
        """The model at coupling ``d``; ``hnl_type`` overrides the reference's.

        A Majorana target with a Dirac reference doubles the width in the
        reweighting.  Pair it with :func:`bnb_dipole.events.majorana_from_dirac`.
        """

        target = reference.rescaled(d)
        return replace(target, hnl_type=hnl_type) if hnl_type else target

    d_grid = np.asarray(d_grid, dtype=float)
    rates = np.zeros_like(d_grid)
    chi2 = np.zeros_like(d_grid)

    for i, d in enumerate(d_grid):
        spectrum = predict(events, reference, at(d), response, edges, pot,
                           proton_veto=proton_veto)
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
                    spectrum = predict(events, reference, at(np.exp(log_d)),
                                       response, edges, pot,
                                       proton_veto=proton_veto)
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
