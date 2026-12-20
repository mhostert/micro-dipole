"""The tabulated BNB flux that SIREN uses, for plotting and cross-checks.

SIREN ships the MiniBooNE BNB flux prediction (Phys. Rev. D 79 (2009) 072002)
as counts per 50 MeV bin per cm^2 per POT at the MiniBooNE detector, 541 m from
the target.  A copy of the FHC table is kept in ``data/beamline/``.  The integral over the FHC muon-neutrino spectrum is
5.19e-10 nu/cm^2/POT, which is the standard published number and is what fixes
the reference distance.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

from . import constants as c

SPECIES = ("numu", "numubar", "nue", "nuebar")


def _flux_table_path(mode: str = "FHC") -> str:
    """Locate the BNB flux table: SIREN's copy, or the copy in ``data/beamline/``."""

    name = f"BNB_{mode}.dat"
    try:
        from siren import utilities

        path = os.path.join(utilities.get_flux_model_path("BNB"), name)
        if os.path.exists(path):
            return path
    except Exception:
        pass
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    path = os.path.join(here, "data", "beamline", name)
    if not os.path.exists(path):
        raise FileNotFoundError(f"BNB flux table {name} not found")
    return path


@dataclass
class BNBFlux:
    """The BNB flux, in nu/cm^2/GeV/POT at ``distance`` metres from the target."""

    edges: np.ndarray
    """Energy bin edges [GeV]."""

    columns: dict
    """Species -> differential flux [nu/cm^2/GeV/POT]."""

    distance: float
    mode: str = "FHC"

    @property
    def centers(self) -> np.ndarray:
        return 0.5 * (self.edges[:-1] + self.edges[1:])

    def integral(self, species: str = "numu") -> float:
        """Energy-integrated flux [nu/cm^2/POT]."""

        return float(np.sum(self.columns[species] * np.diff(self.edges)))

    def at_distance(self, distance: float) -> "BNBFlux":
        """Rescale to another distance from the target by 1/r^2."""

        scale = (self.distance / distance) ** 2
        return BNBFlux(
            edges=self.edges,
            columns={k: v * scale for k, v in self.columns.items()},
            distance=distance,
            mode=self.mode,
        )


def load_bnb_flux(mode: str = "FHC",
                  distance: float = c.FLUX_REFERENCE_DISTANCE) -> BNBFlux:
    """Read SIREN's BNB flux table as a differential flux."""

    table = np.genfromtxt(_flux_table_path(mode), names=True)
    edges = np.append(table["Elo"], table["Ehi"][-1])
    widths = np.diff(edges)
    columns = {s: table[s] / widths for s in SPECIES if s in table.dtype.names}
    return BNBFlux(edges=edges, columns=columns, distance=distance, mode=mode)


# ---------------------------------------------------------------------------
# Off-axis dependence of the flux
# ---------------------------------------------------------------------------
M_PION = 0.13957039
M_MUON = 0.1056583755
E_STAR = (M_PION**2 - M_MUON**2) / (2.0 * M_PION)
"""Neutrino energy in the pion rest frame for ``pi -> mu nu`` [GeV], 29.8 MeV."""


class OffAxisModel:
    r"""How the BNB flux changes with angle from the beam axis.

    The tabulated flux holds on axis.  Upscattering deflects the HNL by tens of
    milliradians, so neutrinos up to 100 mrad off axis feed the detector, and
    there the flux is lower and softer.  No off-axis BNB flux is public, so the
    angular dependence is modelled from two-body kinematics.

    Every neutrino is taken to come from ``pi -> mu nu``.  A pion of energy
    ``E_pi`` emits, at an angle ``alpha`` to its own direction,

    .. math::  E_\nu = \frac{E^*}{\gamma (1 - \beta\cos\alpha)}, \qquad
               \frac{dN}{d\Omega} = \frac{1}{4\pi\gamma^2 (1-\beta\cos\alpha)^2},

    with ``E* = 29.8 MeV``.  The pion directions are spread about the beam axis
    by a Gaussian of width ``pion_divergence`` per transverse direction.  The
    integral over the azimuth of the pion about the neutrino direction is done
    analytically, which leaves one integral over ``alpha`` per pion energy.  The
    pion energy spectrum is fitted (non-negative least squares) so that the
    model reproduces the tabulated flux on axis.  The model then predicts

    .. math::  R(E_\nu, \theta) = \frac{\Phi(E_\nu, \theta)}{\Phi(E_\nu, 0)},

    the factor by which an event with a neutrino at angle ``theta`` is
    reweighted (:meth:`ratio`).

    Limitations.  Kaon parents, which dominate above 2.5 GeV and reach larger
    angles, are treated as pions, so the model is too steep there.  The pion
    divergence is one number, independent of energy.  And the source is a
    point.  ``pion_divergence = 0`` gives the standard off-axis formula with
    ``E_nu < 29.8 MeV / theta``; a uniform cone (no reweighting) is the opposite
    limit.  The analysis quotes all three.
    """

    def __init__(self, pion_divergence: float = 0.02, theta_max: float = 0.2,
                 n_theta: int = 41, mode: str = "FHC", species: str = "numu",
                 n_alpha: int = 400, n_sub: int = 4):
        from scipy.optimize import nnls
        from scipy.special import i0e

        self.pion_divergence = sigma = float(pion_divergence)
        flux = load_bnb_flux(mode)
        self.edges = flux.edges
        self.table = flux.columns[species] * np.diff(flux.edges)
        self.thetas = np.linspace(0.0, theta_max, n_theta)

        # parent energies, fine enough to resolve the 50 MeV neutrino bins
        self.pion_energy = np.geomspace(M_PION * 1.02, 30.0, 500)
        d_energy = np.gradient(self.pion_energy)
        nbins = len(self.edges) - 1
        npi = len(self.pion_energy)

        # Each node of the pion spectrum is spread over ``n_sub`` energies
        # across its own interval.  With one energy per node the neutrino
        # energies alias against the 50 MeV bins and the ratio becomes noisy.
        step = np.log(self.pion_energy[1] / self.pion_energy[0])
        offsets = ((np.arange(n_sub) + 0.5) / n_sub - 0.5) * step
        gamma = (self.pion_energy[:, None] * np.exp(offsets)[None, :]).ravel() / M_PION
        beta = np.sqrt(1.0 - 1.0 / gamma**2)
        cols = np.repeat(np.arange(npi), n_sub)
        d_node = np.repeat(d_energy, n_sub) / n_sub

        def deposit(alpha, weight):
            """Bin ``weight`` (sub-energy, alpha) in neutrino energy by node."""

            doppler = gamma[:, None] * (1.0 - beta[:, None] * np.cos(alpha))
            energy = E_STAR / doppler
            weight = weight * d_node[:, None] / (4.0 * np.pi * doppler**2)
            index = np.searchsorted(self.edges, energy) - 1
            good = (index >= 0) & (index < nbins)
            matrix = np.zeros((nbins, npi))
            np.add.at(matrix, (index[good],
                               np.broadcast_to(cols[:, None], energy.shape)[good]),
                      weight[good])
            return matrix

        if sigma > 0:
            # Integrate over the angle alpha between pion and neutrino.  The
            # pion directions are Gaussian about the axis, so the azimuth about
            # the neutrino direction integrates to a Bessel function,
            #   dP = alpha dalpha / sigma^2 exp(-(theta^2 + alpha^2) / 2 sigma^2)
            #        I0(theta alpha / sigma^2),
            # in the small-angle limit.  The grid in alpha is uniform in
            # asinh(gamma alpha), which resolves the 1/gamma decay cone.
            alpha_max = 0.6
            t = (np.arange(n_alpha) + 0.5) / n_alpha * np.arcsinh(gamma * alpha_max)[:, None]
            alpha = np.sinh(t) / gamma[:, None]
            d_alpha = (np.cosh(t) / gamma[:, None]
                       * np.arcsinh(gamma * alpha_max)[:, None] / n_alpha)

            def response(theta):
                """Matrix: flux per bin at ``theta`` per unit pion spectrum."""

                density = (alpha * d_alpha / sigma**2
                           * np.exp(-(theta - alpha)**2 / (2.0 * sigma**2))
                           * i0e(theta * alpha / sigma**2))
                return deposit(alpha, 2.0 * np.pi * density)
        else:
            def response(theta):
                """Matrix: flux per bin at ``theta`` per unit pion spectrum."""

                return deposit(np.full((len(gamma), 1), theta), 1.0)

        on_axis = response(0.0)
        scale = self.table.max()
        self.pion_spectrum, _ = nnls(on_axis / scale, self.table / scale,
                                     maxiter=20000)
        self.on_axis_fit = on_axis @ self.pion_spectrum
        self.flux_by_angle = np.array(
            [response(t) @ self.pion_spectrum for t in self.thetas])

        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(self.on_axis_fit > 0,
                             self.flux_by_angle / self.on_axis_fit, 0.0)
        self._ratio = ratio                       # shape (n_theta, n_energy)

    def ratio(self, energy, theta) -> np.ndarray:
        """``Phi(E, theta) / Phi(E, 0)`` for neutrino energies [GeV], angles [rad].

        Bilinear in the bin centre and the angle.  Zero beyond ``theta_max``.
        """

        from scipy.interpolate import RegularGridInterpolator

        centers = 0.5 * (self.edges[:-1] + self.edges[1:])
        interp = RegularGridInterpolator((self.thetas, centers), self._ratio,
                                         bounds_error=False, fill_value=None)
        energy = np.clip(np.asarray(energy, dtype=float), centers[0], centers[-1])
        theta = np.asarray(theta, dtype=float)
        out = interp(np.column_stack([np.minimum(theta, self.thetas[-1]), energy]))
        return np.where(theta <= self.thetas[-1], np.maximum(out, 0.0), 0.0)

    def integrated(self, theta) -> np.ndarray:
        """Energy-integrated flux at ``theta`` relative to on axis."""

        total = self.flux_by_angle.sum(axis=1) / self.on_axis_fit.sum()
        return np.interp(theta, self.thetas, total)

    def mean_energy(self, theta) -> np.ndarray:
        """Mean neutrino energy at ``theta`` [GeV]."""

        centers = 0.5 * (self.edges[:-1] + self.edges[1:])
        mean = (self.flux_by_angle @ centers) / self.flux_by_angle.sum(axis=1)
        return np.interp(theta, self.thetas, mean)


_OFF_AXIS_CACHE = {}


def off_axis_model(pion_divergence: float = 0.02) -> OffAxisModel:
    """A cached :class:`OffAxisModel`."""

    key = round(float(pion_divergence), 6)
    if key not in _OFF_AXIS_CACHE:
        _OFF_AXIS_CACHE[key] = OffAxisModel(pion_divergence=key)
    return _OFF_AXIS_CACHE[key]
