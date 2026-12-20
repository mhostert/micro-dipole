r"""Flat per-event arrays for the dipole-portal signal.

A SIREN event for this model is a two-vertex tree:

===========  =====================================  ===========================
vertex       process                                secondaries
===========  =====================================  ===========================
0            ``nu_mu + A -> N + A`` (upscattering)  ``N4`` (5914), recoil
1            ``N -> nu + gamma`` (decay)            ``nu_light`` (5910), photon
===========  =====================================  ===========================

:func:`bnb_dipole.simulate.run` stores only the events whose HNL decays inside
the fiducial volume.  SIREN counts the others as failed attempts.

The HNL survival factor
-----------------------
SIREN's event weight contains the probability of decaying inside the fiducial
chord, ``1 - exp(-l/lambda)``, since the injection bounds of the decay are the
fiducial volume.  It does not contain the probability of surviving the
distance ``L`` from the production vertex to the volume, ``exp(-L/lambda)``.
SIREN returns that factor separately (``Weighter.GetSurvivalProbabilities``),
and :func:`load` multiplies it in:

.. math::  w = w_{\rm SIREN}\, e^{-L/\lambda}.

For upscattering inside the fiducial volume ``L = 0`` and the factor is one.
:func:`survival_probability` recomputes it from the geometry as a cross-check.

Decay kinematics
----------------
DarkNews 1.1 and SIREN sample the photon direction in the HNL rest frame from
``dGamma/dcos(theta_gamma) ~ 1 - h cos(theta_gamma)``, with ``h = +1`` for the
helicity-flipped HNL that dipole upscattering mostly produces.  No correction
is applied here.  (With DarkNews before 1.0 the sampled distribution was
mirrored, and an earlier version of this module reflected it.)
"""

from __future__ import annotations

import json
from dataclasses import dataclass, fields

import numpy as np

from . import constants as c
from .geometry import BNBGeometry, classify_sectors, decay_path

HBAR_C = 1.973269804593025e-16  # metres per GeV^-1

# SIREN / DarkNews particle codes
PDG_NUMU = 14
PDG_N4 = 5914
PDG_N5 = 5915
PDG_NU_LIGHT = 5910
PDG_GAMMA = 22
PDG_PROTON = 2212
PDG_NEUTRON = 2112

C_LIGHT = 299792458.0  # m/s
CONVERSION_LENGTH_HIGH_ENERGY = 0.179  # m, (9/7) X_0 of liquid argon

CONVERSION_FLOOR = 1e-12
"""Smallest conversion probability kept in an event weight."""

PROFILE_EDGES = np.array([0.0, 0.01, 0.03, 0.06, 0.10, 0.15, 0.20, 0.30, 0.40,
                          0.50, 0.60, 0.70, 0.80, 0.90, 1.0])
"""Cells of the HNL chord through the decay volume, as fractions of its length.
They are finer near the entry, where the decays sit at large coupling."""

PROFILE_FRACTIONS = 0.5 * (PROFILE_EDGES[1:] + PROFILE_EDGES[:-1])
M_PROTON = 0.938272


@dataclass
class EventSet:
    """Flat, per-event arrays for the dipole-portal signal.

    Every array has one entry per stored event, and every stored event has its
    decay vertex inside the decay box around the TPC.  ``weight`` is in events
    per POT and vanishes if the photon misses the fiducial volume.
    """

    weight: np.ndarray
    """Physical event weight [events / POT]: SIREN's weight times the HNL
    survival and the photon conversion probability."""

    in_fiducial: np.ndarray
    """Whether the photon can convert inside the fiducial volume (always True)."""

    region: np.ndarray
    """Production region of the upscattering vertex: dump, dirt or detector."""

    nu_energy: np.ndarray
    """Energy of the incoming muon neutrino [GeV]."""

    up_vertex: np.ndarray
    """Upscattering vertex in detector coordinates, shape (N, 3) [m]."""

    decay_vertex: np.ndarray
    """HNL decay vertex, shape (N, 3) [m]."""

    hnl_p4: np.ndarray
    """HNL four-momentum, shape (N, 4) [GeV]."""

    photon_p4: np.ndarray
    """Photon four-momentum, shape (N, 4) [GeV]."""

    target: np.ndarray
    """Nuclear PDG code of the upscattering target."""

    weight_siren: np.ndarray | None = None
    """The SIREN weight (pooled, with the flux weight), before survival."""

    flux_weight: np.ndarray | None = None
    """Off-axis flux factor ``R(E_nu, theta_nu)`` contained in the weights."""

    tau_entry: np.ndarray | None = None
    """``L / lambda`` at the simulated coupling: depth from production to the
    fiducial volume, in decay lengths."""

    tau_chord: np.ndarray | None = None
    """``l / lambda`` at the simulated coupling: depth of the fiducial chord."""

    nu_p4: np.ndarray | None = None
    """Neutrino four-momentum, shape (N, 4) [GeV]."""

    hnl_helicity: np.ndarray | None = None
    """Helicity of the HNL, +1/2 (flipped) or -1/2 (conserved)."""

    recoil_pdg: np.ndarray | None = None
    """PDG code of the recoil: the nucleus, or 2212 / 2112 for a nucleon."""

    recoil_p4: np.ndarray | None = None
    """Recoil four-momentum, shape (N, 4) [GeV]."""

    q2: np.ndarray | None = None
    """Momentum transfer squared of the upscattering [GeV^2]."""

    sector: np.ndarray | None = None
    """SIREN sector holding the upscattering vertex."""

    material: np.ndarray | None = None
    """Material at the upscattering vertex."""

    conversion: np.ndarray | None = None
    """Probability that the photon converts inside the fiducial volume, for
    the simulated decay vertex.  Contained in ``weight``."""

    conversion_scale: float = 1.0
    """Factor applied to the photon conversion length when loading."""

    conversion_profile: np.ndarray | None = None
    """Conversion probability at :data:`PROFILE_FRACTIONS` of the HNL chord
    through the decay volume, shape (N, J).  Filled on first use by
    :func:`bnb_dipole.reweight.mean_conversion`."""

    survival_applied: bool = False
    """Whether ``weight`` carries the ``exp(-L/lambda)`` survival factor."""

    model_tag: str = ""
    n_generated: int = 0
    """Number of injection attempts behind this sample."""

    # -- derived observables ----------------------------------------------
    @property
    def photon_energy(self) -> np.ndarray:
        """Photon energy [GeV]."""

        return self.photon_p4[:, 0]

    @property
    def photon_energy_mev(self) -> np.ndarray:
        return 1e3 * self.photon_p4[:, 0]

    @property
    def photon_costheta(self) -> np.ndarray:
        """Cosine of the photon angle to the beam axis."""

        p = self.photon_p4[:, 1:]
        norm = np.linalg.norm(p, axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(norm > 0, p[:, 2] / norm, 1.0)

    @property
    def hnl_energy(self) -> np.ndarray:
        return self.hnl_p4[:, 0]

    @property
    def hnl_costheta(self) -> np.ndarray:
        p = self.hnl_p4[:, 1:]
        norm = np.linalg.norm(p, axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(norm > 0, p[:, 2] / norm, 1.0)

    @property
    def hnl_mass(self) -> np.ndarray:
        m2 = self.hnl_p4[:, 0] ** 2 - np.sum(self.hnl_p4[:, 1:] ** 2, axis=1)
        return np.sqrt(np.maximum(m2, 0.0))

    @property
    def hnl_flight(self) -> np.ndarray:
        """Distance the HNL travels between production and decay [m]."""

        return np.linalg.norm(self.decay_vertex - self.up_vertex, axis=1)

    @property
    def hnl_beta(self) -> np.ndarray:
        p = np.linalg.norm(self.hnl_p4[:, 1:], axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(self.hnl_p4[:, 0] > 0, p / self.hnl_p4[:, 0], 0.0)

    @property
    def nu_angle(self) -> np.ndarray:
        """Angle of the neutrino to the beam axis [rad]."""

        axis = -BNBGeometry().target_position
        axis = axis / np.linalg.norm(axis)
        p = self.nu_p4[:, 1:]
        cos = (p @ axis) / np.linalg.norm(p, axis=1)
        return np.arccos(np.clip(cos, -1.0, 1.0))

    @property
    def scattering_angle(self) -> np.ndarray:
        """Angle between the neutrino and the HNL [rad]."""

        a, b = self.nu_p4[:, 1:], self.hnl_p4[:, 1:]
        cos = np.sum(a * b, axis=1) / (np.linalg.norm(a, axis=1)
                                       * np.linalg.norm(b, axis=1))
        return np.arccos(np.clip(cos, -1.0, 1.0))

    @property
    def photon_costheta_rest(self) -> np.ndarray:
        """Cosine of the photon angle to the HNL flight direction, in the HNL
        rest frame."""

        energy, momentum = self.hnl_p4[:, 0], self.hnl_p4[:, 1:]
        magnitude = np.linalg.norm(momentum, axis=1)
        mass = self.hnl_mass
        beta = magnitude / energy
        gamma = energy / mass
        direction = momentum / magnitude[:, None]
        parallel = np.sum(self.photon_p4[:, 1:] * direction, axis=1)
        e_star = gamma * (self.photon_p4[:, 0] - beta * parallel)
        p_star = gamma * (parallel - beta * self.photon_p4[:, 0])
        return p_star / e_star

    @property
    def recoil_kinetic_energy(self) -> np.ndarray:
        """Kinetic energy of the recoil [GeV]."""

        p = np.linalg.norm(self.recoil_p4[:, 1:], axis=1)
        mass2 = np.maximum(self.recoil_p4[:, 0] ** 2 - p**2, 0.0)
        return self.recoil_p4[:, 0] - np.sqrt(mass2)

    @property
    def visible_proton(self) -> np.ndarray:
        """Upscattering in the argon that knocks out a proton above threshold.

        Such an event has a reconstructable proton at the vertex and belongs to
        the 1gammaNp sample, not to 1gamma0p.  The threshold is 35 MeV of
        kinetic energy, and the vertex has to be inside the active volume.  The
        proton is taken as free: no final-state interactions and no correction
        for the distance between the upscattering and the photon conversion.
        """

        from .geometry import fiducial_half_widths

        active = np.all(np.abs(self.up_vertex) < fiducial_half_widths(), axis=1)
        return (active & (self.region == "detector")
                & (self.recoil_pdg == PDG_PROTON)
                & (self.recoil_kinetic_energy > c.PROTON_VISIBILITY_THRESHOLD))

    def delay(self, baseline: float | None = None) -> np.ndarray:
        """Arrival delay of the photon relative to a beam neutrino [ns].

        The reference is a light-speed particle that travels straight from the
        target to the decay vertex.  The signal is late because the HNL travels
        at ``beta < 1`` between production and decay, and because the path
        through the upscattering vertex is longer.  This is the handle
        arXiv:2501.09840 proposes for separating dump- and dirt-produced HNLs
        from the in-time beam background.  ``baseline`` is unused and kept for
        backward compatibility.
        """

        target = BNBGeometry().target_position
        to_up = np.linalg.norm(self.up_vertex - target, axis=1)
        flight = self.hnl_flight
        direct = np.linalg.norm(self.decay_vertex - target, axis=1)

        beta = np.clip(self.hnl_beta, 1e-12, 1.0)
        return 1e9 * (to_up + flight / beta - direct) / C_LIGHT

    # -- selection ---------------------------------------------------------
    def select(self, mask) -> "EventSet":
        """A new :class:`EventSet` keeping only the events where ``mask``."""

        mask = np.asarray(mask, dtype=bool)
        kwargs = {}
        for f in fields(self):
            value = getattr(self, f.name)
            if isinstance(value, np.ndarray):
                value = value[mask]
            kwargs[f.name] = value
        return EventSet(**kwargs)

    def fiducial(self) -> "EventSet":
        """Only the events whose HNL decays inside the fiducial volume."""

        return self.select(self.in_fiducial)

    def by_region(self, region: str) -> "EventSet":
        return self.select(self.region == region)

    def rate(self, pot: float = c.POT_PHOTON_SEARCH) -> float:
        """Expected number of events for the given exposure."""

        return float(np.sum(self.weight) * pot)

    def rate_error(self, pot: float = c.POT_PHOTON_SEARCH) -> float:
        """Monte Carlo uncertainty on :meth:`rate`."""

        return float(np.sqrt(np.sum(self.weight**2)) * pot)

    def region_rates(self, pot: float = c.POT_PHOTON_SEARCH) -> dict:
        """Expected counts split by production region."""

        return {
            r: float(np.sum(self.weight[self.region == r]) * pot)
            for r in np.unique(self.region)
        }

    def __len__(self) -> int:
        return len(self.weight)


def concatenate(sets: list) -> EventSet:
    """Concatenate samples of disjoint processes.  Weights are not rescaled."""

    sets = [s for s in sets if len(s) > 0]
    if not sets:
        raise ValueError("nothing to concatenate")
    kwargs = {}
    for f in fields(EventSet):
        values = [getattr(s, f.name) for s in sets]
        if isinstance(values[0], np.ndarray):
            kwargs[f.name] = np.concatenate(values, axis=0)
        elif f.name == "n_generated":
            kwargs[f.name] = sum(values)
        else:
            kwargs[f.name] = values[0]
    return EventSet(**kwargs)


def mirror_photon(events: EventSet) -> EventSet:
    """The same events with ``cos(theta*) -> -cos(theta*)`` in the HNL rest frame.

    The photon is rebuilt about the HNL flight direction, so no statistics are
    lost.  Used to build a Majorana sample and to show what the sign of the
    decay asymmetry is worth.
    """

    energy, momentum = events.hnl_p4[:, 0], events.hnl_p4[:, 1:]
    magnitude = np.linalg.norm(momentum, axis=1)
    mass = events.hnl_mass
    beta, gamma = magnitude / energy, energy / mass
    direction = momentum / magnitude[:, None]

    photon = events.photon_p4
    parallel = np.sum(photon[:, 1:] * direction, axis=1)
    perpendicular = photon[:, 1:] - parallel[:, None] * direction
    energy_cm = gamma * (photon[:, 0] - beta * parallel)
    parallel_cm = -gamma * (parallel - beta * photon[:, 0])      # the mirror

    energy_lab = gamma * (energy_cm + beta * parallel_cm)
    parallel_lab = gamma * (parallel_cm + beta * energy_cm)

    out = events.select(np.ones(len(events), dtype=bool))
    out.photon_p4 = np.column_stack(
        [energy_lab, parallel_lab[:, None] * direction + perpendicular])
    return out


def majorana_from_dirac(events: EventSet) -> EventSet:
    """A Majorana sample built from a Dirac one, at the same coupling.

    The upscattering cross section is the same for the two.  A Majorana HNL
    decays to ``nu gamma`` and ``nubar gamma`` with opposite asymmetries, so its
    photon is isotropic in the rest frame: an equal mixture of the Dirac
    distribution and its mirror.  Each event therefore enters twice, as
    simulated and mirrored, with half its weight.

    The Majorana width is twice the Dirac one.  The returned sample keeps the
    Dirac optical depths, so reweight it with a Dirac reference and a Majorana
    target: :func:`bnb_dipole.reweight.reweight` applies the width ratio.
    """

    half = events.select(np.ones(len(events), dtype=bool))
    half.weight = 0.5 * half.weight
    if half.weight_siren is not None:
        half.weight_siren = 0.5 * half.weight_siren
    both = concatenate([half, mirror_photon(half)])
    both.n_generated = events.n_generated
    return both


def survival_probability(up_vertex: np.ndarray, hnl_p4: np.ndarray,
                         model, inset: float = 0.0) -> np.ndarray:
    """``exp(-L/lambda)`` from the geometry, as a cross-check of SIREN's value.

    ``L`` is the distance from the upscattering vertex to where the HNL enters
    the fiducial volume, and ``lambda = beta gamma hbar c / Gamma`` is its
    lab-frame decay length.
    """

    entry, chord = decay_path(up_vertex, hnl_p4[:, 1:])
    beta_gamma = (np.linalg.norm(hnl_p4[:, 1:], axis=1)
                  / max(model.propagating_mass, 1e-12))
    lam = beta_gamma * HBAR_C / model.total_width()
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        survive = np.exp(-np.divide(entry, lam, out=np.zeros_like(entry),
                                    where=lam > 0))
    return np.where(chord > 0, survive, 1.0)


def conversion_length(energy) -> np.ndarray:
    """Mean free path of a photon in liquid argon [m], for energy in GeV.

    ``(9/7) X_0 = 17.9 cm`` at high energy, with ``X_0 = 19.55 g/cm^2`` and
    1.4 g/cm^3.  The factor ``1 + 0.1/sqrt(E/GeV)`` is our approximation to the
    fall of the pair-production cross section towards low energy.  It gives
    24 cm at 100 MeV and 31 cm at 20 MeV.
    """

    energy = np.maximum(np.asarray(energy, dtype=float), 1e-3)
    return CONVERSION_LENGTH_HIGH_ENERGY * (1.0 + 0.1 / np.sqrt(energy))


def conversion_probability(column, chord, energy, scale: float = 1.0) -> np.ndarray:
    """Probability that a photon converts inside the fiducial volume.

    ``column`` is the mass between the decay and the volume along the photon
    direction [g/cm^2], zero for a decay inside it, and ``chord`` the path
    through the volume [m].  We assume every material attenuates like argon
    per unit mass.  ``scale`` multiplies the conversion length.
    """

    lam = scale * conversion_length(energy)
    depth_in = np.asarray(column, dtype=float) / (100.0 * c.DENSITY_LAR * lam)
    return np.exp(-depth_in) * -np.expm1(-np.asarray(chord, dtype=float) / lam)


def _as_list(stems) -> list:
    if isinstance(stems, str):
        return [stems]
    if isinstance(stems, dict):
        return [v for value in stems.values() for v in _as_list(value)]
    return list(stems)


def read_meta(stem: str) -> dict:
    """The run metadata stored by :func:`bnb_dipole.simulate.run`."""

    path = stem if stem.endswith(".npz") else stem + ".npz"
    with np.load(path, allow_pickle=False) as data:
        return json.loads(str(data["meta"]))


def solid_angle(cone_angle: float) -> float:
    """Solid angle of a cone of the given half-angle [sr]."""

    return 2.0 * np.pi * (1.0 - np.cos(cone_angle))


def load(stems, geometry: BNBGeometry | None = None, model=None,
         model_tag: str = "", apply_survival: bool = True,
         flux_model="default", conversion_scale: float = 1.0) -> EventSet:
    """Load and pool SIREN runs written by :func:`bnb_dipole.simulate.run`.

    Parameters
    ----------
    stems:
        One path stem or several, all of the same model.  Runs may differ in
        seed and in the half-angle of the neutrino cone.  They are pooled as
        SIREN pools several injectors: an event at neutrino angle ``theta``
        generated by run ``j`` gets

        .. math::  w = \frac{w_j N_j / \\Delta\\Omega_j}
                   {\\sum_{i:\\,\theta < \theta_i} N_i / \\Delta\\Omega_i},

        with ``N_i`` the attempts and ``DeltaOmega_i`` the cone solid angle of
        run ``i``.  For equal cones this is ``w_j N_j / sum_i N_i``.  Narrow
        cones then supply the statistics near the axis, where most of the rate
        is, and wide cones the tail.
    model:
        The model that was simulated.  Unused by the loader, which takes the
        survival factor from SIREN, and kept so callers can pass it uniformly.
    apply_survival:
        Set False to keep SIREN's raw weights, for diagnostics.
    conversion_scale:
        Multiplies the photon conversion length, for systematic studies.
    flux_model:
        Off-axis dependence of the neutrino flux, applied as a weight
        ``R(E_nu, theta_nu)``.  ``"default"`` is
        :func:`bnb_dipole.flux.off_axis_model` with a 20 mrad pion divergence.
        A number sets the divergence in radians.  ``None`` or ``"uniform"``
        keeps the on-axis flux over the whole cone.
    """

    paths = [s if s.endswith(".npz") else s + ".npz" for s in _as_list(stems)]
    chunks, attempts, cones = [], [], []
    for path in paths:
        with np.load(path, allow_pickle=False) as data:
            chunks.append({k: data[k] for k in data.files if k != "meta"})
            attempts.append(int(data["attempts"]))
            cones.append(float(json.loads(str(data["meta"]))["cone_angle"]))
    attempts = np.array(attempts, dtype=float)
    cones = np.array(cones)
    density = attempts / solid_angle(cones)       # attempts per steradian

    def cat(key):
        return np.concatenate([ch[key] for ch in chunks], axis=0)

    nu_p4 = cat("nu_p4")
    axis = -BNBGeometry().target_position
    axis = axis / np.linalg.norm(axis)
    cos = (nu_p4[:, 1:] @ axis) / np.linalg.norm(nu_p4[:, 1:], axis=1)
    theta = np.arccos(np.clip(cos, -1.0, 1.0))

    own = np.concatenate([np.full(len(ch["weight_siren"]), density[j])
                          for j, ch in enumerate(chunks)])
    # a small tolerance keeps an event inside the cone that generated it
    pooled = np.sum(density[None, :] * (theta[:, None] < cones[None, :] * (1 + 1e-9)),
                    axis=1)
    weight_siren = cat("weight_siren") * own / pooled

    if flux_model in (None, "uniform"):
        flux_weight = np.ones(len(theta))
    else:
        from .flux import off_axis_model

        divergence = 0.02 if flux_model == "default" else float(flux_model)
        flux_weight = off_axis_model(divergence).ratio(nu_p4[:, 0], theta)
    weight_siren = weight_siren * flux_weight

    survival = cat("survival")
    decay_probability = cat("decay_probability")

    with np.errstate(divide="ignore"):
        tau_entry = -np.log(survival)
        tau_chord = -np.log1p(-decay_probability)

    photon_p4 = cat("photon_p4")
    if "photon_column" in chunks[0]:
        conversion = conversion_probability(
            cat("photon_column"), cat("photon_fv_chord"), photon_p4[:, 0],
            scale=conversion_scale)
    else:
        # files written before the photon was followed to the fiducial volume
        conversion = np.ones(len(weight_siren))

    # A floor keeps the weight of an event whose simulated decay vertex cannot
    # reach the fiducial volume.  The reweighting replaces this conversion by
    # its average over the decay position, which is nonzero for other vertices
    # on the same chord.
    conversion = np.maximum(conversion, CONVERSION_FLOOR)
    weight = weight_siren * conversion
    if apply_survival:
        weight = weight * survival
    sector, material = cat("sector"), cat("material")

    return EventSet(
        weight=weight,
        weight_siren=weight_siren,
        flux_weight=flux_weight,
        conversion=conversion,
        conversion_scale=float(conversion_scale),
        survival_applied=bool(apply_survival),
        tau_entry=tau_entry,
        tau_chord=tau_chord,
        in_fiducial=np.ones(len(weight), dtype=bool),
        region=classify_sectors(sector, material),
        nu_energy=nu_p4[:, 0],
        nu_p4=nu_p4,
        up_vertex=cat("up_vertex"),
        decay_vertex=cat("decay_vertex"),
        hnl_p4=cat("hnl_p4"),
        hnl_helicity=cat("hnl_helicity"),
        photon_p4=photon_p4,
        target=cat("target"),
        recoil_pdg=cat("recoil_pdg"),
        recoil_p4=cat("recoil_p4"),
        q2=cat("q2"),
        sector=sector,
        material=material,
        model_tag=model_tag,
        n_generated=int(attempts.sum()),
    )
