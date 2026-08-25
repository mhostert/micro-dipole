"""Turn a SIREN event file into flat per-event arrays.

A SIREN event for this model is a two-node tree:

===========  ===================================  ==============================
interaction  process                              secondaries
===========  ===================================  ==============================
0            ``nu_mu + A -> N + A`` (upscattering) ``N4`` (5914), recoiling nucleus
1            ``N -> nu + gamma`` (decay)           ``nu_light`` (5910), ``gamma`` (22)
===========  ===================================  ==============================

The weight SIREN attaches to an event is the rate **per proton on target** for
that interaction chain to happen *anywhere along the sampled path*, including
decays that never reach the detector.  Selecting a physical signal therefore
means requiring that the decay vertex be inside the fiducial volume, which is
what :attr:`EventSet.in_fiducial` records.

The HNL survival correction
---------------------------
SIREN's weight for the secondary vertex needs one correction before it can be
used for production *outside* the detector, and it is a large one.

``Weighter::EventWeight`` multiplies in ``ProcessWeighter::PhysicalProbability``,
whose ``InteractionProbability`` term integrates the interaction depth
**between the injection bounds**.  For the HNL decay those bounds are the
fiducial volume itself (``SecondaryBoundedVertexDistribution`` clips the path to
it), so the factor SIREN applies is

.. math::   1 - e^{-\ell/\lambda},

the probability of decaying somewhere inside the detector *given that the HNL
got there*.  The survival factor from the production vertex to the detector,

.. math::   e^{-L/\lambda},

never enters.  An HNL made in the dirt 400 m upstream with a 100 m decay length
is therefore counted as though it always arrived, and the dirt and dump rates
come out too large by ``exp(+L/lambda)`` --- orders of magnitude at large
coupling.  This was verified directly: at fixed mass and coupling, the true
survival factor falls by 5.5x across the sampled range of ``L`` while SIREN's
weights show no such trend.

:func:`load` therefore multiplies every weight by ``exp(-L/lambda)`` when it is
given the model that was simulated, and records that it did so in
:attr:`EventSet.survival_applied`.  The raw SIREN weight is kept in
:attr:`EventSet.weight_siren` for comparison.  This matters only for production
outside the detector; for upscattering in the argon ``L = 0`` and the
correction is unity.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import constants as c
from .geometry import BNBGeometry, fiducial_path

HBAR_C = 1.973269804593025e-16  # metres per GeV^-1

# SIREN / DarkNews particle codes
PDG_NUMU = 14
PDG_N4 = 5914
PDG_N5 = 5915
PDG_NU_LIGHT = 5910
PDG_GAMMA = 22

PDG_HNLS = (PDG_N5, PDG_N4)
"""HNLs that can be the decaying parent, heaviest first.

In the 3+1 chain the decay is ``N4 -> nu gamma``; in the 3+2 chain it is
``N5 -> N4 gamma`` and the N4 is stable.  Searching N5 first therefore picks
the parent in both cases.
"""

C_LIGHT = 299792458.0  # m/s


def _read_hdf5(path: str):
    """Read a SIREN HDF5 event file into an awkward array."""

    import awkward as ak
    import h5py

    with h5py.File(path, "r") as handle:
        group = handle["Events"]
        form = ak.forms.from_json(group.attrs["form"])
        length = int(group.attrs["length"])
        container = {key: np.asarray(group[key]) for key in group.keys()}
        return ak.from_buffers(form, length, container)


@dataclass
class EventSet:
    """Flat, per-event arrays for the dipole-portal signal.

    Every array has one entry per generated event.  ``weight`` is in events per
    POT; multiply by the exposure to get counts.
    """

    weight: np.ndarray
    """Physical event weight [events / POT], survival-corrected.

    This is SIREN's weight times ``exp(-L/lambda)``; see the module docstring.
    """

    in_fiducial: np.ndarray
    """Whether the ``N -> nu gamma`` vertex is inside the fiducial volume."""

    region: np.ndarray
    """Production region of the upscattering vertex: dump/dirt/detector/pipe."""

    nu_energy: np.ndarray
    """Energy of the incoming muon neutrino [GeV]."""

    up_vertex: np.ndarray
    """Upscattering vertex, shape (N, 3) [m]."""

    decay_vertex: np.ndarray
    """HNL decay vertex, shape (N, 3) [m]."""

    hnl_p4: np.ndarray
    """HNL four-momentum at the decay, shape (N, 4) [GeV]."""

    photon_p4: np.ndarray
    """Photon four-momentum, shape (N, 4) [GeV]."""

    target: np.ndarray
    """Nuclear PDG code of the upscattering target."""

    weight_siren: np.ndarray | None = None
    """The raw SIREN weight, before the survival correction."""

    survival_applied: bool = False
    """Whether ``weight`` carries the ``exp(-L/lambda)`` survival factor."""

    model_tag: str = ""
    n_generated: int = 0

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

    def delay(self, baseline: float = c.TARGET_TO_UBOONE) -> np.ndarray:
        """Arrival delay of the photon relative to a beam neutrino [ns].

        ``t = 0`` is when a light-speed neutrino produced at the target reaches
        the detector origin.  The signal is late because the HNL travels at
        ``beta < 1`` between production and decay.  This is the handle
        arXiv:2501.09840 proposes for separating dump- and dirt-produced HNLs
        from the in-time beam background.
        """

        target = np.array([0.0, 0.0, -baseline])
        to_up = np.linalg.norm(self.up_vertex - target, axis=1)
        flight = self.hnl_flight
        to_det = np.linalg.norm(-self.decay_vertex, axis=1)

        beta = np.clip(self.hnl_beta, 1e-12, 1.0)
        t_signal = (to_up + flight / beta + to_det) / C_LIGHT
        t_reference = baseline / C_LIGHT
        return 1e9 * (t_signal - t_reference)

    # -- selection ---------------------------------------------------------
    def select(self, mask) -> "EventSet":
        """A new :class:`EventSet` keeping only the events where ``mask``."""

        mask = np.asarray(mask, dtype=bool)
        return EventSet(
            weight=self.weight[mask],
            in_fiducial=self.in_fiducial[mask],
            region=self.region[mask],
            nu_energy=self.nu_energy[mask],
            up_vertex=self.up_vertex[mask],
            decay_vertex=self.decay_vertex[mask],
            hnl_p4=self.hnl_p4[mask],
            photon_p4=self.photon_p4[mask],
            target=self.target[mask],
            weight_siren=(None if self.weight_siren is None
                          else self.weight_siren[mask]),
            survival_applied=self.survival_applied,
            model_tag=self.model_tag,
            n_generated=self.n_generated,
        )

    def fiducial(self) -> "EventSet":
        """Only the events whose HNL decays inside the fiducial volume."""

        return self.select(self.in_fiducial)

    def by_region(self, region: str) -> "EventSet":
        return self.select(self.region == region)

    def rate(self, pot: float = c.POT_PHOTON_SEARCH) -> float:
        """Expected number of events for the given exposure."""

        return float(np.sum(self.weight) * pot)

    def region_rates(self, pot: float = c.POT_PHOTON_SEARCH) -> dict:
        """Expected counts split by production region."""

        return {
            r: float(np.sum(self.weight[self.region == r]) * pot)
            for r in np.unique(self.region)
        }

    def __len__(self) -> int:
        return len(self.weight)


def survival_probability(up_vertex: np.ndarray, hnl_p4: np.ndarray,
                         model, inset: float = 0.0) -> np.ndarray:
    """``exp(-L/lambda)``: the HNL reaching the fiducial volume before decaying.

    ``L`` is the distance from the upscattering vertex to where the HNL enters
    the fiducial volume, and ``lambda = beta gamma hbar c / Gamma`` is its
    lab-frame decay length.  This is the factor missing from SIREN's secondary
    weight; see the module docstring.
    """

    entry, chord = fiducial_path(up_vertex, hnl_p4[:, 1:], inset=inset)

    beta_gamma = (np.linalg.norm(hnl_p4[:, 1:], axis=1)
                  / max(model.propagating_mass, 1e-12))
    lam = beta_gamma * HBAR_C / model.total_width()

    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        survive = np.exp(-np.divide(entry, lam, out=np.zeros_like(entry),
                                    where=lam > 0))
    # Rays that miss the fiducial volume contribute no signal anyway.
    return np.where(chord > 0, survive, 1.0)


def load(stem: str, geometry: BNBGeometry | None = None,
         model=None, model_tag: str = "", apply_survival: bool = True) -> EventSet:
    """Load a SIREN run written by :func:`bnb_dipole.simulate.run`.

    ``stem`` is the path stem returned by ``run`` (without the ``.hdf5``).

    Parameters
    ----------
    model:
        The :class:`~bnb_dipole.model.DipoleModel` that was simulated.  Required
        to apply the ``exp(-L/lambda)`` survival correction that SIREN's weight
        omits (see the module docstring).  Loading without it leaves the raw
        SIREN weights in place and raises a warning, because those over-count
        production outside the detector.
    apply_survival:
        Set False to keep SIREN's raw weights deliberately, for diagnostics.
    """

    import awkward as ak

    path = stem if stem.endswith(".hdf5") else stem + ".hdf5"
    data = _read_hdf5(path)

    geometry = geometry or BNBGeometry()

    weight = ak.to_numpy(data["event_weight"]).astype(float)
    n_events = len(weight)

    primary_type = ak.to_list(data["primary_type"])
    vertex = ak.to_list(data["vertex"])
    in_fid = ak.to_list(data["in_fiducial"])
    primary_momentum = ak.to_list(data["primary_momentum"])
    secondary_types = ak.to_list(data["secondary_types"])
    secondary_momenta = ak.to_list(data["secondary_momenta"])
    target_type = ak.to_list(data["target_type"])

    up_vertex = np.zeros((n_events, 3))
    decay_vertex = np.full((n_events, 3), np.nan)
    hnl_p4 = np.zeros((n_events, 4))
    photon_p4 = np.zeros((n_events, 4))
    nu_energy = np.zeros(n_events)
    target = np.zeros(n_events, dtype=np.int64)
    fiducial = np.zeros(n_events, dtype=bool)

    for i in range(n_events):
        types = primary_type[i]

        # Upscattering: the interaction whose primary is the muon neutrino.
        try:
            i_up = types.index(PDG_NUMU)
        except ValueError:
            i_up = 0
        up_vertex[i] = vertex[i][i_up]
        nu_energy[i] = primary_momentum[i][i_up][0]
        target[i] = target_type[i][i_up]

        # Decay: the interaction whose primary is the decaying HNL.
        i_dec = next((types.index(h) for h in PDG_HNLS if h in types), None)
        if i_dec is not None:
            decay_vertex[i] = vertex[i][i_dec]
            hnl_p4[i] = primary_momentum[i][i_dec]
            fiducial[i] = bool(in_fid[i][i_dec])
            for stype, smom in zip(secondary_types[i][i_dec],
                                   secondary_momenta[i][i_dec]):
                if stype == PDG_GAMMA:
                    photon_p4[i] = smom
                    break

    region = geometry.classify(up_vertex[:, 0], up_vertex[:, 1], up_vertex[:, 2])

    weight_siren = weight.copy()
    survival_applied = False
    if apply_survival:
        if model is None:
            import warnings

            warnings.warn(
                "load() was not given the simulated model, so SIREN's weights "
                "are returned uncorrected.  They omit the HNL survival factor "
                "exp(-L/lambda) and over-count production outside the "
                "detector; pass model= to fix this.",
                RuntimeWarning,
                stacklevel=2,
            )
        else:
            weight = weight * survival_probability(up_vertex, hnl_p4, model)
            survival_applied = True

    return EventSet(
        weight=weight,
        weight_siren=weight_siren,
        survival_applied=survival_applied,
        in_fiducial=fiducial,
        region=region,
        nu_energy=nu_energy,
        up_vertex=up_vertex,
        decay_vertex=decay_vertex,
        hnl_p4=hnl_p4,
        photon_p4=photon_p4,
        target=target,
        model_tag=model_tag,
        n_generated=n_events,
    )
