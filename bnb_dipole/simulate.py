"""Drive SIREN to simulate dipole-portal HNLs on the BNB at MicroBooNE.

Geometry
--------
SIREN's SBN composite (:mod:`bnb_dipole.geometry`): the G4BNB beamline, the
Fermilab site geology and the uboonecode MicroBooNE geometry.  One injection
populates the absorber, the dirt and the detector with their true materials.

Neutrino source
---------------
The neutrinos leave a point at the centre of the beryllium target, uniformly
within a cone of half-angle ``cone_angle`` about the beam axis, with the
MiniBooNE flux spectrum at every angle.  SIREN's
``PointSourcePositionDistribution`` samples the upscattering vertex along each
ray in proportion to the interaction depth, so the 1/r^2 dilution of the flux
and the material each ray crosses follow from the geometry.

The number of neutrinos in the cone per POT is

.. math::  N_\\nu = \\Phi_{\\rm MB}\\, R_{\\rm MB}^2\\, \\Delta\\Omega,

with ``Phi_MB`` the tabulated flux at MiniBooNE, ``R_MB = 540.95 m`` the
distance from the target centre to the MiniBooNE tank, and
``DeltaOmega = 2 pi (1 - cos(cone_angle))``.

Two approximations enter, both stated in the write-up.  The flux per solid
angle and its spectrum are taken to be those on axis over the whole cone,
whereas the true BNB flux falls and softens off axis.  And the neutrinos are
produced along the 50 m decay region, not at a point.  The first is tested by
varying ``cone_angle`` and by reweighting in the neutrino angle
(:func:`bnb_dipole.events.EventSet.nu_angle`).

HNL decay and photon conversion
-------------------------------
SIREN places the decay inside a box around the TPC
(``SecondaryBoundedVertexDistribution``).  The box is the active volume
extended by ``geometry.DECAY_MARGIN``, since HNLs that decay in the argon
around the TPC send photons into it.  An HNL whose ray misses the box is a
failed attempt, which SIREN counts in the weight normalisation.

The photon is not tracked.  Each event stores the distance from the decay to
the fiducial volume along the photon direction, the mass column on the way,
and the chord through the volume.  The probability that the photon converts
inside the fiducial volume follows from these at load time
(:func:`bnb_dipole.events.conversion_probability`).  The fiducial volume is
the active TPC inset by 3 cm, as in arXiv:2502.06064.

SIREN's event weight carries the probability of decaying inside the chord
through the decay box, but not the probability of surviving from the
production point to the box.  That factor is read from ``Weighter.GetSurvivalProbabilities`` and
stored next to the weight (see :mod:`bnb_dipole.events`).

Cross-section tables
--------------------
The DarkNews cross sections are read from interpolation tables that depend on
the HNL mass only.  They are filled once per mass and shared read-only by all
seeds, cones, and couplings (:mod:`bnb_dipole.tables`).

Output
------
One ``.npz`` file per run, holding flat arrays for the successful events and
the number of attempts.  Runs of the same model with different seeds are
independent and are pooled by :func:`bnb_dipole.events.load`.
"""

from __future__ import annotations

import json
import os
import tempfile
import time
from dataclasses import dataclass, field

import numpy as np

from . import constants as c
from . import tables
from .geometry import (DECAY_MARGIN, NUCLEAR_TARGETS, BNBGeometry,
                       GeometryProbe, fiducial_path)
from .model import DipoleModel

PDG_PROTON = 2212
PDG_NEUTRON = 2112
PDG_GAMMA = 22
PDG_HNLS = (5915, 5914)


def _siren():
    """Import SIREN lazily so that the rest of the package imports without it."""

    import siren  # noqa: F401
    from siren.SIREN_Controller import SIREN_Controller

    return siren, SIREN_Controller


def flux_reference_distance(geometry: BNBGeometry | None = None) -> float:
    """Distance from the target centre to the MiniBooNE tank centre [m]."""

    return c.FLUX_REFERENCE_DISTANCE - c.TARGET_CENTER_Z_BNB


@dataclass
class SimulationConfig:
    """Everything that defines one SIREN run."""

    model: DipoleModel
    geometry: BNBGeometry = field(default_factory=BNBGeometry)

    n_attempts: int = 200000
    """Number of injection attempts.  About 1% yield an event."""

    seed: int = 0

    cone_angle: float = 0.04
    """Half-angle of the neutrino cone about the beam axis [rad]."""

    max_distance: float = 480.0
    """Length of each neutrino ray from the target [m].

    Reaches 6 m past the downstream face of the active volume.
    """

    energy_max: float = 10.0
    """Upper edge of the tabulated BNB flux [GeV]."""

    beam_mode: str = "FHC_numu"
    """Tag passed to SIREN's BNB flux loader."""

    nuclear_targets: tuple = NUCLEAR_TARGETS
    """Isotopes given a DarkNews cross section."""

    include_nelastic: bool | None = None
    """Scattering on bound neutrons.  ``None`` switches it on above 250 MeV.

    Through the neutron magnetic moment it is below 2% of the coherent rate for
    light HNLs and 10 to 40% of it at 470 MeV, where the coherent cross section
    is cut off by the nuclear form factor.
    """

    helicity_conserving: bool = True
    """Keep the helicity-conserving upscattering channel.

    The dipole operator flips chirality, so this channel is suppressed by
    ``(m_N / E)^2``: 1e-4 of the rate at 50 MeV and about 15% at 470 MeV.
    """

    @property
    def nelastic(self) -> bool:
        if self.include_nelastic is None:
            return self.model.propagating_mass >= 0.25
        return bool(self.include_nelastic)

    def darknews_kwargs(self) -> dict:
        kwargs = dict(self.model.darknews_kwargs())
        kwargs["noHC"] = not self.helicity_conserving
        kwargs["include_nelastic"] = self.nelastic
        return kwargs

    @property
    def tag(self) -> str:
        m = self.model
        parts = [f"m{m.m4:.4g}"]
        if hasattr(m, "delta"):
            parts += [f"D{m.delta:.4g}", f"d5{m.d_mu5:.4g}", f"d45{m.d_45:.4g}"]
        else:
            parts.append(f"d{m.d_mu:.4g}")
        parts += [m.hnl_type, f"c{1e3 * self.cone_angle:.0f}mrad",
                  f"n{self.n_attempts}", f"s{self.seed}"]
        return "_".join(parts)

    def to_dict(self) -> dict:
        return {
            "model": self.model.to_dict(),
            "n_attempts": self.n_attempts,
            "seed": self.seed,
            "cone_angle": self.cone_angle,
            "max_distance": self.max_distance,
            "beam_mode": self.beam_mode,
            "nuclear_targets": list(self.nuclear_targets),
            "include_nelastic": self.nelastic,
            "helicity_conserving": self.helicity_conserving,
            "fiducial_inset": self.geometry.fiducial_inset,
        }


def build_controller(config: SimulationConfig, table_dir: str,
                     verbose: bool = True):
    """A ``SIREN_Controller`` ready to generate events for ``config``."""

    siren, SIREN_Controller = _siren()
    from siren import distributions as dist
    from siren import math as smath

    geometry = config.geometry
    detector_model = geometry.load()
    controller = SIREN_Controller(config.n_attempts,
                                  detector_model=detector_model,
                                  seed=config.seed)
    # A pre-built model has no densities file to read the fiducial volume from.
    controller.fid_vol = geometry.decay_volume()

    # Restrict the DarkNews cross sections to the isotopes that matter.
    all_targets = controller.GetDetectorModelTargets

    def trimmed_targets():
        targets, names = all_targets()
        return targets, [n for n in names if n in config.nuclear_targets]

    controller.GetDetectorModelTargets = trimmed_targets

    primary_type = siren.dataclasses.Particle.ParticleType.NuMu
    controller.InputDarkNewsModel(primary_type, table_dir,
                                  **config.darknews_kwargs())

    injection, physical = {}, {}

    # Energy: the tabulated BNB flux, sampled above threshold.
    physical["energy"] = siren.utilities.load_flux(
        "BNB", tag=config.beam_mode, physically_normalized=True)
    injection["energy"] = siren.utilities.load_flux(
        "BNB", tag=config.beam_mode,
        min_energy=config.model.propagating_mass, max_energy=config.energy_max,
        physically_normalized=False)

    # Direction: uniform in a cone from the target towards the TPC centre.
    target = smath.Vector3D(*geometry.target_position)
    # The axis must be a unit vector: siren.distributions.Cone builds its
    # rotation from the vector as given, so an unnormalised axis tilts the
    # sampled cone away from the one its density is evaluated on, and events
    # near the edge then have zero generation density.
    unit = -geometry.target_position / np.linalg.norm(geometry.target_position)
    axis = smath.Vector3D(*unit)
    cone = dist.Cone(axis, config.cone_angle)
    injection["direction"] = cone
    physical["direction"] = cone

    # Normalisation: neutrinos per POT inside the cone.  The flux table is in
    # nu / m^2 / GeV / POT at MiniBooNE.
    solid_angle = 2.0 * np.pi * (1.0 - np.cos(config.cone_angle))
    physical["normalization"] = dist.NormalizationConstant(
        flux_reference_distance(geometry) ** 2 * solid_angle)

    # Position: along each ray from the target, by interaction depth.
    injection["position"] = dist.PointSourcePositionDistribution(
        target, config.max_distance)

    controller.SetProcesses(primary_type, injection, physical)
    controller.Initialize()

    # Follow the HNL that propagates (N5 in the 3+2 chain) and nothing else.
    particle = siren.dataclasses.Particle.ParticleType
    hnl_type = particle.N5 if hasattr(config.model, "delta") else particle.N4

    def stop(tree, datum, i):
        return datum.record.signature.secondary_types[i] != hnl_type

    controller.SetInjectorStoppingCondition(stop)
    if verbose:
        print(f"[bnb-dipole] {config.model.describe()}", flush=True)
        print(f"[bnb-dipole] {len(controller.DN_processes.cross_sections)} "
              f"cross sections, {len(controller.DN_processes.decays)} decays, "
              f"tables in {table_dir}", flush=True)
    return controller


def extract(controller, probe: GeometryProbe) -> dict:
    """Flatten the generated events into arrays.

    Per event: the raw SIREN weight, the HNL survival probability to the
    fiducial volume, the decay probability inside it, and the kinematics of the
    upscattering and of the decay.
    """

    weighter = controller.weighter
    rows = {k: [] for k in (
        "weight_siren", "survival", "decay_probability", "nu_p4", "up_vertex",
        "target", "recoil_pdg", "recoil_p4", "q2", "hnl_p4", "hnl_helicity",
        "decay_vertex", "photon_p4", "daughter_p4", "sector", "material",
        "photon_fv_entry", "photon_fv_chord", "photon_column")}

    unweightable = []
    misses = 0
    for event in controller.events:
        if len(event.tree) < 2:
            continue
        try:
            event_weight = weighter.EventWeight(event)
        except Exception as error:      # siren.utilities.WeightCalculationError
            # SIREN could not evaluate the generation density of an event it
            # generated.  Count it and keep its diagnosis.
            if len(unweightable) < 5:
                try:
                    detail = str(weighter.EventWeightWithBreakdown(event))
                except Exception as inner:
                    detail = repr(inner)
                unweightable.append(f"{error}\n{detail}")
            else:
                unweightable.append("")
            continue
        up = event.tree[0].record
        decay = next((d.record for d in event.tree
                      if int(d.record.signature.primary_type) in PDG_HNLS), None)
        if decay is None:
            continue
        index = [int(d.record.signature.primary_type) in PDG_HNLS
                 for d in event.tree].index(True)

        survival = list(weighter.GetSurvivalProbabilities(event))
        interaction = list(weighter.GetInteractionProbabilities(event))

        recoil_pdg, recoil_p4 = 0, np.zeros(4)
        for stype, smom in zip(up.signature.secondary_types,
                               up.secondary_momenta):
            if int(stype) not in PDG_HNLS:
                recoil_pdg, recoil_p4 = int(stype), np.array(smom, dtype=float)

        photon, daughter = np.zeros(4), np.zeros(4)
        for stype, smom in zip(decay.signature.secondary_types,
                               decay.secondary_momenta):
            if int(stype) == PDG_GAMMA:
                photon = np.array(smom, dtype=float)
            else:
                daughter = np.array(smom, dtype=float)

        vertex = np.array(up.interaction_vertex, dtype=float)
        sector, material, _ = probe.at(*vertex)

        # The photon ray against the fiducial volume: distance to it, chord
        # through it, and the mass it crosses on the way.  A photon that
        # misses the volume has zero chord, and so zero conversion probability.
        decay_vertex = np.array(decay.interaction_vertex, dtype=float)
        norm = np.linalg.norm(photon[1:])
        direction = photon[1:] / max(norm, 1e-300)
        entry, chord = fiducial_path(decay_vertex, direction)
        entry, chord = float(entry[0]), float(chord[0])
        if chord <= 0:
            misses += 1
        column = (probe.column(decay_vertex, decay_vertex + entry * direction)
                  if entry > 0 and chord > 0 else 0.0)

        rows["weight_siren"].append(event_weight)
        rows["survival"].append(survival[index])
        rows["decay_probability"].append(interaction[index])
        rows["nu_p4"].append(np.array(up.primary_momentum, dtype=float))
        rows["up_vertex"].append(vertex)
        rows["target"].append(int(up.signature.target_type))
        rows["recoil_pdg"].append(recoil_pdg)
        rows["recoil_p4"].append(recoil_p4)
        rows["q2"].append(float(dict(up.interaction_parameters).get("Q2", np.nan)))
        rows["hnl_p4"].append(np.array(decay.primary_momentum, dtype=float))
        rows["hnl_helicity"].append(float(decay.primary_helicity))
        rows["decay_vertex"].append(decay_vertex)
        rows["photon_fv_entry"].append(entry)
        rows["photon_fv_chord"].append(chord)
        rows["photon_column"].append(column)
        rows["photon_p4"].append(photon)
        rows["daughter_p4"].append(daughter)
        rows["sector"].append(sector)
        rows["material"].append(material)

    shapes = {"nu_p4": (0, 4), "up_vertex": (0, 3), "recoil_p4": (0, 4),
              "hnl_p4": (0, 4), "decay_vertex": (0, 3), "photon_p4": (0, 4),
              "daughter_p4": (0, 4)}
    out = {}
    for key, values in rows.items():
        if key in ("sector", "material"):
            out[key] = np.array(values, dtype=str)
        elif not values and key in shapes:
            out[key] = np.zeros(shapes[key])
        else:
            out[key] = np.array(values)
    out["_unweightable"] = unweightable
    out["_photon_misses"] = misses
    return out


def ensure_tables(config: SimulationConfig, table_dir: str,
                  verbose: bool = True) -> str:
    """The frozen cross-section tables of ``config``, built if missing.

    Returns their directory, ``<table_dir>/<masses and channels>``.  The tables
    are filled in a scratch directory and renamed into place, so parallel
    callers never read a partial set.  See :mod:`bnb_dipole.tables`.
    """

    final = os.path.join(table_dir, tables.key(config))
    if os.path.isfile(os.path.join(final, tables.MANIFEST)):
        return final
    os.makedirs(table_dir, exist_ok=True)
    t0 = time.time()
    with tempfile.TemporaryDirectory(dir=table_dir, prefix=".build_") as scratch:
        build = os.path.join(scratch, "tables")
        controller = build_controller(config, build, verbose=False)
        tables.fill_and_save(controller, config)
        try:
            os.rename(build, final)
        except OSError:
            # another process finished the same tables first
            if not os.path.isfile(os.path.join(final, tables.MANIFEST)):
                raise
    if verbose:
        print(f"[bnb-dipole] filled the cross-section tables in "
              f"{(time.time() - t0) / 60:.1f} min -> {final}", flush=True)
    return final


def run(config: SimulationConfig, outdir: str, table_dir: str | None = None,
        overwrite: bool = False, verbose: bool = True) -> str:
    """Run one SIREN injection and write ``<outdir>/<tag>.npz``.

    Returns the path stem (without ``.npz``).  An existing file is reused
    unless ``overwrite`` is set.
    """

    os.makedirs(outdir, exist_ok=True)
    stem = os.path.join(outdir, config.tag)
    if os.path.exists(stem + ".npz") and not overwrite:
        if verbose:
            print(f"[bnb-dipole] reusing existing {stem}.npz", flush=True)
        return stem

    shared = ensure_tables(config, table_dir or os.path.join(outdir, "darknews_tables"),
                           verbose=verbose)

    # SIREN wants a table directory of its own.  It stays empty: the tables
    # come from the shared, frozen set, and nothing is written back.
    with tempfile.TemporaryDirectory() as scratch:
        controller = build_controller(config, os.path.join(scratch, "tables"),
                                      verbose=verbose)
    scales = tables.attach(controller, shared, config)
    # GenerateEvents saves and pickles the tables on exit.  They are frozen.
    controller.DN_processes.SaveCrossSectionTables = lambda **kwargs: None

    t0 = time.time()
    controller.GenerateEvents(fill_tables_at_exit=False, verbose=False)
    attempts = int(controller.injector.InjectionAttempts())
    failed = int(controller.injector.FailedEvents())
    elapsed = time.time() - t0

    failures = {}
    for key, value in controller.injector.GetFailureLedger().entries().items():
        failures[f"depth{key[0]}_{str(key[2]).split('.')[-1].split(':')[0]}"] = int(value[0])

    arrays = extract(controller, GeometryProbe(controller.detector_model))
    unweightable = arrays.pop("_unweightable")
    photon_misses = arrays.pop("_photon_misses")
    meta = dict(config.to_dict(), attempts=attempts, failed=failed,
                failures=failures, seconds=elapsed, tables=shared,
                table_scale=sorted(set(scales.values())),
                direct_evaluations=tables.direct_evaluations(controller),
                n_unweightable=len(unweightable),
                photon_misses_fiducial=photon_misses,
                decay_margin=list(DECAY_MARGIN),
                unweightable=[u for u in unweightable if u][:5])
    if unweightable and verbose:
        print(f"[bnb-dipole] WARNING: {len(unweightable)} events could not be "
              f"weighted and were dropped", flush=True)
    np.savez_compressed(stem + ".npz", attempts=attempts,
                        meta=json.dumps(meta), **arrays)
    if verbose:
        print(f"[bnb-dipole] {attempts} attempts, {attempts - failed} events "
              f"in {elapsed / 60:.1f} min -> {stem}.npz", flush=True)
    return stem


def run_seeds(model, outdir: str, n_attempts: int, seeds, **kwargs) -> list:
    """Run the same model with several seeds in sequence; returns the stems."""

    run_kwargs = {k: kwargs.pop(k) for k in ("table_dir", "overwrite", "verbose")
                  if k in kwargs}
    stems = []
    for seed in seeds:
        config = SimulationConfig(model=model, n_attempts=n_attempts,
                                  seed=seed, **kwargs)
        stems.append(run(config, outdir, **run_kwargs))
    return stems
