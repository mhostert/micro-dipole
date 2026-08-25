"""Drive SIREN to simulate dipole-portal HNLs on the BNB at MicroBooNE.

The whole beamline --- decay pipe, iron absorber, dirt and detector --- is a
single SIREN detector model, so one injection run populates every production
region at once and the relative normalisation between them is handled by
SIREN's own weighting rather than by hand.  Events are labelled by production
region afterwards (see :func:`bnb_dipole.events.load`).
"""

from __future__ import annotations

import json
import os
import time
from dataclasses import dataclass, field, replace

import numpy as np

from . import constants as c
from .geometry import BNBGeometry
from .model import DipoleModel


def _siren():
    """Import SIREN lazily so that the rest of the package imports without it."""

    import siren  # noqa: F401
    from siren.SIREN_Controller import SIREN_Controller

    from .compat import patch_darknews_interpolation

    patch_darknews_interpolation()

    return siren, SIREN_Controller


def make_controller(events_to_inject, detector_file, material_file, seed=0):
    """A :class:`SIREN_Controller` built from explicit geometry files.

    ``SIREN_Controller`` normally looks its detector model up by experiment
    name inside the installed package's resource directory.  We keep our BNB
    geometry in this repository instead, so this subclass takes the two file
    paths directly and leaves everything else untouched.
    """

    siren, SIREN_Controller = _siren()
    from siren import detector as _detector
    from siren import injection as _injection
    from siren import utilities as _utilities

    class _FileController(SIREN_Controller):
        def __init__(self, n_events, det_file, mat_file, seed=0):
            self.global_start = time.time()
            self.detector_file = det_file
            self.material_file = mat_file
            self.random = _utilities.SIREN_random(seed)
            self.events_to_inject = n_events
            self.experiment = os.path.basename(det_file)
            self.events = []

            self.detector_model = _detector.DetectorModel()
            self.detector_model.LoadMaterialModel(mat_file)
            self.detector_model.LoadDetectorModel(det_file)

            self.primary_injection_process = _injection.PrimaryInjectionProcess()
            self.primary_physical_process = _injection.PhysicalProcess()
            self.secondary_injection_processes = []
            self.secondary_physical_processes = []

            self.fid_vol = self.GetFiducialVolume()

        def GetFiducialVolume(self):
            fiducial_line = None
            detector_line = None
            with open(self.detector_file) as handle:
                for line in handle:
                    data = line.split()
                    if not data:
                        continue
                    if data[0] == "fiducial":
                        fiducial_line = line
                    elif data[0] == "detector":
                        detector_line = line
            if fiducial_line is None or detector_line is None:
                return None
            return _detector.DetectorModel.ParseFiducialVolume(
                fiducial_line, detector_line
            )

    return _FileController(events_to_inject, detector_file, material_file, seed)


def resolve_table_dir(base: str, model: DipoleModel) -> str:
    """A DarkNews table directory whose stored model args match ``model``.

    SIREN refuses to reuse a table directory unless the ``model_parameters.json``
    inside it compares **exactly equal** to the requested model arguments::

        assert self.models.model_args_dict == _model_args_dict

    But the directory name only carries three significant digits of the
    coupling (``Dipole_M8.00e-02_mu5.07e-07``), so two couplings that differ in
    the fourth digit -- say a value re-derived after a formula change, or one
    copied by hand from a printout -- land on the same directory and abort the
    run with a bare ``AssertionError`` several minutes in.

    This walks to the first directory that either does not exist yet or holds
    exactly matching arguments, appending ``__1``, ``__2``, ... as needed.
    """

    requested = model.darknews_kwargs()

    for index in range(100):
        path = base if index == 0 else f"{base}__{index}"
        params = os.path.join(path, "model_parameters.json")
        if not os.path.isdir(path) or not os.path.isfile(params):
            return path
        with open(params) as handle:
            stored = json.load(handle)
        # Compare on whatever DarkNews chose to record, so this works for the
        # 3+1 keys and the extra 3+2 ones (m5, mu_tr_mu5, mu_tr_45) alike.
        if all(k in requested and requested[k] == v for k, v in stored.items()):
            return path
    raise RuntimeError(
        f"could not find a free DarkNews table directory next to {base}"
    )


@dataclass
class SimulationConfig:
    """Everything that defines one SIREN run."""

    model: DipoleModel
    geometry: BNBGeometry = field(default_factory=BNBGeometry)

    n_events: int = 20000
    """Number of injected events."""

    seed: int = 0

    decay_range_multiplier: float = 1e9
    """How many HNL decay lengths upstream of the detector to sample.

    SIREN truncates the upscattering path at ``multiplier x`` the lab-frame
    decay length, capped at the target distance.  SIREN's own examples use 3,
    which drops the ``exp(-3) = 5%`` of production further upstream than that.

    The default here is deliberately enormous so that the cap always binds and
    **the whole 470 m beamline is sampled whatever the coupling**.  Two things
    follow.  Nothing is truncated, so the rate is unbiased at any mass; and,
    more usefully, the same run can be reweighted to any coupling in either
    direction (see :mod:`bnb_dipole.reweight`), because no part of the
    production region was left unsampled.  The price is statistical: at large
    couplings only the small fraction of events produced inside the detector
    survives reweighting, which is what the region-isolating companion runs in
    :func:`run_regions` are for.
    """

    endcap_length: float = 7.0
    """Half-length of the sampling tube around the detector [m].

    Must cover the downstream half of the TPC (5.2 m) plus a margin.
    """

    energy_max: float = 10.0
    """Upper edge of the tabulated BNB flux [GeV]."""

    rescale_flux_to_uboone: bool = True
    """Apply the 1/r^2 rescaling from the MiniBooNE flux normalisation."""

    beam_mode: str = "FHC_numu"
    """Tag passed to SIREN's BNB flux calculator."""

    # ------------------------------------------------------------------
    @property
    def tag(self) -> str:
        m = self.model
        g = self.geometry
        parts = [f"m{m.m4:.4g}"]
        if hasattr(m, "delta"):
            parts += [f"D{m.delta:.4g}", f"d5{m.d_mu5:.4g}", f"d45{m.d_45:.4g}"]
        else:
            parts.append(f"d{m.d_mu:.4g}")
        parts += [
            m.hnl_type,
            f"n{self.n_events}",
            f"s{self.seed}",
        ]
        if not g.include_dump:
            parts.append("nodump")
        if not g.include_dirt:
            parts.append("nodirt")
        return "_".join(parts)


def run(config: SimulationConfig, outdir: str, table_dir: str | None = None,
        overwrite: bool = False, verbose: bool = True):
    """Run one SIREN injection and write the events to ``outdir``.

    Returns the path stem of the output files (``<stem>.hdf5`` etc.).  If the
    HDF5 file already exists and ``overwrite`` is False, the run is skipped.
    """

    siren, _ = _siren()

    os.makedirs(outdir, exist_ok=True)
    stem = os.path.join(outdir, config.tag)
    if os.path.exists(stem + ".hdf5") and not overwrite:
        if verbose:
            print(f"[bnb-dipole] reusing existing {stem}.hdf5")
        return stem

    geom_dir = os.path.join(outdir, "geometry")
    det_file, mat_file = config.geometry.write(geom_dir)

    controller = make_controller(config.n_events, det_file, mat_file, config.seed)

    primary_type = siren.dataclasses.Particle.ParticleType.NuMu

    if table_dir is None:
        table_dir = os.path.join(outdir, "darknews_tables")
    table_dir = resolve_table_dir(
        os.path.join(table_dir, config.model.tag), config.model
    )

    if verbose:
        print(f"[bnb-dipole] {config.model.describe()}")
        print(f"[bnb-dipole] DarkNews tables: {table_dir}")

    controller.InputDarkNewsModel(
        primary_type, table_dir, **config.model.darknews_kwargs()
    )

    injection_dists = {}
    physical_dists = {}

    # -- energy: the tabulated BNB flux ---------------------------------
    flux_file = siren.utilities.get_tabulated_flux_file("BNB", config.beam_mode)
    physical_dists["energy"] = siren.distributions.TabulatedFluxDistribution(
        flux_file, True
    )
    # Sample only above the upscattering threshold, and do not physically
    # normalise the *injection* distribution.
    injection_dists["energy"] = siren.distributions.TabulatedFluxDistribution(
        config.model.propagating_mass, config.energy_max, flux_file, False
    )

    # -- flux normalisation ---------------------------------------------
    # SIREN's BNB table is normalised at the MiniBooNE detector, 541 m from the
    # target.  MicroBooNE sits at 470 m, so the flux there is larger by
    # (541/470)^2 = 1.326.
    if config.rescale_flux_to_uboone:
        physical_dists["flux_norm"] = siren.distributions.NormalizationConstant(
            c.FLUX_SCALE_TO_UBOONE
        )

    # -- direction: the BNB is on axis ----------------------------------
    direction = siren.distributions.FixedDirection(
        siren.math.Vector3D(0.0, 0.0, 1.0)
    )
    injection_dists["direction"] = direction
    physical_dists["direction"] = direction

    # -- position: sample the upscattering vertex along the beamline ----
    decay_range = siren.distributions.DecayRangeFunction(
        config.model.propagating_mass,
        controller.DN_min_decay_width,
        config.decay_range_multiplier,
        config.geometry.baseline,
    )
    injection_dists["position"] = siren.distributions.RangePositionDistribution(
        config.geometry.beam_tube_radius,
        config.endcap_length,
        decay_range,
        set(controller.GetDetectorModelTargets()[0]),
    )

    controller.SetProcesses(primary_type, injection_dists, physical_dists)
    controller.Initialize()

    # Follow the HNL that this model actually produces and stop at everything
    # else.  The 3+1 chain makes an N4 and we follow that; the 3+2 chain makes
    # an N5, which then decays to N4 + gamma, so there we follow N5 and stop at
    # the N4 (which is stable).  Following the wrong one silently yields events
    # with no decay at all.
    hnl_type = (siren.dataclasses.Particle.ParticleType.N5
                if getattr(config.model, "delta", None) is not None
                else siren.dataclasses.Particle.ParticleType.N4)

    def stop(datum, i):
        secondary_type = datum.record.signature.secondary_types[i]
        return secondary_type != hnl_type

    controller.SetInjectorStoppingCondition(stop)
    if verbose:
        print(f"[bnb-dipole] following {hnl_type} through its decay")

    t0 = time.time()
    controller.GenerateEvents(fill_tables_at_exit=False)
    if verbose:
        print(f"\n[bnb-dipole] generated in {time.time() - t0:.1f} s")

    # HDF5 rather than parquet: awkward 2.7 cannot read its own parquet
    # back through pyarrow >= 21 (PyExtensionType was removed), whereas the
    # HDF5 path is plain ak.to_buffers and round-trips fine.
    controller.SaveEvents(stem, fill_tables_at_exit=False, hdf5=True, parquet=False)
    if verbose:
        print(f"\n[bnb-dipole] wrote {stem}.hdf5")

    return stem


def run_regions(model: DipoleModel, outdir: str, n_full: int = 30000,
                n_dump: int = 8000, n_detector: int = 8000,
                geometry: BNBGeometry | None = None, seed: int = 0,
                table_dir: str | None = None, overwrite: bool = False,
                verbose: bool = True, **kwargs):
    """Run the simulations one mass point needs, and return their path stems.

    Sampling the full beamline spends statistics in proportion to column depth,
    and the beamline dirt carries about 96% of it.  That is exactly right for
    the dirt, but it leaves only ~2.6% of the events in the absorber and ~1.3%
    inside the detector -- and those are the two regions that dominate the
    signal at large coupling and large mass.

    So each mass point is simulated three times, with the material *outside*
    the region of interest replaced by air:

    ``full``
        the complete geometry, used for the **dirt** contribution;
    ``dump``
        dirt replaced by air, so almost every event upscatters in the iron,
        used for the **dump** contribution;
    ``detector``
        dirt and absorber both replaced by air, used for the **detector**
        contribution.

    Splicing these together is exact, not an approximation.  Upscattering is
    rare enough that the neutrino flux is unattenuated in every case, so the
    flux arriving at a given region does not depend on what lies upstream of
    it; and once the HNL exists, the material it flies through is irrelevant,
    since it only decays.  Each run therefore measures its own region's rate
    correctly, and the regions are disjoint.
    :func:`bnb_dipole.analysis.region_consistency` checks this against the
    full-geometry run, which measures all three at once with poorer precision.
    """

    geometry = geometry or BNBGeometry()

    variants = {
        "full": (geometry, n_full, seed),
        "dump": (
            replace(geometry, include_dirt=False, include_dump=True),
            n_dump,
            seed + 1,
        ),
        "detector": (
            replace(geometry, include_dirt=False, include_dump=False),
            n_detector,
            seed + 2,
        ),
    }

    stems = {}
    for key, (geom, n_events, run_seed) in variants.items():
        cfg = SimulationConfig(
            model=model, geometry=geom, n_events=n_events, seed=run_seed, **kwargs
        )
        stems[key] = run(
            cfg, outdir=outdir, table_dir=table_dir, overwrite=overwrite,
            verbose=verbose,
        )
    return stems
