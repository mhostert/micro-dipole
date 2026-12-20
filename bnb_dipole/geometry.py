"""The BNB beamline and MicroBooNE, as SIREN's SBN composite geometry.

The detector model is ``siren.utilities.load_detector("SBN",
detector="MicroBooNE")``.  It places three GDML sources in one frame:

* the G4BNB beamline (``BooNE_50m.gdml``): target, horn, the 50 m decay
  region, and the 50 m absorber with its concrete enclosure;
* the Fermilab site geology: glacial till at 1.9 g/cm^3 down to dolomite
  bedrock at 2.6 g/cm^3, with the atmosphere above grade;
* the uboonecode production geometry (``microboonev12_nowires.gdml``): the
  LArTF pit and its backfill, the concrete enclosure, the cryostat and the TPC.

Coordinates
-----------
Detector coordinates have their origin at the centre of ``volTPCActive`` and
``z`` along the beam.  The BNB frame origin is at ``z = -468.55 m`` and the
centre of the beryllium target at ``z = -468.16 m``.  The frames differ by a
translation only.

On-axis material budget, from the target to the TPC
---------------------------------------------------
========================  ==============  =================
region                    z (BNB) [m]     material
========================  ==============  =================
decay region              0.75 - 50.3     air
50 m absorber             50.3 - 55.5     3.35 m steel + 1.5 m concrete
glacial till              55.5 - 445.4    1.9 g/cm^3
LArTF backfill            445.4 - 460.6   1.7 g/cm^3
LArTF enclosure           460.6 - 461.1   concrete, 2.3 g/cm^3
hall                      461.1 - 462.5   air
cryostat and TPC          462.5 - 474.7   liquid argon, 1.4 g/cm^3
========================  ==============  =================

The steel core of the absorber is 3.05 m x 3.05 m in cross section.  The beam
axis runs about 8 m below grade, so neutrinos more than 8 m above the axis
travel through air.

Production regions
------------------
Events are labelled by the SIREN sector that holds the upscattering vertex
(see :func:`classify_sectors`): ``detector`` is the liquid argon inside the
cryostat, ``dump`` is the absorber enclosure, and ``dirt`` is everything else,
including the LArTF concrete, the cryostat steel and the detector hall.
"""

from __future__ import annotations

import json
import os
from dataclasses import dataclass

import numpy as np

from . import constants as c

PROFILE_PATH = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "beamline", "beamline_profile.json")
"""Cached on-axis density profile, so the plots do not need SIREN."""

NUCLEAR_TARGETS = (
    "H1", "C12", "N14", "O16", "Na23", "Mg24", "Al27", "Si28", "K39", "Ca40",
    "Cr52", "Mn55", "Fe54", "Fe56", "Fe57", "Ar40",
)
"""Isotopes given a DarkNews cross section.

The SBN geometry lists 57 isotopes.  SIREN evaluates every cross section at
every step, so the generation time is linear in this number.  These 16 carry
more than 99% of the mass of the till, the backfill, the argon and the
absorber steel.  The largest omissions are Si29 and Si30 (8% of the silicon in
the absorber concrete only) and Fe58 (0.3% of the iron).
"""

FIDUCIAL_INSET = 0.03
"""Inset of the fiducial volume from the active TPC boundary [m].

arXiv:2502.06064 counts a photon as signal if its shower starts at least 3 cm
inside the TPC boundary.
"""

DECAY_MARGIN = (0.5, 0.5, 1.0, 0.3)
"""Extension of the HNL decay box beyond the active TPC [m]: ``x`` and ``y`` on
each side, then upstream and downstream in ``z``.

HNLs that decay in the argon around the TPC send photons into the fiducial
volume.  The upstream margin is four to five conversion lengths.
"""

DUMP_SECTORS = ("FBL1", "FBL2", "FBLU", "FBCO", "FABC", "FABV")
"""SIREN sectors of the 50 m absorber: steel, concrete and the air gaps."""

DETECTOR_MATERIALS = ("LAr",)
"""Materials counted as the detector region."""


@dataclass
class BNBGeometry:
    """The SIREN SBN geometry for MicroBooNE, plus the numbers plots need."""

    detector: str = "MicroBooNE"

    fiducial_inset: float = FIDUCIAL_INSET
    """Inset of the fiducial volume from the active TPC boundary [m]."""

    name: str = "SBN_MicroBooNE"

    # -- derived ---------------------------------------------------------
    @property
    def baseline(self) -> float:
        """Distance from the target centre to the TPC centre [m]."""

        return -self.target_z

    @property
    def target_position(self) -> np.ndarray:
        """Centre of the beryllium target in detector coordinates [m]."""

        origin = np.array(c.BNB_ORIGIN_IN_DETECTOR)
        return origin + np.array([0.0, 0.0, c.TARGET_CENTER_Z_BNB])

    @property
    def target_z(self) -> float:
        return float(self.target_position[2])

    @property
    def pipe_z(self) -> tuple[float, float]:
        return (self.target_z, c.DUMP_Z_START)

    @property
    def dump_z(self) -> tuple[float, float]:
        return (c.DUMP_Z_START, c.DUMP_Z_END)

    @property
    def dirt_density(self) -> float:
        return c.DENSITY_DIRT

    @property
    def fiducial_half_widths(self) -> np.ndarray:
        return fiducial_half_widths(self.fiducial_inset)

    # -- SIREN objects -----------------------------------------------------
    def load(self):
        """The SIREN ``DetectorModel``.  Downloads the GDML files on first use."""

        import siren

        return siren.utilities.load_detector("SBN", detector=self.detector)

    def decay_volume(self):
        """The HNL decay box as a SIREN geometry, in detector coordinates."""

        from siren import geometry as _geometry
        from siren import math as _math

        center, half = decay_box()
        placement = _geometry.Placement(_math.Vector3D(*center),
                                        _math.Quaternion(0, 0, 0, 1))
        return _geometry.Box(placement, *(2.0 * half))

    def classify(self, x, y, z) -> np.ndarray:
        """Label points by production region from their position alone.

        A geometric approximation of :func:`classify_sectors`, for use when
        the SIREN sector names are not at hand.
        """

        x = np.atleast_1d(np.asarray(x, dtype=float))
        y = np.atleast_1d(np.asarray(y, dtype=float))
        z = np.atleast_1d(np.asarray(z, dtype=float))
        out = np.full(z.shape, "dirt", dtype=object)

        zd0, zd1 = self.dump_z
        in_dump = ((z >= zd0) & (z <= zd1) & (np.abs(x) <= c.DUMP_HALF_WIDTH)
                   & (np.abs(y) <= c.DUMP_HALF_WIDTH))
        out[in_dump] = "dump"
        out[(z < zd0) & (np.hypot(x, y) < 3.0)] = "pipe"
        in_cryo = (np.hypot(x, y) <= c.CRYOSTAT_RADIUS) & (
            np.abs(z) <= 0.5 * c.CRYOSTAT_LENGTH)
        out[in_cryo] = "detector"
        return out.astype(str)


def classify_sectors(sectors, materials) -> np.ndarray:
    """Production region from the SIREN sector and material of each vertex."""

    sectors = np.asarray(sectors, dtype=str)
    materials = np.asarray(materials, dtype=str)
    out = np.full(sectors.shape, "dirt", dtype=object)
    out[np.isin(sectors, DUMP_SECTORS)] = "dump"
    out[np.isin(materials, DETECTOR_MATERIALS)] = "detector"
    return out.astype(str)


REGIONS = ("detector", "dirt", "dump")
"""Physical production regions, ordered as they are plotted."""

REGION_LABELS = {
    "detector": "Detector",
    "dirt": "Dirt",
    "dump": "Dump",
    "pipe": "Decay pipe",
}


# ---------------------------------------------------------------------------
# Probing the SIREN model
# ---------------------------------------------------------------------------
class GeometryProbe:
    """Sector, material and density of the SIREN model at given points."""

    def __init__(self, detector_model):
        self.model = detector_model
        self._names = {}
        index = 0
        materials = detector_model.Materials
        while materials.HasMaterial(index):
            self._names[index] = materials.GetMaterialName(index)
            index += 1

    def at(self, x: float, y: float, z: float):
        """``(sector, material, density [g/cm^3])`` at a detector-frame point."""

        from siren import detector as _detector
        from siren import math as _math

        position = _detector.DetectorPosition(_math.Vector3D(x, y, z))
        sector = self.model.GetContainingSector(position)
        return (sector.name, self._names.get(sector.material_id, "?"),
                float(self.model.GetMassDensity(position)))

    def column(self, start, end) -> float:
        """Mass column between two detector-frame points [g/cm^2]."""

        from siren import detector as _detector
        from siren import math as _math

        return float(self.model.GetColumnDepthInCGS(
            _detector.DetectorPosition(_math.Vector3D(*start)),
            _detector.DetectorPosition(_math.Vector3D(*end))))

    def profile(self, z: np.ndarray, x: float = 0.0, y: float = 0.0):
        """Sectors, materials and densities along a line parallel to the beam."""

        rows = [self.at(x, y, float(zi)) for zi in z]
        return ([r[0] for r in rows], [r[1] for r in rows],
                np.array([r[2] for r in rows]))


def write_profile(path: str = PROFILE_PATH, step: float = 0.01) -> str:
    """Cache the on-axis material profile of the SIREN model as JSON.

    The profile is stored as segments of constant sector and material along
    the line from the target to 12 m behind the TPC centre, through the target
    centre and the TPC centre.
    """

    geom = BNBGeometry()
    probe = GeometryProbe(geom.load())
    z = np.arange(geom.target_z - 5.0, 25.0, step)
    sectors, materials, density = probe.profile(z)

    segments = []
    start = 0
    for i in range(1, len(z) + 1):
        if i == len(z) or (sectors[i], materials[i]) != (sectors[start],
                                                          materials[start]):
            segments.append({
                "z0": round(float(z[start]), 4),
                "z1": round(float(z[i - 1] + step), 4),
                "sector": sectors[start],
                "material": materials[start],
                "density": float(density[start]),
            })
            start = i
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as handle:
        json.dump({"step": step, "segments": segments}, handle, indent=1)
    return path


def load_profile(path: str = PROFILE_PATH) -> list:
    """The cached on-axis segments written by :func:`write_profile`."""

    with open(path) as handle:
        return json.load(handle)["segments"]


def density_profile(geom: BNBGeometry, z: np.ndarray) -> np.ndarray:
    """On-axis mass density [g/cm^3] along the beamline, from the cache."""

    z = np.asarray(z, dtype=float)
    rho = np.full(z.shape, np.nan)
    for seg in load_profile():
        rho[(z >= seg["z0"]) & (z < seg["z1"])] = seg["density"]
    return rho


def column_depths(segments: list | None = None) -> dict:
    """On-axis column depth [g/cm^2] by region, between target and TPC end."""

    segments = segments if segments is not None else load_profile()
    geom = BNBGeometry()
    out = {"decay region": 0.0, "absorber": 0.0, "dirt": 0.0, "detector": 0.0}
    for seg in segments:
        z0 = max(seg["z0"], geom.target_z)
        z1 = min(seg["z1"], 0.5 * c.CRYOSTAT_LENGTH)
        if z1 <= z0:
            continue
        depth = (z1 - z0) * 100.0 * seg["density"]
        if seg["sector"] in DUMP_SECTORS:
            out["absorber"] += depth
        elif seg["material"] in DETECTOR_MATERIALS:
            out["detector"] += depth
        elif z1 <= c.DUMP_Z_START:
            out["decay region"] += depth
        else:
            out["dirt"] += depth
    return out


# ---------------------------------------------------------------------------
# Ray geometry against the fiducial volume
# ---------------------------------------------------------------------------
def fiducial_half_widths(inset: float = 0.0) -> np.ndarray:
    """Half-extents of the fiducial box [m]."""

    return 0.5 * np.array(
        [c.TPC_X - 2 * inset, c.TPC_Y - 2 * inset, c.TPC_Z - 2 * inset]
    )


def decay_box() -> tuple[np.ndarray, np.ndarray]:
    """Centre and half-extents of the HNL decay box [m]."""

    mx, my, up, down = DECAY_MARGIN
    center = np.array([0.0, 0.0, 0.5 * (down - up)])
    half = fiducial_half_widths(0.0) + np.array([mx, my, 0.5 * (up + down)])
    return center, half


def decay_path(origin, direction):
    """Intersect rays with the HNL decay box.  See :func:`fiducial_path`."""

    center, half = decay_box()
    return fiducial_path(origin, direction, center=center, half=half)


def fiducial_path(origin, direction, inset: float = FIDUCIAL_INSET,
                  center=None, half=None):
    """Intersect rays with the fiducial box, or with the box ``center, half``.

    Parameters
    ----------
    origin:
        Ray starting points, shape ``(N, 3)`` [m] -- the upscattering vertices.
    direction:
        Ray directions, shape ``(N, 3)``; need not be normalised.

    Returns
    -------
    entry_distance, chord:
        Distance from ``origin`` to the entry face, and the path length inside
        the box, both in metres.  Rays that miss the box get ``chord = 0``.
        A ray starting inside the box gets ``entry_distance = 0``.

    These two numbers are what the HNL decay probability needs, and neither
    depends on the coupling, which is what makes the reweighting of
    :mod:`bnb_dipole.reweight` possible.
    """

    origin = np.atleast_2d(np.asarray(origin, dtype=float))
    direction = np.atleast_2d(np.asarray(direction, dtype=float))
    norm = np.linalg.norm(direction, axis=1, keepdims=True)
    unit = np.divide(direction, norm, out=np.zeros_like(direction), where=norm > 0)

    if half is None:
        half = fiducial_half_widths(inset)
    if center is not None:
        origin = origin - np.asarray(center, dtype=float)

    # Slab method, guarding against direction components that are exactly zero.
    with np.errstate(divide="ignore", invalid="ignore"):
        inv = 1.0 / unit
        t_lo = (-half - origin) * inv
        t_hi = (half - origin) * inv

    t_near = np.minimum(t_lo, t_hi)
    t_far = np.maximum(t_lo, t_hi)

    # A zero direction component means the ray never crosses that pair of
    # slabs: it is inside them for all t if it starts inside, otherwise never.
    parallel = unit == 0.0
    inside_slab = np.abs(origin) <= half
    t_near = np.where(parallel, np.where(inside_slab, -np.inf, np.inf), t_near)
    t_far = np.where(parallel, np.where(inside_slab, np.inf, -np.inf), t_far)

    t_enter = np.max(t_near, axis=1)
    t_exit = np.min(t_far, axis=1)

    hit = (t_exit > np.maximum(t_enter, 0.0)) & np.isfinite(t_exit)
    entry = np.where(hit, np.maximum(t_enter, 0.0), 0.0)
    chord = np.where(hit, t_exit - np.maximum(t_enter, 0.0), 0.0)
    return entry, chord
