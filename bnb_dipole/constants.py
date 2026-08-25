"""Beamline, detector and exposure constants for BNB + MicroBooNE.

Sources
-------
[Dutta25]  B. Dutta, D. Goswami, A. Karthikeyan, K. J. Kelly,
           "Dirt/Detector/Dump: Complementary BSM production at Short-Baseline
           Neutrino Facilities", JHEP 05 (2025) 240, arXiv:2501.09840.
           Table 1 and Sec. II supply the dump dimensions, the detector
           dimensions/mass, the baseline and the POT.
[uB17]     MicroBooNE Collaboration, JINST 12 (2017) P02017 -- TPC and cryostat
           dimensions.
[BNB09]    MiniBooNE Collaboration, Phys. Rev. D 79 (2009) 072002 -- BNB flux
           prediction and beamline layout (50 m decay region).
[uB26]     MicroBooNE Collaboration, "Inclusive Search for Anomalous
           Single-Photon Production in MicroBooNE",
           Phys. Rev. Lett. 136 (2026) 181806, arXiv:2502.06064.
           HEPData record ins2878293.  Supplies the exposure of the photon
           search we compare against.

All lengths are in metres, all energies in GeV, all densities in g/cm^3
unless the name says otherwise.
"""

from __future__ import annotations

# ---------------------------------------------------------------------------
# Beamline layout
# ---------------------------------------------------------------------------
# Longitudinal axis: z points along the beam.  The origin of the SIREN detector
# model is placed at the centre of the MicroBooNE active TPC, so the BNB target
# sits at negative z.

TARGET_TO_UBOONE = 470.0
"""Distance from the BNB beryllium target to MicroBooNE [m], [Dutta25] Tab. 1.

The MicroBooNE collaboration more often quotes 468.5 m; 470 m is used here so
that the geometry matches the reference we are reproducing.
"""

DECAY_PIPE_LENGTH = 50.0
"""Length of the air-filled BNB decay region [m], [BNB09]."""

DECAY_PIPE_RADIUS = 0.9144
"""Radius of the BNB decay pipe [m] (3 ft), [BNB09]."""

DUMP_LENGTH = 4.21
"""Longitudinal depth of the BNB iron absorber [m], [Dutta25] Sec. II."""

DUMP_WIDTH = 4.0
"""Transverse size of the BNB iron absorber [m], [Dutta25] Sec. II."""

DUMP_Z_START = -TARGET_TO_UBOONE + DECAY_PIPE_LENGTH
"""Upstream face of the dump, in detector coordinates [m] (= -420 m)."""

DUMP_Z_END = DUMP_Z_START + DUMP_LENGTH
"""Downstream face of the dump, in detector coordinates [m] (= -415.79 m)."""

# ---------------------------------------------------------------------------
# Material densities
# ---------------------------------------------------------------------------
DENSITY_IRON = 7.874
"""Density of the iron absorber [g/cm^3]."""

DENSITY_DIRT = 2.9
"""Density of the dirt/rock along the beamline [g/cm^3].

This is the value used by SIREN's own ``ROCK`` medium in its MiniBooNE detector
model, which makes the dirt contribution here directly comparable with SIREN's
shipped BNB example.  Fermilab surface soil is lighter (~2.0 g/cm^3); the dirt
event rate scales close to linearly with this number, so it is exposed as a
parameter of :func:`bnb_dipole.geometry.build_detector_model`.
"""

DENSITY_LAR = 1.3836
"""Density of liquid argon at MicroBooNE cryostat conditions [g/cm^3]."""

DENSITY_AIR = 1.225e-3
"""Density of air [g/cm^3]."""

DENSITY_STEEL = 7.85
"""Density of the cryostat steel [g/cm^3]."""

# ---------------------------------------------------------------------------
# MicroBooNE detector
# ---------------------------------------------------------------------------
TPC_X = 2.5635
"""Active TPC extent along the drift (x) direction [m], [uB17]."""

TPC_Y = 2.33
"""Active TPC extent along the vertical (y) direction [m], [uB17]."""

TPC_Z = 10.368
"""Active TPC extent along the beam (z) direction [m], [uB17]."""

CRYOSTAT_RADIUS = 1.905
"""Outer radius of the MicroBooNE cryostat [m], [uB17]."""

CRYOSTAT_LENGTH = 12.2
"""Length of the MicroBooNE cryostat along the beam [m], [uB17]."""

CRYOSTAT_STEEL_THICKNESS = 0.02
"""Effective thickness of the cryostat steel wall [m]."""

HALL_HALF_X = 6.0
HALL_HALF_Y = 6.0
HALL_HALF_Z = 9.0
"""Half-extents of the (air-filled) MicroBooNE detector hall [m]."""

ACTIVE_MASS_TONNE = TPC_X * TPC_Y * TPC_Z * DENSITY_LAR
"""Active liquid-argon mass [tonne] implied by the TPC dimensions (85.7 t)."""

# ---------------------------------------------------------------------------
# Exposure
# ---------------------------------------------------------------------------
POT_PHOTON_SEARCH = 6.34e20
"""Protons on target of the MicroBooNE single-photon search [uB26].

Runs 1-3, February 2016 to July 2018.  This is the exposure of the data set we
compare the transition-magnetic-moment prediction against.
"""

POT_DUTTA25 = 6.6e20
"""POT assumed for MicroBooNE in [Dutta25] Tab. 1, for cross-checks."""

# ---------------------------------------------------------------------------
# BNB flux
# ---------------------------------------------------------------------------
FLUX_REFERENCE_DISTANCE = 541.0
"""Distance at which SIREN's tabulated BNB flux is normalised [m].

SIREN ships the MiniBooNE BNB flux prediction [BNB09], whose integral over the
FHC muon-neutrino spectrum is 5.19e-10 nu/cm^2/POT at the MiniBooNE detector,
541 m from the target.
"""

FLUX_SCALE_TO_UBOONE = (FLUX_REFERENCE_DISTANCE / TARGET_TO_UBOONE) ** 2
"""Geometric 1/r^2 rescaling of the BNB flux from MiniBooNE to MicroBooNE.

Equals 1.326.  This is a point-source approximation: the BNB neutrinos are
produced along a 50 m decay pipe rather than at a point, so the true ratio is
slightly smaller.
"""

# ---------------------------------------------------------------------------
# Benchmarks
# ---------------------------------------------------------------------------
BENCHMARK_ENERGY_FIT = (0.47, 1.25e-6)
"""(m_N [GeV], d_mu [GeV^-1]) fitting the MiniBooNE excess energy spectrum.

From Ref. [Dutta25] Eq. (11), originally Vergani et al., PRD 104 (2021) 095005.
"""

BENCHMARK_ANGLE_FIT = (0.08, 1.7e-7)
"""(m_N [GeV], d_mu [GeV^-1]) fitting the MiniBooNE excess angular spectrum."""
