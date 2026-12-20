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
# The geometry is SIREN's SBN composite, ``load_detector("SBN",
# detector="MicroBooNE")``: the G4BNB beamline (BooNE_50m.gdml), the Fermilab
# site geology and the uboonecode production geometry.  The numbers below are
# read off that model and are used for plots, region labels and cross-checks.
# The simulation itself uses the SIREN model, not these constants.
#
# Detector coordinates: origin at the centre of ``volTPCActive``, z along the
# beam.  The BNB frame of G4BNB has its origin 468.55 m upstream.

TARGET_TO_UBOONE = 468.55
"""Distance from the BNB frame origin to the MicroBooNE TPC centre [m].

MICROBOONE-NOTE-1031 quotes 468.5 m.  [Dutta25] uses the rounded 470 m.
"""

TARGET_CENTER_Z_BNB = 0.3905
"""z of the centre of the beryllium target in the BNB frame [m]."""

BNB_ORIGIN_IN_DETECTOR = (-0.023, -0.019, -468.548525)
"""BNB frame origin in detector coordinates [m]."""

DECAY_PIPE_LENGTH = 50.0
"""Length of the air-filled BNB decay region [m], [BNB09]."""

DECAY_PIPE_RADIUS = 0.9144
"""Radius of the BNB decay pipe [m] (3 ft), [BNB09]."""

DUMP_Z_BNB = (50.27, 55.48)
"""z range of the 50 m absorber enclosure in the BNB frame [m].

On axis: 2.64 m steel, 0.92 m concrete, 0.05 m steel, 0.16 m air, 0.66 m steel,
then 0.59 m concrete, 3.35 m of steel in total.
"""

DUMP_HALF_WIDTH = 2.16
"""Transverse half-width of the absorber enclosure, concrete included [m].

The steel core is 3.05 m x 3.05 m.
"""

DUMP_STEEL_LENGTH = 3.35
"""On-axis depth of steel in the 50 m absorber [m]."""

DUMP_Z_START = DUMP_Z_BNB[0] + BNB_ORIGIN_IN_DETECTOR[2]
"""Upstream face of the absorber in detector coordinates [m] (-418.28 m)."""

DUMP_Z_END = DUMP_Z_BNB[1] + BNB_ORIGIN_IN_DETECTOR[2]
"""Downstream face of the absorber in detector coordinates [m] (-413.07 m)."""

# ---------------------------------------------------------------------------
# Material densities, as set in the SIREN SBN geometry
# ---------------------------------------------------------------------------
DENSITY_IRON = 7.86
"""Density of the absorber steel [g/cm^3]."""

DENSITY_DIRT = 1.9
"""Density of the glacial till between the absorber and LArTF [g/cm^3].

The last 15 m before the LArTF enclosure is MicroBooNE's own ``Dirt`` at
1.7 g/cm^3.  Earlier versions of this analysis used 2.9 g/cm^3.
"""

DENSITY_LAR = 1.4
"""Density of liquid argon in the uboonecode geometry [g/cm^3]."""

DENSITY_AIR = 1.205e-3
"""Density of air [g/cm^3]."""

DENSITY_STEEL = 7.93
"""Density of the cryostat steel [g/cm^3]."""

PROTON_VISIBILITY_THRESHOLD = 0.035
"""Proton kinetic energy above which an event is not 0p [GeV], [uB26]."""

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
FLUX_REFERENCE_DISTANCE = 541.34
"""Distance at which SIREN's tabulated BNB flux is normalised [m].

SIREN ships the MiniBooNE BNB flux prediction [BNB09], whose integral over the
FHC muon-neutrino spectrum is 5.19e-10 nu/cm^2/POT at the MiniBooNE detector,
541 m from the target.
"""

FLUX_SCALE_TO_UBOONE = (FLUX_REFERENCE_DISTANCE / TARGET_TO_UBOONE) ** 2
"""Geometric 1/r^2 rescaling of the BNB flux from MiniBooNE to MicroBooNE.

Equals 1.335.  This is a point-source approximation: the BNB neutrinos are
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
