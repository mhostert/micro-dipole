"""bnb-dipole: dipole-portal HNLs on the Booster Neutrino Beam at MicroBooNE.

Simulates neutrino upscattering into a heavy neutral lepton with a transition
magnetic moment, in the BNB iron absorber, in the dirt along the beamline and
in the MicroBooNE detector itself, using SIREN for the transport and weighting
and DarkNews for the cross sections and decay.  The resulting single-photon
prediction is confronted with the MicroBooNE inclusive single-photon search
(HEPData ins2878293).

Beamline layout and the dump/dirt/detector decomposition follow
Dutta, Goswami, Karthikeyan and Kelly, JHEP 05 (2025) 240, arXiv:2501.09840.
"""

from . import (  # noqa: F401
    analysis,
    constants,
    events,
    flux,
    geometry,
    hepdata,
    limits,
    model,
    paths,
    plotting,
    response,
    reweight,
    simulate,
    stats,
    tables,
    two_state,
)
from .model import BENCHMARKS, DipoleModel  # noqa: F401

__version__ = "0.2.0"
__all__ = [
    "analysis", "constants", "events", "flux", "geometry", "hepdata",
    "limits", "model", "paths", "plotting", "response", "reweight", "simulate",
    "stats", "tables", "two_state", "__version__",
    "DipoleModel", "BENCHMARKS",
]
