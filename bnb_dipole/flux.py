"""The tabulated BNB flux that SIREN uses, for plotting and cross-checks.

SIREN ships the MiniBooNE BNB flux prediction (Phys. Rev. D 79 (2009) 072002)
as counts per 50 MeV bin per cm^2 per POT at the MiniBooNE detector, 541 m from
the target.  The integral over the FHC muon-neutrino spectrum is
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
    """Locate SIREN's BNB flux table."""

    from siren import utilities

    flux_dir = utilities.get_tabulated_flux_model_path("BNB")
    path = os.path.join(flux_dir, f"BNB_{mode}.dat")
    if not os.path.exists(path):
        raise FileNotFoundError(f"BNB flux table not found at {path}")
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
