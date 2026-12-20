"""Read the MicroBooNE single-photon search from HEPData record ins2878293.

Reference
---------
MicroBooNE Collaboration, "Inclusive Search for Anomalous Single-Photon
Production in MicroBooNE", Phys. Rev. Lett. 136 (2026) 181806,
arXiv:2502.06064, HEPData record `ins2878293
<https://www.hepdata.net/record/ins2878293>`_ (DOI 10.17182/hepdata.158440).

The tables are cached as JSON under ``data/hepdata`` in this repository, so the
analysis runs offline.  :func:`download` refreshes them.

The search has two samples.  ``1gammaXp`` is the inclusive single-photon
selection; ``1gamma0p`` requires no reconstructed proton above 35 MeV of
kinetic energy and is where the collaboration reports an excess of
``93 +- 22(stat) +- 35(syst)`` events below 600 MeV, just above 2 sigma.  The
zero-proton sample is the one a dipole-portal HNL populates: the HNL decays to
a single photon with no hadronic activity at all.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
from dataclasses import dataclass

import numpy as np

RECORD_ID = "ins2878293"
RECID = 158440
VERSION = 1

DATA_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data", "hepdata"
)

TABLE_IDS = {
    "1_gamma_Xp_Shower_Energy": 1770652,
    "1_gamma_Xp_Shower_Energy_Constrained_Covariance_Matrix": 1770653,
    "1_gamma_Xp_Shower_Energy_Unconstrained_Covariance_Matrix": 1770654,
    "1_gamma_Xp_Shower_Angle": 1770655,
    "1_gamma_Xp_Shower_Angle_Constrained_Covariance_Matrix": 1770656,
    "1_gamma_Xp_Shower_Angle_Unconstrained_Covariance_Matrix": 1770657,
    "1_gamma_Xp_Number_of_Protons": 1770658,
    "1_gamma_0p_Shower_Energy": 1770659,
    "1_gamma_0p_Shower_Energy_Constrained_Covariance_Matrix": 1770660,
    "1_gamma_0p_Shower_Energy_Unconstrained_Covariance_Matrix": 1770661,
    "1_gamma_0p_Shower_Energy_LEE_Model": 1770662,
    "1_gamma_0p_Shower_Energy_LEE_Model_Constrained_Covariance": 1770663,
    "1_gamma_0p_Shower_Energy_LEE_Model_Unconstrained_Covariance": 1770664,
    "1_gamma_0p_Shower_Backwards_Projected_Distance": 1770665,
    "1_gamma_0p_Shower_Angle": 1770666,
    "1_gamma_0p_Shower_Angle_Constrained_Covariance_Matrix": 1770667,
    "1_gamma_0p_Shower_Angle_Unconstrained_Covariance_Matrix": 1770668,
    "1_gamma_Xp_2D_Efficiency": 1770669,
    "1_gamma_0p_2D_Efficiency": 1770670,
}


def download(directory: str = DATA_DIR, overwrite: bool = False) -> list[str]:
    """Refresh the cached HEPData tables.

    HEPData sits behind Cloudflare, which rejects ``urllib``'s user agent, so
    this shells out to ``curl``.  Returns the list of files written.
    """

    os.makedirs(directory, exist_ok=True)
    written = []
    for name, table_id in TABLE_IDS.items():
        path = os.path.join(directory, f"{name}.json")
        if os.path.exists(path) and not overwrite:
            continue
        url = f"https://www.hepdata.net/record/data/{RECID}/{table_id}/{VERSION}"
        subprocess.run(["curl", "-sSL", url, "-o", path], check=True)
        written.append(path)
    return written


def _load_raw(name: str, directory: str = DATA_DIR) -> dict:
    path = os.path.join(directory, f"{name}.json")
    if not os.path.exists(path):
        raise FileNotFoundError(
            f"{path} not found; run bnb_dipole.hepdata.download() first"
        )
    with open(path) as handle:
        return json.load(handle)


def _values(entry) -> float:
    return float(entry["value"])


@dataclass
class Spectrum:
    """A binned data/prediction table from the search."""

    name: str
    description: str
    edges: np.ndarray
    """Bin edges, length ``nbins + 1``."""

    columns: dict
    """Column name -> array of bin contents."""

    errors: dict
    """Column name -> (nbins, 2) array of (minus, plus) uncertainties."""

    @property
    def centers(self) -> np.ndarray:
        return 0.5 * (self.edges[:-1] + self.edges[1:])

    @property
    def widths(self) -> np.ndarray:
        return np.diff(self.edges)

    @property
    def nbins(self) -> int:
        return len(self.edges) - 1

    def column(self, pattern: str) -> np.ndarray:
        """Fetch a column by a substring of its header."""

        for key, value in self.columns.items():
            if pattern.lower() in key.lower():
                return value
        raise KeyError(f"no column matching {pattern!r} in {list(self.columns)}")

    @property
    def data(self) -> np.ndarray:
        return self.column("Data")

    @property
    def constrained(self) -> np.ndarray:
        """Total constrained prediction, i.e. after the sideband constraint."""

        return self.column("Total Constrained Prediction")

    @property
    def unconstrained(self) -> np.ndarray:
        return self.column("Total Unconstrained Prediction")


def load_spectrum(name: str, directory: str = DATA_DIR) -> Spectrum:
    """Load a 1D data table."""

    raw = _load_raw(name, directory)
    headers = [h["name"] for h in raw["headers"]]

    edges = []
    for row in raw["values"]:
        x = row["x"][0]
        edges.append((float(x["low"]), float(x["high"])))
    edge_array = np.array([e[0] for e in edges] + [edges[-1][1]], dtype=float)

    # The first header names the independent variable.
    column_names = headers[1:]
    columns = {name: [] for name in column_names}
    errors = {name: [] for name in column_names}

    for row in raw["values"]:
        for i, key in enumerate(column_names):
            entry = row["y"][i]
            columns[key].append(float(entry["value"]))
            err = entry.get("errors") or []
            if err and "asymerror" in err[0]:
                lo = abs(float(err[0]["asymerror"]["minus"]))
                hi = abs(float(err[0]["asymerror"]["plus"]))
            elif err and "symerror" in err[0]:
                lo = hi = abs(float(err[0]["symerror"]))
            else:
                lo = hi = 0.0
            errors[key].append((lo, hi))

    return Spectrum(
        name=name,
        description=raw["description"],
        edges=edge_array,
        columns={k: np.array(v, dtype=float) for k, v in columns.items()},
        errors={k: np.array(v, dtype=float) for k, v in errors.items()},
    )


def load_covariance(name: str, directory: str = DATA_DIR) -> np.ndarray:
    """Load a covariance matrix table as a dense square array."""

    raw = _load_raw(name, directory)
    rows, cols, vals = [], [], []
    for row in raw["values"]:
        cols.append(int(float(row["x"][0]["value"])))
        rows.append(int(float(row["x"][1]["value"])))
        vals.append(float(row["y"][0]["value"]))
    n = max(max(rows), max(cols)) + 1
    matrix = np.zeros((n, n))
    matrix[np.array(rows), np.array(cols)] = np.array(vals)
    return matrix


@dataclass
class Efficiency2D:
    """The published 2D selection efficiency in true photon energy and angle."""

    energy_edges: np.ndarray
    """Bin edges in true shower energy [MeV]."""

    costheta_edges: np.ndarray
    """Bin edges in true shower cos(theta)."""

    values: np.ndarray
    """Efficiency, shape ``(n_energy, n_costheta)``; NaN where undefined."""

    def evaluate(self, energy_mev, costheta, fill: str = "edge") -> np.ndarray:
        """Look the efficiency up for arrays of true energy and angle.

        The published grid covers 150-1250 MeV and the full cos(theta) range.
        ``fill="edge"`` clamps energies outside the grid onto the nearest
        populated bin, which matters because a dipole-portal HNL puts photons
        both below 150 MeV and above 1250 MeV.  ``fill="zero"`` instead drops
        them, which brackets the effect from the other side.  Bins the
        collaboration could not measure (NaN, no generated events) fall back to
        the nearest populated bin at the same energy.
        """

        energy_mev = np.atleast_1d(np.asarray(energy_mev, dtype=float))
        costheta = np.atleast_1d(np.asarray(costheta, dtype=float))

        ie = np.digitize(energy_mev, self.energy_edges) - 1
        ic = np.digitize(costheta, self.costheta_edges) - 1

        out_of_range = (
            (ie < 0)
            | (ie >= self.values.shape[0])
            | (ic < 0)
            | (ic >= self.values.shape[1])
        )

        ie_c = np.clip(ie, 0, self.values.shape[0] - 1)
        ic_c = np.clip(ic, 0, self.values.shape[1] - 1)

        eff = self.values[ie_c, ic_c]

        # Fall back along the angle axis when the collaboration's grid has a
        # hole (no generated events there).
        bad = ~np.isfinite(eff)
        if np.any(bad):
            filled = self._nearest_valid()
            eff = np.where(bad, filled[ie_c, ic_c], eff)

        if fill == "zero":
            eff = np.where(out_of_range, 0.0, eff)
        return np.nan_to_num(eff, nan=0.0)

    def _nearest_valid(self) -> np.ndarray:
        """Fill NaN cells from the nearest valid cell in the same energy row."""

        filled = self.values.copy()
        for i in range(filled.shape[0]):
            row = filled[i]
            good = np.where(np.isfinite(row))[0]
            if good.size == 0:
                # No valid angle bin at this energy: use the whole-grid mean.
                filled[i] = np.nanmean(self.values)
                continue
            idx = np.arange(row.size)
            nearest = good[np.argmin(np.abs(idx[:, None] - good[None, :]), axis=1)]
            filled[i] = np.where(np.isfinite(row), row, row[nearest])
        return filled


def load_efficiency(name: str = "1_gamma_0p_2D_Efficiency",
                    directory: str = DATA_DIR) -> Efficiency2D:
    """Load a 2D efficiency table.

    HEPData stores the two independent variables as *bin lower edges*, so the
    upper edge of the last bin is inferred from the constant bin width.
    """

    raw = _load_raw(name, directory)

    e_low, c_low, vals = [], [], []
    for row in raw["values"]:
        e_low.append(float(row["x"][0]["value"]))
        c_low.append(float(row["x"][1]["value"]))
        vals.append(float(row["y"][0]["value"]))

    e_unique = np.unique(e_low)
    c_unique = np.unique(c_low)

    grid = np.full((e_unique.size, c_unique.size), np.nan)
    e_index = {v: i for i, v in enumerate(e_unique)}
    c_index = {v: i for i, v in enumerate(c_unique)}
    for e, ct, v in zip(e_low, c_low, vals):
        grid[e_index[e], c_index[ct]] = v

    def edges_from_lower(lower: np.ndarray) -> np.ndarray:
        width = np.diff(lower)
        return np.append(lower, lower[-1] + width[-1])

    return Efficiency2D(
        energy_edges=edges_from_lower(e_unique),
        costheta_edges=edges_from_lower(c_unique),
        values=grid,
    )


# ---------------------------------------------------------------------------
# Convenience accessors for the analysis
# ---------------------------------------------------------------------------
def photon_search(directory: str = DATA_DIR, binning: str = "fine") -> dict:
    """Everything the 1gamma0p shower-energy analysis needs, in one dict.

    Two binnings of the same data are released, and the choice matters a great
    deal for a signal whose photons run to a GeV and beyond.

    ``binning="fine"`` (the default) uses the table published alongside the LEE
    model: twelve bins, 100 MeV wide from 150 to 1250 MeV, plus a 1250-3000 MeV
    overflow.  Two things recommend it.  Its bin edges **coincide exactly with
    the published 2D efficiency grid**, so no efficiency has to be
    extrapolated; and it resolves the shape of the signal instead of burying it.

    ``binning="coarse"`` uses the seven-bin table of Fig. 4: 100 MeV bins from
    0 to 600 MeV and then a single 600-3000 MeV bin.  That last bin is 2400 MeV
    wide and swallows 44-74% of a dipole-portal signal, so it alone drives the
    exclusion while contributing almost nothing to the shape discrimination.
    It does, however, cover 0-150 MeV, which the fine binning discards.

    Both are kept so the notebook can show the limit is not an artefact of
    either choice.
    """

    if binning == "fine":
        spectrum = load_spectrum("1_gamma_0p_Shower_Energy_LEE_Model", directory)
        return {
            "spectrum": spectrum,
            "binning": "fine",
            "background_column": "Total Constrained Prediction (no LEE model)",
            "covariance_constrained": load_covariance(
                "1_gamma_0p_Shower_Energy_LEE_Model_Constrained_Covariance",
                directory,
            ),
            "covariance_unconstrained": load_covariance(
                "1_gamma_0p_Shower_Energy_LEE_Model_Unconstrained_Covariance",
                directory,
            ),
            "efficiency": load_efficiency("1_gamma_0p_2D_Efficiency", directory),
        }
    elif binning == "coarse":
        spectrum = load_spectrum("1_gamma_0p_Shower_Energy", directory)
        return {
            "spectrum": spectrum,
            "binning": "coarse",
            "background_column": "Total Constrained Prediction",
            "covariance_constrained": load_covariance(
                "1_gamma_0p_Shower_Energy_Constrained_Covariance_Matrix", directory
            ),
            "covariance_unconstrained": load_covariance(
                "1_gamma_0p_Shower_Energy_Unconstrained_Covariance_Matrix", directory
            ),
            "efficiency": load_efficiency("1_gamma_0p_2D_Efficiency", directory),
        }
    raise ValueError(f"binning must be 'fine' or 'coarse', got {binning!r}")


def angle_search(directory: str = DATA_DIR) -> dict:
    """The 1gamma0p shower-angle table and its covariances.

    Nine bins in ``cos(theta)``, showers of all energies.
    """

    return {
        "spectrum": load_spectrum("1_gamma_0p_Shower_Angle", directory),
        "binning": "angle",
        "background_column": "Total Constrained Prediction (no LEE model)",
        "covariance_constrained": load_covariance(
            "1_gamma_0p_Shower_Angle_Constrained_Covariance_Matrix", directory
        ),
        "covariance_unconstrained": load_covariance(
            "1_gamma_0p_Shower_Angle_Unconstrained_Covariance_Matrix", directory
        ),
        "efficiency": load_efficiency("1_gamma_0p_2D_Efficiency", directory),
    }


def inclusive_search(directory: str = DATA_DIR) -> dict:
    """The inclusive 1gammaXp shower-energy table and its covariances.

    Sixteen bins: 100 MeV wide from 0 to 1500 MeV, then 1500-3000 MeV.  The
    sample holds events with any number of protons, the 1gamma0p events
    included, so it is not independent of the 1gamma0p tables.
    """

    return {
        "spectrum": load_spectrum("1_gamma_Xp_Shower_Energy", directory),
        "binning": "inclusive",
        "background_column": "Total Constrained Prediction",
        "covariance_constrained": load_covariance(
            "1_gamma_Xp_Shower_Energy_Constrained_Covariance_Matrix", directory
        ),
        "covariance_unconstrained": load_covariance(
            "1_gamma_Xp_Shower_Energy_Unconstrained_Covariance_Matrix", directory
        ),
        "efficiency": load_efficiency("1_gamma_0p_2D_Efficiency", directory),
    }
