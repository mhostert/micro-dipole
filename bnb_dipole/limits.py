"""The (m_N, d_mu) exclusion plane: existing constraints and this analysis.

The layout follows ``plots/final_limits.pdf`` of the ``nu-dipole`` repository
(Vergani, Kamp, Diaz, Arguelles, Conrad, Shaevitz and Uchida,
Phys. Rev. D 104 (2021) 095005): log-log axes over 10-2000 MeV and
3e-8 - 1e-5 GeV^-1, grey filled regions for the existing laboratory and
astrophysical constraints, the two MiniBooNE 95% CL preferred regions, dashed
diagonals of constant proper decay length, and the MiniBooNE-excess benchmark
starred at (472 MeV, 1.25e-6 GeV^-1).

The digitised constraint curves are copied from that repository into
``data/constraints/``; the unit conventions of each file differ and are applied
in :func:`load_constraint`, following ``xsecs/plot_tools.py`` there.
"""

from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np

from . import constants as c
from . import plotting as P

DATA_DIR = os.path.join(
    os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
    "data", "constraints",
)

# Fine-structure constant and electron mass, to convert a neutrino magnetic
# moment in Bohr-magneton-like units into the dipole coupling d [GeV^-1].
ALPHA_QED = 1.0 / 137.03599908421
E_QED = np.sqrt(4.0 * np.pi * ALPHA_QED)
M_ELECTRON = 0.5109989500015e-3  # GeV
MOMENT_TO_DIPOLE = E_QED**2 / (2.0 * M_ELECTRON)

HBAR_C_CM = 1.973269804593025e-14  # cm per GeV^-1

XLIM = (10.0, 2.0e3)
"""HNL mass range of the figure [MeV]."""

YLIM = (3e-8, 1e-5)
"""Dipole coupling range of the figure [GeV^-1]."""

BENCHMARK_STAR = (472.0, 1.25e-6)
"""The MiniBooNE-excess benchmark marked in the reference figure."""


# ---------------------------------------------------------------------------
# Lifetime
# ---------------------------------------------------------------------------
def proper_decay_length_cm(mass_mev: np.ndarray, d_mu: np.ndarray,
                           hnl_type: str = "dirac") -> np.ndarray:
    """``c tau_0`` in centimetres for the dipole portal.

    ``Gamma = k d^2 m^3 / (4 pi)`` with ``k = 1`` for Dirac and ``k = 2`` for
    Majorana, the DarkNews 1.1 width.  The Dirac value is also the one used by
    ``nu-dipole`` (Vergani et al.), whose MiniBooNE and MINERvA contours this
    figure overlays, so the lifetime diagonals and those contours share one
    normalisation.
    """

    mass_gev = np.asarray(mass_mev, dtype=float) * 1e-3
    d_mu = np.asarray(d_mu, dtype=float)
    width = d_mu**2 * mass_gev**3 / (4.0 * np.pi)
    if hnl_type.lower().startswith("maj"):
        width = 2.0 * width
    return HBAR_C_CM / width


def proper_decay_length_32_cm(mass4_mev, d_45, delta=0.2, hnl_type="dirac"):
    """``c tau_0`` in centimetres for the 3+2 chain ``N5 -> N4 gamma``.

    Distinct from :func:`proper_decay_length_cm` in two ways that both matter at
    the factor-of-twenty level: the decaying state is ``N5``, not ``N4``, and the
    width carries the phase-space suppression ``(1 - r^2)^3`` with
    ``r = m4/m5 = 1/(1+delta)``.  Annotating a 3+2 plane with the 3+1 formula
    would misplace every contour badly.

    ``mass4_mev`` is the *lighter* state, since that is what the 3+2 figures put
    on the x axis.
    """

    m4 = np.asarray(mass4_mev, dtype=float) * 1e-3
    m5 = m4 * (1.0 + delta)
    r = 1.0 / (1.0 + delta)
    width = (np.asarray(d_45, dtype=float) ** 2 * m5**3 / (4.0 * np.pi)
             * (1.0 - r**2) ** 3)
    if hnl_type.lower().startswith("maj"):
        width = 2.0 * width
    return HBAR_C_CM / width


def format_ctau_label(log10_ctau_cm: float) -> str:
    """Label for a constant-lifetime diagonal, as in the reference figure."""

    exponent = int(round(log10_ctau_cm))
    return rf"$c\tau_0 = 10^{{{exponent}}}$ cm"


# ---------------------------------------------------------------------------
# Digitised constraints
# ---------------------------------------------------------------------------
@dataclass
class Constraint:
    """One excluded region in the ``(m_N, d_mu)`` plane."""

    name: str
    mass_mev: np.ndarray
    d_mu: np.ndarray
    kind: str
    """``"above"``  the curve is a lower edge, everything above is excluded;
    ``"below"``  everything below is excluded;
    ``"closed"``  the points trace a closed contour."""

    label_xy: tuple[float, float] | None = None
    label_rotation: float = 0.0


#: Each entry gives the file, the unit conversions and how to fill it, matching
#: ``initiate_main_plot`` in the reference implementation.
CONSTRAINT_SPECS = {
    "NOMAD": dict(
        files=("existing/NOMAD.txt",),
        mass_scale=1.0,       # already MeV
        d_scale=np.sqrt(2.0),  # quoted for a single chirality
        kind="above",
        label_xy=(790, 1.0e-6),
    ),
    "CHARM-II": dict(
        files=("existing/CHARM.txt",),
        mass_scale=1e3,        # GeV -> MeV
        d_scale=MOMENT_TO_DIPOLE,
        kind="above",
        label_xy=(15, 2.8e-7),
    ),
    "SN1987A": dict(
        files=("existing/SN1987A.txt",),
        mass_scale=1.0,
        d_scale=1.0,
        kind="below",
        label_xy=(11, 3.5e-8),
    ),
    "Super-K": dict(
        files=("existing/Gustafson_SK.dat",),
        mass_scale=1e3,        # GeV -> MeV
        d_scale=1e3,           # MeV^-1 -> GeV^-1
        kind="closed",
        label_xy=(62, 0.6e-6),
        label_rotation=53.0,
    ),
    "Borexino": dict(
        files=("existing/Plestid_borexino.dat",),
        mass_scale=1e3,
        d_scale=1e3,
        kind="closed",
        label_xy=(10.2, 1e-7),
        label_rotation=80.0,
    ),
}


def load_constraint(name: str, directory: str = DATA_DIR) -> Constraint:
    """Load one digitised constraint, applying its unit convention."""

    spec = CONSTRAINT_SPECS[name]
    path = os.path.join(directory, spec["files"][0])
    mass, d = np.genfromtxt(path, unpack=True)
    return Constraint(
        name=name,
        mass_mev=mass * spec["mass_scale"],
        d_mu=d * spec["d_scale"],
        kind=spec["kind"],
        label_xy=spec.get("label_xy"),
        label_rotation=spec.get("label_rotation", 0.0),
    )


def close_region(mass_mev: np.ndarray, d_mu: np.ndarray, reorder: bool = True):
    """Close a digitised contour into a drawable loop.

    The Super-K file interleaves the lower and upper branches of its boundary
    (the digitiser alternated between them), so the points must be re-ordered
    before they can be drawn.  Sorting by polar angle about the centroid does
    that, but only in the coordinates the reference implementation used:

    ``x -> ln(x)`` for ``x > 1``, and ``y -> -ln(y)`` for ``0 < y < 1``.

    The sign on the second is not cosmetic.  It flips the vertical axis
    relative to ``log10(y)``, which changes the angular ordering and hence which
    points are joined; sorting in plain ``log10`` collapses Super-K into a
    rectangle with spikes.  This reproduces ``plot_closed_region`` in
    ``nu-dipole/xsecs/plot_tools.py``.
    """

    x = np.asarray(mass_mev, dtype=float)
    y = np.asarray(d_mu, dtype=float)

    if reorder:
        sx = np.sign(x)
        ssx = np.where(np.abs(x) < 1, -1.0, 1.0)
        tx = ssx * np.log(np.abs(x))
        sy = np.sign(y)
        ssy = np.where(np.abs(y) < 1, -1.0, 1.0)
        ty = ssy * np.log(np.abs(y))

        points = np.column_stack([tx, ty])
        centred = points - points.mean(axis=0)
        order = np.angle(centred[:, 0] + 1j * centred[:, 1]).argsort()
        x, y = x[order], y[order]

    return np.append(x, x[0]), np.append(y, y[0])


def load_miniboone(directory: str = DATA_DIR) -> dict:
    """The two MiniBooNE 95% CL preferred regions for the excess.

    ``EnuQE`` fits the excess in reconstructed neutrino energy, ``CosTheta`` its
    angular distribution.  These are the regions a dipole-portal HNL would have
    to populate to explain MiniBooNE.
    """

    out = {}
    for key, files in (
        ("EnuQE", ("miniboone/EnuQE_0.950_CL_Path0.txt",)),
        ("CosTheta", ("miniboone/CosTheta_0.950_CL_Path0.txt",)),
    ):
        paths = []
        for name in files:
            path = os.path.join(directory, name)
            if os.path.exists(path):
                paths.append(np.genfromtxt(path, unpack=True))
        out[key] = paths
    return out


def load_minerva(directory: str = DATA_DIR) -> dict:
    """MINERvA 95% CL limits, nominal background systematic."""

    out = {}
    for key, name in (
        ("ME FHC", "minerva/MINERvA_FHC_nominal_d_tauN_0.dat"),
        ("ME RHC", "minerva/MINERvA_RHC_nominal_d_tauN_0.dat"),
    ):
        path = os.path.join(directory, name)
        if os.path.exists(path):
            out[key] = np.genfromtxt(path, unpack=True)
    return out


# ---------------------------------------------------------------------------
# The figure
# ---------------------------------------------------------------------------
def draw_axes_only(ax, xlim=XLIM, ylim=YLIM, xlabel=None, ylabel=None,
                   show_ctau=True, ctau_levels=(-2, 0, 2, 4, 6, 8),
                   ctau_hnl_type="dirac", ctau_delta=None):
    """Set up the plane with lifetime diagonals but no external constraints.

    For models the published constraints do not apply to.  CHARM-II, Borexino,
    SN 1987A, Super-K, NOMAD, MINERvA and the MiniBooNE regions are all derived
    for the single-HNL portal, where one coupling controls both production and
    decay; in the 3+2 chain those are separate couplings and the lifetime
    carries an extra ``(1-r^2)^3``, so none of them transfer.  Drawing them
    anyway would invite exactly the comparison that is not valid.
    """

    if show_ctau:
        mass_grid = np.geomspace(*xlim, 400)
        d_grid = np.geomspace(*ylim, 400)
        MM, DD = np.meshgrid(mass_grid, d_grid)
        if ctau_delta is None:
            log_ctau = np.log10(proper_decay_length_cm(MM, DD,
                                                       hnl_type=ctau_hnl_type))
        else:
            log_ctau = np.log10(proper_decay_length_32_cm(
                MM, DD, delta=ctau_delta, hnl_type=ctau_hnl_type))
        contours = ax.contour(MM, DD, log_ctau, levels=list(ctau_levels),
                              colors=[P.INK_MUTED], linestyles=["--"],
                              linewidths=0.5, zorder=0)
        ax.clabel(contours, inline=True, inline_spacing=3, fontsize=6,
                  fmt=lambda v: format_ctau_label(v))

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_xlabel(xlabel or r"$m_{\mathcal{N}}$ [MeV]")
    ax.set_ylabel(ylabel or r"$d_{\mu \mathcal{N}}$ [GeV$^{-1}$]")
    return {}


def draw_background(ax, directory: str = DATA_DIR, *,
                    show_minerva: bool = True,
                    show_miniboone: bool = True,
                    show_ctau: bool = True,
                    ctau_levels=(-2, 0, 2, 4, 6, 8),
                    ctau_hnl_type: str = "dirac",
                    limit_color: str = "dimgrey",
                    fill_color: str = "0.86",
                    miniboone_alpha: float = 0.5) -> dict:
    """Draw everything except this analysis: constraints, MiniBooNE, lifetimes.

    Returns a dict of proxy handles for building legends.
    """

    handles = {}

    # -- constant-lifetime diagonals, drawn first so they sit underneath ----
    if show_ctau:
        mass_grid = np.geomspace(*XLIM, 400)
        d_grid = np.geomspace(*YLIM, 400)
        MM, DD = np.meshgrid(mass_grid, d_grid)
        log_ctau = np.log10(proper_decay_length_cm(MM, DD, hnl_type=ctau_hnl_type))
        contours = ax.contour(MM, DD, log_ctau, levels=list(ctau_levels),
                              colors=[P.INK_MUTED], linestyles=["--"],
                              linewidths=0.5, zorder=0)
        ax.clabel(contours, inline=True, inline_spacing=3, fontsize=6,
                  fmt=lambda v: format_ctau_label(v))

    # -- existing constraints ---------------------------------------------
    for name in CONSTRAINT_SPECS:
        constraint = load_constraint(name, directory)
        m, d = constraint.mass_mev, constraint.d_mu

        if constraint.kind == "above":
            ax.fill_between(m, d, np.full_like(d, YLIM[1] * 10),
                            facecolor=fill_color, edgecolor="none", zorder=1)
            ax.plot(m, d, color=limit_color, lw=0.6, zorder=3)
        elif constraint.kind == "below":
            ax.fill_between(m, np.full_like(d, YLIM[0] / 10), d,
                            facecolor=fill_color, edgecolor="none", zorder=1)
            ax.plot(m, d, color=limit_color, lw=0.6, zorder=3)
        else:
            x, y = close_region(m, d)
            ax.fill(x, y, facecolor=fill_color, edgecolor="none", zorder=1)
            ax.plot(x, y, color=limit_color, lw=0.6, zorder=3)

        if constraint.label_xy is not None:
            ax.annotate(name, xy=constraint.label_xy, color="grey",
                        fontsize=8, rotation=constraint.label_rotation,
                        zorder=4)

    # -- MiniBooNE preferred regions ---------------------------------------
    if show_miniboone:
        regions = load_miniboone(directory)
        for key, colour, label in (
            ("EnuQE", "deeppink", r"$E_\nu^{\rm QE}$"),
            ("CosTheta", "limegreen", r"$\cos\theta$"),
        ):
            for m, d in regions.get(key, []):
                ax.plot(m, d, color=colour, lw=0.9, zorder=2)
                patch, = ax.fill(m, d, facecolor=colour, alpha=miniboone_alpha,
                                 zorder=2)
                handles[key] = patch

    # -- MINERvA -----------------------------------------------------------
    if show_minerva:
        for key, colour in (("ME FHC", "dodgerblue"), ("ME RHC", P.INK)):
            data = load_minerva(directory).get(key)
            if data is None:
                continue
            m, d = data
            line, = ax.plot(m, d, color=colour, lw=1.0, zorder=3)
            handles[key] = line

    # -- benchmark ---------------------------------------------------------
    ax.plot(*BENCHMARK_STAR, marker="*", markersize=11, color=P.INK,
            markeredgecolor=P.SURFACE, markeredgewidth=0.6, linestyle="none",
            zorder=6)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(*XLIM)
    ax.set_ylim(*YLIM)
    ax.set_xlabel(r"$m_{\mathcal{N}}$ [MeV]")
    ax.set_ylabel(r"$d_{\mu \mathcal{N}}$ [GeV$^{-1}$]")
    return handles


def load_results(path: str | None = None) -> dict:
    """Read ``data/limits.json`` written by ``scripts/compute_limits.py``.

    JSON has no infinity, so unconstrained masses were stored as null; they come
    back as ``inf``.
    """

    if path is None:
        path = os.path.join(
            os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
            "data", "limits.json",
        )
    import json

    with open(path) as handle:
        payload = json.load(handle)

    def restore(obj):
        if obj is None:
            return np.inf
        if isinstance(obj, dict):
            return {k: restore(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [restore(v) for v in obj]
        return obj

    return restore(payload)


# ---------------------------------------------------------------------------
# Preferred regions
# ---------------------------------------------------------------------------
#: Delta chi^2 thresholds for a two-parameter (mass, coupling) region.
DELTA_CHI2_2DOF = {0.68: 2.30, 0.90: 4.61, 0.95: 5.99}


def preferred_region(entry, d_grid=None, levels=(0.68, 0.95), n_mass=200):
    """Build the ``(m_N, d_mu)`` region the fit prefers, from the chi^2 curves.

    ``entry`` is one binning's block of ``data/limits.json``, which stores the
    whole ``chi^2`` curve at every simulated mass.  Those curves form a grid
    over the plane; shifting to its global minimum and contouring at the
    two-degree-of-freedom thresholds gives the preferred region, in the same
    sense as the MiniBooNE contours drawn alongside it.

    The simulated masses are sparse, so the grid is interpolated onto a finer
    axis in ``log m``.  The ``chi^2`` curve keeps its shape from one mass to the
    next but slides along the coupling axis with the sensitivity, so we
    interpolate at fixed ``d_mu / d_limit(m)``, with ``d_limit`` the 95% CL
    upper limit, itself interpolated in ``log m``.  Interpolating at fixed
    coupling instead breaks the region into islands centered on the simulated
    masses.  The resolution of the region is still set by the simulated
    masses, not by ``n_mass``.

    Returns ``(mass_mev, d_grid, delta_chi2, thresholds)`` ready for
    ``ax.contour``/``contourf``; ``delta_chi2`` has shape ``(len(d), len(mass))``.
    """

    masses = np.asarray(entry["masses"], dtype=float) * 1e3        # MeV
    if d_grid is None:
        d_grid = entry["d_grid"]
    d_grid = np.asarray(d_grid, dtype=float)
    chi2 = np.asarray(entry["chi2"], dtype=float)                  # (mass, d)
    if chi2.size == 0:
        raise ValueError(
            "this limits file has no chi^2 curves; regenerate it with a "
            "current scripts/compute_limits.py")

    fine = np.geomspace(masses.min(), masses.max(), n_mass)
    scale = np.asarray(entry.get("limit_95", []), dtype=float)
    if scale.size != masses.size or not np.all(np.isfinite(scale)):
        scale = np.ones_like(masses)
    log_d, log_m = np.log(d_grid), np.log(masses)
    log_scale = np.interp(np.log(fine), log_m, np.log(scale))
    upper = np.clip(np.searchsorted(log_m, np.log(fine)), 1, masses.size - 1)
    lower = upper - 1
    frac = (np.log(fine) - log_m[lower]) / (log_m[upper] - log_m[lower])
    interpolated = np.empty((fine.size, d_grid.size))
    for i in range(fine.size):
        x = log_d - log_scale[i]
        a = np.interp(x, log_d - np.log(scale[lower[i]]), chi2[lower[i]])
        b = np.interp(x, log_d - np.log(scale[upper[i]]), chi2[upper[i]])
        interpolated[i] = (1.0 - frac[i]) * a + frac[i] * b

    delta = interpolated - np.nanmin(interpolated)
    thresholds = [DELTA_CHI2_2DOF[level] for level in levels]
    return fine, d_grid, delta.T, thresholds


def closed_levels(entry, levels=(0.68, 0.95)):
    """The confidence levels at which the fit excludes the absence of a signal.

    A region is closed at a given level only if the null hypothesis lies
    outside it, i.e. if ``chi2_null - chi2_min`` over the plane exceeds the
    two-degree-of-freedom threshold.  Otherwise the region extends to zero
    coupling and carries no more information than the upper limit.
    """

    improvement = entry["chi2_null"] - float(np.nanmin(np.asarray(entry["chi2"])))
    return tuple(level for level in levels
                 if improvement > DELTA_CHI2_2DOF[level]), improvement


PREFERRED_COLOR = "#1e3a8a"
"""Navy, apart from the MiniBooNE regions, the MINERvA lines, and our limits."""


def draw_preferred(ax, entry, d_grid=None, levels=(0.68, 0.95),
                   color=PREFERRED_COLOR, alphas=(0.45, 0.16), linewidth=1.8,
                   zorder=3):
    """Shade the preferred region and outline it.

    Drawn on top of the excluded shading but below the annotations, so that the
    two can be read together: the preferred band is where the data would like
    the signal to be, the excluded region is where it may not be.  ``levels``
    should come from :func:`closed_levels`; a level at which the null is
    allowed would shade the plane down to zero coupling.
    """

    mass, d_grid, delta, thresholds = preferred_region(entry, d_grid=d_grid,
                                                       levels=levels)
    order = np.argsort(thresholds)[::-1]
    for rank, index in enumerate(order):
        ax.contourf(mass, d_grid, delta, levels=[0.0, thresholds[index]],
                    colors=[color], alpha=alphas[min(rank, len(alphas) - 1)],
                    zorder=zorder)
    ax.contour(mass, d_grid, delta, levels=sorted(thresholds), colors=[color],
               linewidths=linewidth, linestyles=["-", "--"][:len(thresholds)],
               zorder=zorder + 0.1)

    best = np.unravel_index(np.argmin(delta), delta.shape)
    return mass[best[1]], d_grid[best[0]]
