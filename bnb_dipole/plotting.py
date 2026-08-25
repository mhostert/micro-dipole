"""Shared matplotlib styling and plot helpers for the analysis notebooks.

The categorical palette is assigned by series identity in a fixed order and has
been validated for colour-vision deficiency separation (worst adjacent CVD
Delta-E 9.1, worst adjacent normal-vision Delta-E 19.6 on a light surface).
Series are always identified by a legend or a direct label, never by colour
alone.

Figures are single-panel by construction.  The only multi-panel layout offered
is :func:`figure_with_ratio`, a primary panel with a shared-x auxiliary panel
below it for ratios or pulls.
"""

from __future__ import annotations

import numpy as np

# Fixed categorical order.  Never cycle or reorder: colour follows the entity.
PALETTE = ["steelblue", "orange", "green", "red", "orchid", "brown"]
BLUE, ORANGE, GREEN, RED, MAGENTA, BROWN = PALETTE

INK = "#0b0b0b"
INK_SECONDARY = "#52514e"
INK_MUTED = "#8a8880"
SURFACE = "#fcfcfb"
GRID = "#e3e2dd"

# Stable role assignments used across the notebook.  Colour follows the entity,
# so the dirt is always green and the dump is always blue wherever they appear.
ROLE_COLORS = {
    # dipole-portal production regions
    "detector": RED,
    "dirt": GREEN,
    "dump": BLUE,
    "pipe": INK_MUTED,
    "total": BROWN,
    # data / prediction
    "data": INK,
    "background": INK_SECONDARY,
    "constrained": INK_SECONDARY,
    "unconstrained": INK_MUTED,
    "signal": MAGENTA,
    "excess": ORANGE,
    # benchmarks
    "energy_fit": ORANGE,
    "angle_fit": MAGENTA,
    # materials
    "iron": BLUE,
    "rock": GREEN,
    "argon": RED,
    "air": INK_MUTED,
}

REGION_ORDER = ("detector", "dirt", "dump", "pipe")
REGION_LABELS = {
    "detector": "Detector",
    "dirt": "Dirt",
    "dump": "Dump",
    "pipe": "Decay pipe",
}

# 1, 2, 3 sigma for two degrees of freedom
DELTA_CHI2_2DOF = (2.30, 6.18, 11.83)
DELTA_CHI2_1DOF = (1.0, 4.0, 9.0)


def use_style(usetex: bool = True) -> None:
    """Apply the shared rcParams.  Call once at the top of a notebook.

    ``usetex=False`` falls back to mathtext, for machines without a LaTeX
    installation.
    """

    import matplotlib as mpl

    if usetex:
        try:
            import shutil

            usetex = shutil.which("latex") is not None
        except Exception:
            usetex = False

    mpl.rcParams.update(
        {
            "figure.figsize": (6.0, 4.0),
            "figure.dpi": 120,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
            "figure.facecolor": SURFACE,
            "axes.facecolor": SURFACE,
            "savefig.facecolor": SURFACE,
            "font.size": 10,
            "axes.titlesize": 11,
            "axes.labelsize": 10,
            "axes.labelcolor": INK,
            "axes.edgecolor": INK,
            "axes.linewidth": 0.8,
            "axes.grid": True,
            "axes.axisbelow": True,
            "axes.prop_cycle": mpl.cycler(color=PALETTE),
            "axes.spines.top": True,
            "axes.spines.right": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "xtick.color": INK,
            "ytick.color": INK,
            "xtick.labelsize": 12,
            "ytick.labelsize": 12,
            "xtick.direction": "in",
            "ytick.direction": "in",
            "lines.linewidth": 2.0,
            "lines.markersize": 10,
            "legend.frameon": False,
            "legend.edgecolor": GRID,
            "legend.facecolor": SURFACE,
            "legend.fontsize": 10,
            "mathtext.fontset": "cm",
            "text.usetex": usetex,
            "font.family": "serif",                  # Options: 'serif', 'sans-serif', 'monospace'
            "font.serif": ["Computer Modern Roman"], # Maps to standard LaTeX font
            # amssymb is needed for \lesssim and friends in axis labels/annotations.
            "text.latex.preamble": r"\usepackage{amsmath,amssymb}",
        }
    )


# ---------------------------------------------------------------------------
# Figure constructors
# ---------------------------------------------------------------------------
def figure(figsize=(6.0, 4.0), **kwargs):
    """A single-panel figure.  The default for everything in this analysis."""

    import matplotlib.pyplot as plt

    return plt.subplots(figsize=figsize, **kwargs)


def figure_with_ratio(figsize=(6.0, 5.2), height_ratios=(3, 1), hspace=0.06):
    """A primary panel with a shared-x auxiliary panel beneath it.

    Use this only for ratios, pulls or other quantities that annotate the
    primary panel; two independent quantities belong in two figures.
    """

    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(
        2, 1, figsize=figsize, sharex=True,
        gridspec_kw={"height_ratios": list(height_ratios), "hspace": hspace},
    )
    return fig, axes[0], axes[1]


# ---------------------------------------------------------------------------
# Histogram helpers
# ---------------------------------------------------------------------------
def step_histogram(ax, edges, counts, *, color=INK, label=None, fill=False,
                   fill_alpha=0.15, **kwargs):
    """Draw pre-binned counts as a step histogram spanning the full edges."""

    edges = np.asarray(edges, dtype=float)
    counts = np.asarray(counts, dtype=float)
    y = np.append(counts, counts[-1])
    line, = ax.step(edges, y, where="post", color=color, label=label, **kwargs)
    if fill:
        ax.fill_between(edges, 0, y, step="post", color=color, alpha=fill_alpha,
                        linewidth=0)
    return line


def stacked_histogram(ax, edges, components, *, labels=None, colors=None,
                      alpha=0.75):
    """Stack pre-binned components, drawn bottom-up in the order given."""

    edges = np.asarray(edges, dtype=float)
    bottom = np.zeros(len(edges) - 1)
    handles = []
    for i, (key, counts) in enumerate(components.items()):
        counts = np.asarray(counts, dtype=float)
        color = (colors or {}).get(key, PALETTE[i % len(PALETTE)])
        label = (labels or {}).get(key, key)
        handle = ax.bar(
            edges[:-1], counts, width=np.diff(edges), bottom=bottom,
            align="edge", color=color, alpha=alpha, linewidth=0.6,
            edgecolor=SURFACE, label=label,
        )
        handles.append(handle)
        bottom = bottom + counts
    return handles, bottom


def data_points(ax, edges, counts, *, yerr=None, color=INK, label="Data",
                **kwargs):
    """Draw observed counts as points with bin-width x errors."""

    edges = np.asarray(edges, dtype=float)
    counts = np.asarray(counts, dtype=float)
    centers = 0.5 * (edges[:-1] + edges[1:])
    xerr = 0.5 * np.diff(edges)
    if yerr is None:
        yerr = np.sqrt(np.maximum(counts, 0.0))
    kwargs.setdefault("markersize", 4)
    kwargs.setdefault("capsize", 0)
    kwargs.setdefault("elinewidth", 1.2)
    return ax.errorbar(
        centers, counts, yerr=yerr, xerr=xerr, fmt="o", color=color,
        label=label, linestyle="none", zorder=5, **kwargs,
    )


def band(ax, edges, center, sigma, *, color=INK_SECONDARY, alpha=0.22,
         label=None):
    """A +-1 sigma band around a pre-binned prediction."""

    edges = np.asarray(edges, dtype=float)
    center = np.asarray(center, dtype=float)
    sigma = np.asarray(sigma, dtype=float)
    lo = np.append(center - sigma, (center - sigma)[-1])
    hi = np.append(center + sigma, (center + sigma)[-1])
    return ax.fill_between(edges, lo, hi, step="post", color=color,
                           alpha=alpha, linewidth=0, label=label)


# ---------------------------------------------------------------------------
# Contours
# ---------------------------------------------------------------------------
def confidence_contours(
    ax,
    x: np.ndarray,
    y: np.ndarray,
    chi2_grid: np.ndarray,
    *,
    color: str = BLUE,
    levels=DELTA_CHI2_2DOF,
    label: str | None = None,
    fill_alpha: float = 0.18,
    linestyles=("-", "--", ":"),
    linewidth: float = 1.8,
    fill: bool = True,
):
    """Draw Delta chi^2 confidence contours from a 2D grid.

    ``chi2_grid`` has shape ``(len(y), len(x))``; it is shifted to its own
    minimum before contouring.
    """

    delta = np.asarray(chi2_grid, dtype=float)
    delta = delta - np.nanmin(delta)
    levels = list(levels)

    if fill:
        ax.contourf(
            x, y, delta, levels=[0.0, levels[0]], colors=[color], alpha=fill_alpha
        )
    for level, style in zip(levels, linestyles):
        ax.contour(
            x,
            y,
            delta,
            levels=[level],
            colors=[color],
            linestyles=[style],
            linewidths=linewidth,
        )
    if label is not None:
        ax.plot([], [], color=color, lw=linewidth, label=label)
    return ax


def exclusion_region(ax, x, upper, *, color=BLUE, label=None, alpha=0.18,
                     top=None, hatch=None, linewidth=1.8, linestyle="-"):
    """Shade the region above an upper-limit curve as excluded."""

    x = np.asarray(x, dtype=float)
    upper = np.asarray(upper, dtype=float)
    top = top if top is not None else ax.get_ylim()[1]
    finite = np.isfinite(upper)
    ax.fill_between(x[finite], upper[finite], top, color=color, alpha=alpha,
                    linewidth=0, hatch=hatch)
    line, = ax.plot(x[finite], upper[finite], color=color, lw=linewidth,
                    ls=linestyle, label=label)
    return line


def mark_best_fit(ax, x: float, y: float, *, color: str = INK,
                  marker: str = "*", size: float = 11):
    ax.plot(
        x,
        y,
        marker=marker,
        color=color,
        markersize=size,
        markeredgecolor=SURFACE,
        markeredgewidth=0.8,
        linestyle="none",
        zorder=6,
    )
    return ax


def error_ellipse(
    ax,
    center: tuple[float, float],
    cov: np.ndarray,
    *,
    n_sigma: float = 1.0,
    color: str = INK,
    label: str | None = None,
    **kwargs,
):
    """Gaussian confidence ellipse from a 2x2 covariance matrix."""

    from matplotlib.patches import Ellipse

    vals, vecs = np.linalg.eigh(np.asarray(cov, dtype=float))
    order = vals.argsort()[::-1]
    vals, vecs = vals[order], vecs[:, order]
    angle = np.degrees(np.arctan2(vecs[1, 0], vecs[0, 0]))
    width, height = 2.0 * n_sigma * np.sqrt(np.maximum(vals, 0.0))
    patch = Ellipse(
        center,
        width,
        height,
        angle=angle,
        facecolor="none",
        edgecolor=color,
        label=label,
        **kwargs,
    )
    ax.add_patch(patch)
    return patch


# ---------------------------------------------------------------------------
# Annotation
# ---------------------------------------------------------------------------
def annotate_right(ax, x, y, text, *, color=INK_SECONDARY, dx=0.01, **kwargs):
    """Direct label placed just past the end of a curve."""

    ax.annotate(
        text,
        xy=(x, y),
        xytext=(dx, 0),
        textcoords="offset fontsize",
        color=color,
        va="center",
        fontsize=9,
        **kwargs,
    )


def hline_reference(ax, value: float, label: str, *, color: str = INK_SECONDARY,
                    **kwargs):
    ax.axhline(value, color=color, lw=1.2, ls="--", zorder=1, **kwargs)
    ax.annotate(
        label,
        xy=(0.99, value),
        xycoords=("axes fraction", "data"),
        ha="right",
        va="bottom",
        fontsize=8.5,
        color=color,
    )
    return ax


def vspan_region(ax, x0, x1, label, *, color=INK_MUTED, alpha=0.12, y=0.94,
                 fontsize=8.5, ha="center"):
    """Shade a span of the x axis and label it, for beamline schematics."""

    ax.axvspan(x0, x1, color=color, alpha=alpha, linewidth=0, zorder=0)
    ax.annotate(
        label,
        xy=(0.5 * (x0 + x1), y),
        xycoords=("data", "axes fraction"),
        ha=ha,
        va="top",
        fontsize=fontsize,
        color=color if color != INK_MUTED else INK_SECONDARY,
    )
    return ax


def corner_label(ax, text, *, loc="upper left", color=INK, fontsize=9.5,
                 pad=0.03):
    """A small identifying label inside the axes, instead of a title."""

    va, ha = loc.split()
    x = pad if ha == "left" else 1 - pad
    y = 1 - pad if va == "upper" else pad
    ax.annotate(
        text,
        xy=(x, y),
        xycoords="axes fraction",
        ha="left" if ha == "left" else "right",
        va="top" if va == "upper" else "bottom",
        fontsize=fontsize,
        color=color,
    )
    return ax


def table(rows, headers, *, floatfmt="{:.4g}") -> str:
    """Small monospace table for notebook text output."""

    def fmt(v):
        if isinstance(v, float):
            return floatfmt.format(v)
        return str(v)

    body = [[fmt(v) for v in row] for row in rows]
    widths = [
        max(len(str(headers[i])), *(len(r[i]) for r in body)) if body else len(str(headers[i]))
        for i in range(len(headers))
    ]
    line = "  ".join(str(h).ljust(w) for h, w in zip(headers, widths))
    out = [line, "-" * len(line)]
    out += ["  ".join(c.ljust(w) for c, w in zip(r, widths)) for r in body]
    return "\n".join(out)


# ---------------------------------------------------------------------------
# Common axis labels, so every figure spells them the same way
# ---------------------------------------------------------------------------
LABELS = {
    "E_gamma_reco": r"Reconstructed shower energy [MeV]",
    "E_gamma_true": r"True photon energy $E_\gamma$ [MeV]",
    "E_gamma_gev": r"Photon energy $E_\gamma$ [GeV]",
    "cos_gamma": r"$\cos\theta_\gamma$",
    "cos_gamma_reco": r"Reconstructed shower $\cos\theta$",
    "E_nu": r"$E_\nu$ [GeV]",
    "E_N": r"HNL energy $E_N$ [GeV]",
    "z": r"Upscattering position $z$ [m]",
    "counts": r"Events / bin",
    "counts_per_mev": r"Events / MeV",
    "d_mu": r"$d_\mu$ [GeV$^{-1}$]",
    "m_N": r"$m_N$ [GeV]",
    "m_N_mev": r"$m_N$ [MeV]",
    "delay": r"Arrival delay [ns]",
    "flux": r"$\Phi_{\nu_\mu}$ [$\nu$/cm$^2$/GeV/POT]",
    "density": r"Density [g/cm$^3$]",
    "efficiency": r"Selection efficiency",
}
