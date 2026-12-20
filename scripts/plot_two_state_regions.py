"""Draw the regions the MicroBooNE spectra prefer in the two-state dipole model.

The model has four parameters: ``m5``, ``Delta = (m5 - m4)/m4``, the proper
decay length of ``N5``, and the production coupling ``d_mu5``.  We show two
projections of the fit, each with the other two parameters profiled:

* ``(m5, d_mu5)``, profiled over ``Delta`` and ``c tau``;
* ``(m5, Delta)``, profiled over ``c tau`` and ``d_mu5``.

Regions are drawn at ``chi^2 - chi^2_min`` of 2.30 and 5.99 (two degrees of
freedom), and only at the levels where the absence of a signal lies outside.
The energy and angular spectra are fitted separately and never summed.  No
other limit is drawn.

Input: ``data/two_state_scan.npz`` from ``scan_two_state.py``.  The profiled
``chi^2`` curves are cached in ``data/two_state_profiles.npz``.

    python scripts/plot_two_state_regions.py --jobs 12
"""
from __future__ import annotations

import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
sys.path.insert(0, os.path.join(REPO, "scripts"))

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch  # noqa: E402

from bnb_dipole import limits as L
from bnb_dipole import plotting as P

SPECTRA = ("coarse", "fine", "angle")
ENERGY_COLOR = L.PREFERRED_COLOR
ANGLE_COLOR = "#8b1a1a"
LABELS = {"coarse": r"$1\gamma0p$ shower energy, 7 bins",
          "fine": r"$1\gamma0p$ shower energy, 12 bins",
          "angle": r"$1\gamma0p$ shower angle, 9 bins"}
CTAU_REFINE = 4
"""Points per lifetime interval of the scan, with the spectra interpolated in ``log c tau``.

The rate depends on ``d_mu5^2 / (c tau)`` at long lifetime, so a coarse
lifetime grid scallops the profiled ``chi^2(d_mu5)``.
"""
MASSLESS_AT = 20.0
"""Ordinate at which the massless-daughter row (``Delta = inf``) is drawn."""


def _profile_mass(args):
    """``chi^2(d_mu5)`` at one mass, profiled over ``c tau`` and over ``Delta``."""

    templates, d_grid, d_unit = args
    from scan_two_state import searches

    from bnb_dipole import stats

    amplitude = (d_grid / d_unit) ** 2
    out = {}
    for name, (_, search) in searches().items():
        fit = stats.build_fit(search["spectrum"], search["covariance_constrained"],
                              background_column=search["background_column"])
        cube = templates[name]                       # (Delta, c tau, bins)
        t = np.linspace(0.0, 1.0, CTAU_REFINE, endpoint=False)[:, None, None, None]
        fine = (1.0 - t) * cube[None, :, :-1] + t * cube[None, :, 1:]
        cube = np.concatenate([np.moveaxis(fine, 0, 2).reshape(
            cube.shape[0], -1, cube.shape[2]), cube[:, -1:]], axis=1)
        chi2 = np.empty(cube.shape[:2] + (d_grid.size,))
        for i, j in np.ndindex(cube.shape[:2]):
            chi2[i, j] = [fit.chi2(a * cube[i, j]) for a in amplitude]
        out[name] = chi2.min(axis=(0, 1))            # (d,)
    return out


def profiles(scan_path, cache, jobs):
    """Profiled ``chi^2`` on ``(m5, d_mu5)`` for every spectrum, cached."""

    if os.path.exists(cache) and os.path.getmtime(cache) > os.path.getmtime(scan_path):
        return dict(np.load(cache))
    scan = np.load(scan_path)
    d_grid, d_unit = scan["d_grid"], float(scan["d_unit"])
    tasks = [({name: scan[f"template_{name}"][i] for name in SPECTRA}, d_grid, d_unit)
             for i in range(len(scan["masses"]))]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        rows = list(pool.map(_profile_mass, tasks))
    arrays = {f"chi2_{name}": np.stack([row[name] for row in rows]) for name in SPECTRA}
    np.savez_compressed(cache, masses=scan["masses"], d_grid=d_grid, **arrays)
    return arrays


def lower_edge(chi2, d_grid):
    """Smallest coupling within one unit of the minimum, at every mass.

    This tracks how the sensitivity slides with mass and sets the coupling
    scale at which ``preferred_region`` interpolates between masses.
    """

    inside = chi2 <= chi2.min(axis=1, keepdims=True) + 1.0
    return d_grid[np.argmax(inside, axis=1)]


def closed(null, chi2):
    improvement = null - float(np.min(chi2))
    return tuple(level for level in (0.68, 0.95)
                 if improvement > L.DELTA_CHI2_2DOF[level]), improvement


def draw(ax, x, y, delta, levels, color, fill=True):
    """Outline the region and optionally shade it; ``delta`` is ``(len(y), len(x))``."""

    thresholds = sorted(L.DELTA_CHI2_2DOF[level] for level in levels)
    styles = ["-", "--"][:len(thresholds)]
    if fill:
        for threshold, alpha in zip(thresholds[::-1], (0.16, 0.45)[-len(thresholds):]):
            ax.contourf(x, y, delta, levels=[-1.0, threshold], colors=[color],
                        alpha=alpha, zorder=3)
    ax.contour(x, y, delta, levels=thresholds, colors=[color], linewidths=1.8,
               linestyles=styles, zorder=4)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", default=os.path.join(REPO, "data", "two_state_scan.npz"))
    parser.add_argument("--cache", default=os.path.join(REPO, "data", "two_state_profiles.npz"))
    parser.add_argument("--outdir", default=os.path.join(REPO, "figures"))
    parser.add_argument("--name", default="two_state_regions")
    parser.add_argument("--energy", choices=("coarse", "fine"), default="coarse")
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    scan = np.load(args.scan)
    prof = profiles(args.scan, args.cache, args.jobs)
    masses, deltas, d_grid = scan["masses"], scan["deltas"], scan["d_grid"]
    delta_axis = np.where(np.isfinite(deltas), deltas, MASSLESS_AT)

    P.use_style()
    fig, (left, right) = plt.subplots(1, 2, figsize=(11.0, 4.8),
                                      gridspec_kw=dict(wspace=0.24))
    handles = []
    for name, color, fill in ((args.energy, ENERGY_COLOR, True),
                              ("angle", ANGLE_COLOR, False)):
        null = float(scan[f"chi2_null_{name}"])
        chi2_md = prof[f"chi2_{name}"]                       # (mass, d)
        chi2_mD = scan[f"chi2_min_{name}"].min(axis=2)       # (mass, Delta)
        levels, improvement = closed(null, chi2_md)
        print(f"{name}: chi2_null - chi2_min = {improvement:.2f}; closed at "
              f"{[int(100 * v) for v in levels] or 'no'} % CL (2 dof)")
        if not levels:
            continue

        entry = dict(masses=masses, chi2=chi2_md, limit_95=lower_edge(chi2_md, d_grid))
        mass, d, delta, _ = L.preferred_region(entry, d_grid=d_grid, levels=levels)
        draw(left, mass, d, delta, levels, color, fill)
        draw(right, 1e3 * masses, delta_axis, (chi2_mD - chi2_mD.min()).T,
             levels, color, fill)
        whole = float((chi2_mD - chi2_mD.min()).max()) < L.DELTA_CHI2_2DOF[levels[0]]

        i, k = np.unravel_index(np.argmin(chi2_md), chi2_md.shape)
        i2, j2 = np.unravel_index(np.argmin(chi2_mD), chi2_mD.shape)
        for ax, point in ((left, (1e3 * masses[i], d_grid[k])),
                          (right, (1e3 * masses[i2], delta_axis[j2]))):
            ax.plot(*point, marker="P", markersize=9, color=color,
                    markeredgecolor="white", markeredgewidth=0.8, zorder=6,
                    clip_on=False)
        print(f"  best fit: m5 = {1e3 * masses[i]:.0f} MeV, d_mu5 = {d_grid[k]:.3g}; "
              f"Delta = {deltas[j2]}")

        text = (LABELS[name] + ", " + " / ".join(str(int(100 * v)) for v in levels)
                + r"\% CL" + (" (solid / dashed)" if len(levels) > 1 else ""))
        if fill:
            handles.append(Patch(facecolor=color, alpha=0.45, edgecolor=color, label=text))
        else:
            handles.append(Line2D([], [], color=color, lw=1.8, label=text + " (outline)"))
            if whole:
                right.text(0.03, 0.04, "shower angle: whole plane within "
                           + rf"{int(100 * levels[0])}\% CL", color=color,
                           fontsize=8.5, transform=right.transAxes, zorder=7)
    handles.append(Line2D([], [], marker="P", ls="none", color=P.INK_SECONDARY,
                          markeredgecolor="white", markersize=9, label="best fit"))

    xlim = (1e3 * masses.min(), 1e3 * masses.max())
    for ax in (left, right):
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(*xlim)
        ax.set_xlabel(r"$m_5$ [MeV]")
    left.set_ylim(1e-7, d_grid.max())
    left.set_ylabel(r"$d_{\mu 5}$ [GeV$^{-1}$]")
    left.set_title(r"profiled over $\Delta$ and $c\tau$", fontsize=10)
    right.set_ylim(delta_axis.min(), MASSLESS_AT)
    right.set_ylabel(r"$\Delta = (m_5 - m_4)/m_4$")
    right.set_title(r"profiled over $c\tau$ and $d_{\mu 5}$", fontsize=10)
    ticks = [0.01, 0.1, 1.0, 5.0, MASSLESS_AT]
    right.set_yticks(ticks)
    right.set_yticklabels(["0.01", "0.1", "1", "5", r"$m_4 = 0$"])

    fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
               fontsize=9, bbox_to_anchor=(0.5, 1.02))
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.outdir, f"{args.name}.{ext}"), dpi=200,
                    bbox_inches="tight")
    print(f"wrote {os.path.join(args.outdir, args.name)}.pdf / .png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
