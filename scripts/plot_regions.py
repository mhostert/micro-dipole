"""Draw the regions excluded and preferred by the energy and angular spectra.

Reads ``data/limits.json`` from ``scripts/compute_limits.py`` and draws one
panel per fitted spectrum.  Each panel shows the upper limit on ``d_mu`` at
fixed mass (one-sided, one degree of freedom) and, where the fit disfavors the
absence of a signal, the region preferred in the ``(m_N, d_mu)`` plane (two
degrees of freedom).  The two spectra are projections of the same events and
no covariance between them is published, so they are never summed.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe

from bnb_dipole import limits as L
from bnb_dipole import plotting as P

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

COLORS = {"fine": "#e66a00", "coarse": "#e66a00", "angle": "#8b1a1a",
          "inclusive": "saddlebrown"}
HALO = [pe.Stroke(linewidth=4.0, foreground="white"), pe.Normal()]
"""White outline that keeps our limit lines legible over the shading."""
TITLES = {"fine": r"$1\gamma0p$ shower energy",
          "coarse": r"$1\gamma0p$ shower energy",
          "angle": r"$1\gamma0p$ shower angle",
          "inclusive": r"$1\gamma Xp$ shower energy"}
PREFERRED_COLOR = L.PREFERRED_COLOR
MINIBOONE_ALPHA = 0.28


def limit_curve(entry, cl, hnl_type="dirac"):
    key = f"limit_{cl}" + ("_majorana" if hnl_type == "majorana" else "")
    masses = np.array(entry["masses"]) * 1e3
    limit = np.array(entry[key], dtype=float)
    ok = np.isfinite(limit)
    return masses[ok], limit[ok]


def draw_panel(ax, results, name, cl, others=(), show_legends=True):
    entry = results["binnings"][name]
    handles = L.draw_background(ax, miniboone_alpha=MINIBOONE_ALPHA)
    color = COLORS[name]

    m, d = limit_curve(entry, cl)
    ax.fill_between(m, d, np.full(m.size, L.YLIM[1] * 10), facecolor=color,
                    alpha=0.16, edgecolor="none", zorder=1.6)
    main, = ax.plot(m, d, color=color, lw=2.4, zorder=5, path_effects=HALO)
    legend = [(main, rf"excluded, {cl}\% CL")]

    for other, style in zip(others, ("--", ":", "-.")):
        mo, do = limit_curve(results["binnings"][other], cl)
        line, = ax.plot(mo, do, color=COLORS[other], lw=1.6, ls=style, zorder=5)
        legend.append((line, TITLES[other]))

    levels, improvement = L.closed_levels(entry)
    print(f"{name}: chi2_null - chi2_min = {improvement:.2f}; "
          f"closed at {[int(100 * v) for v in levels] or 'no'} % CL (2 dof)")
    if levels:
        best = L.draw_preferred(ax, entry, d_grid=results["d_grid"],
                                levels=levels, color=PREFERRED_COLOR)
        ax.plot(*best, marker="P", markersize=8, markeredgewidth=0.8,
                color=PREFERRED_COLOR, markeredgecolor="white", zorder=6)
        patch = plt.Rectangle((0, 0), 1, 1, facecolor=PREFERRED_COLOR,
                              alpha=0.45, edgecolor=PREFERRED_COLOR)
        legend.append((patch, "preferred, "
                       + " / ".join(str(int(100 * v)) for v in levels)
                       + r"\% CL" + (" (solid / dashed)" if len(levels) > 1 else "")))
        print(f"  best fit: m_N = {best[0]:.0f} MeV, d_mu = {best[1]:.3e} GeV^-1")

    if show_legends:
        mb = [(handles[k], lab) for k, lab in (("EnuQE", r"$E_\nu^{\rm QE}$"),
                                               ("CosTheta", r"$\cos\theta$"))
              if k in handles]
        if mb:
            leg = ax.legend(*zip(*mb), title=r"MiniBooNE 95\% CL",
                            loc="lower center", bbox_to_anchor=(0.42, 0.01),
                            fontsize=8, title_fontsize=8, frameon=True, framealpha=0.9,
                            edgecolor="none", facecolor=P.SURFACE, ncol=2,
                            columnspacing=0.7, handletextpad=0.5)
            ax.add_artist(leg)
        mv = [(handles[k], k) for k in ("ME FHC", "ME RHC") if k in handles]
        if mv:
            leg = ax.legend(*zip(*mv), title=r"MINER$\nu$A 95\% CL",
                            loc="lower right", fontsize=8, title_fontsize=8,
                            frameon=True, framealpha=0.9,
                            edgecolor="none", facecolor=P.SURFACE)
            ax.add_artist(leg)

    leg = ax.legend(*zip(*legend), loc="upper left",
                    bbox_to_anchor=(0.015, 0.995), fontsize=8.5, frameon=True,
                    framealpha=0.85, edgecolor="none", facecolor=P.SURFACE,
                    title=TITLES[name] + f", {entry['nbins']} bins",
                    title_fontsize=8.5)
    leg._legend_box.align = "left"


def draw_summary(ax, results, energy, cl):
    """Both tests on one plane: two limits and two 68% CL preferred regions."""

    handles = L.draw_background(ax, miniboone_alpha=MINIBOONE_ALPHA)
    legend = []
    for name in (energy, "angle"):
        m, d = limit_curve(results["binnings"][name], cl)
        ax.fill_between(m, d, np.full(m.size, L.YLIM[1] * 10),
                        facecolor=COLORS[name], alpha=0.12, edgecolor="none",
                        zorder=1.6)
        line, = ax.plot(m, d, color=COLORS[name], lw=2.4, zorder=5,
                        path_effects=HALO)
        legend.append((line, rf"{TITLES[name]}, excluded {cl}\% CL"))
    # counting limit from the one-proton bin (scripts/proton_bin_limit.py)
    path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                        "data", "limits_one_proton.json")
    if str(cl) == "95" and os.path.exists(path):
        with open(path) as handle:
            one = json.load(handle)
        keep = [(m, d) for m, d in zip(one["masses"], one["limit_95"]) if d]
        line, = ax.plot(1e3 * np.array([k[0] for k in keep]),
                        [k[1] for k in keep], color=COLORS["inclusive"], lw=1.4,
                        ls="--", zorder=5)
        legend.append((line, r"one-proton count, excluded 95\% CL"))
    for name, hatch in ((energy, None), ("angle", "///")):
        entry = results["binnings"][name]
        levels, _ = L.closed_levels(entry, levels=(0.68,))
        if not levels:
            continue
        mass, d_grid, delta, thresholds = L.preferred_region(
            entry, d_grid=results["d_grid"], levels=levels)
        if hatch is None:
            ax.contourf(mass, d_grid, delta, levels=[0.0, thresholds[0]],
                        colors=[PREFERRED_COLOR], alpha=0.45, zorder=3)
            patch = plt.Rectangle((0, 0), 1, 1, facecolor=PREFERRED_COLOR,
                                  alpha=0.45, edgecolor=PREFERRED_COLOR)
        else:
            with plt.rc_context({"hatch.color": COLORS["angle"],
                                 "hatch.linewidth": 0.7}):
                ax.contourf(mass, d_grid, delta, levels=[0.0, thresholds[0]],
                            colors="none", hatches=[hatch], zorder=3.2)
            patch = plt.Rectangle((0, 0), 1, 1, facecolor="none", hatch=hatch,
                                  edgecolor=COLORS["angle"], linewidth=1.0)
        ax.contour(mass, d_grid, delta, levels=thresholds,
                   colors=[PREFERRED_COLOR if hatch is None else COLORS["angle"]],
                   linewidths=1.8, linestyles=["-" if hatch is None else "--"],
                   zorder=3.3)
        legend.append((patch, rf"{TITLES[name]}, preferred 68\% CL"))

    mb = [(handles[k], lab) for k, lab in (("EnuQE", r"$E_\nu^{\rm QE}$"),
                                           ("CosTheta", r"$\cos\theta$"))
          if k in handles]
    if mb:
        ax.add_artist(ax.legend(*zip(*mb), title=r"MiniBooNE 95\% CL",
                                loc="lower center", bbox_to_anchor=(0.42, 0.01),
                                fontsize=8, title_fontsize=8, frameon=True, framealpha=0.9,
                            edgecolor="none", facecolor=P.SURFACE,
                                ncol=2, columnspacing=0.7, handletextpad=0.5))
    mv = [(handles[k], k) for k in ("ME FHC", "ME RHC") if k in handles]
    if mv:
        ax.add_artist(ax.legend(*zip(*mv), title=r"MINER$\nu$A 95\% CL",
                                loc="lower right", fontsize=8, title_fontsize=8,
                                frameon=True, framealpha=0.9,
                            edgecolor="none", facecolor=P.SURFACE))
    leg = ax.legend(*zip(*legend), loc="upper left",
                    bbox_to_anchor=(0.015, 0.995), fontsize=8, frameon=True,
                    framealpha=0.85, edgecolor="none", facecolor=P.SURFACE,
                    title=r"This work, MicroBooNE $1\gamma$", title_fontsize=8.5)
    leg._legend_box.align = "left"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limits", default=os.path.join(REPO, "data/limits.json"))
    parser.add_argument("--panels", nargs="+", default=["coarse", "angle"],
                        choices=list(TITLES))
    parser.add_argument("--cl", default="95", choices=["90", "95"])
    parser.add_argument("--outdir", default=os.path.join(REPO, "figures"))
    parser.add_argument("--name", default="final_regions_energy_angle")
    parser.add_argument("--summary", action="store_true",
                        help="one plane with both limits and both 68%% CL regions")
    args = parser.parse_args()

    P.use_style()
    results = L.load_results(args.limits)

    if args.summary:
        fig, ax = plt.subplots(figsize=(6.2, 4.6))
        draw_summary(ax, results, args.panels[0], args.cl)
        ax.set_title(r"Dirac HNL, $d_{\tau \mathcal{N}} = 0$", fontsize=9.5, pad=8)
        stem = os.path.join(args.outdir, args.name)
        for ext in ("pdf", "png"):
            fig.savefig(f"{stem}.{ext}")
        print(f"wrote {stem}.pdf / .png")
        return 0

    n = len(args.panels)
    fig, axes = plt.subplots(1, n, figsize=(6.2 * n, 4.6), sharey=True,
                             squeeze=False)
    for i, (ax, name) in enumerate(zip(axes[0], args.panels)):
        others = [p for p in args.panels if p != name]
        draw_panel(ax, results, name, args.cl, others=others)
        if i:
            ax.set_ylabel("")
    fig.suptitle(r"Dirac HNL, $d_{\tau \mathcal{N}} = 0$, MicroBooNE "
                 r"$6.34 \times 10^{20}$ POT", fontsize=9.5, y=0.97)
    fig.subplots_adjust(wspace=0.05)

    os.makedirs(args.outdir, exist_ok=True)
    stem = os.path.join(args.outdir, args.name)
    for ext in ("pdf", "png"):
        fig.savefig(f"{stem}.{ext}")
    print(f"wrote {stem}.pdf / .png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
