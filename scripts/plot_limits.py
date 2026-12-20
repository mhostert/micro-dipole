"""Draw the (m_N, d_mu) exclusion plot, following nu-dipole's final_limits.pdf.

Reads ``data/limits.json`` from ``scripts/compute_limits.py``.
"""

from __future__ import annotations

import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bnb_dipole import limits as L
from bnb_dipole import plotting as P

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

UBOONE_COLOR = "darkorange"
SPECTRUM_LABELS = {"fine": r"$1\gamma0p$ energy", "coarse": r"$1\gamma0p$ energy, 7 bins",
                   "angle": r"$1\gamma0p$ angle", "inclusive": r"$1\gamma Xp$ energy"}
PREFERRED_COLOR = P.BLUE      # steelblue, the first entry of the shared palette


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limits", default=os.path.join(REPO, "data/limits.json"))
    parser.add_argument("--binning", default="fine",
                        choices=["fine", "coarse", "angle", "inclusive"])
    parser.add_argument("--overlay", nargs="*", default=[],
                        choices=["fine", "coarse", "angle", "inclusive"],
                        help="other fitted spectra whose limit is drawn as a line")
    parser.add_argument("--cl", default="95", choices=["90", "95"])
    parser.add_argument("--outdir", default=os.path.join(REPO, "figures"))
    parser.add_argument("--name", default="final_exclusion_plane")
    parser.add_argument("--by-region", action="store_true",
                        help="also draw the dirt/dump/detector decomposition")
    parser.add_argument("--no-preferred", action="store_true",
                        help="omit the region the fit prefers")
    parser.add_argument("--no-background", action="store_true",
                        help="drop the external constraints; for models they do "
                             "not apply to, such as 3+2")
    parser.add_argument("--xlim", type=float, nargs=2, default=None)
    parser.add_argument("--ylim", type=float, nargs=2, default=None)
    parser.add_argument("--xlabel", default=None)
    parser.add_argument("--ylabel", default=None)
    parser.add_argument("--title", default=None)
    parser.add_argument("--ctau-delta", type=float, default=None,
                        help="mass splitting, if the lifetime contours should "
                             "use the 3+2 width rather than the 3+1 one")
    args = parser.parse_args()

    P.use_style()
    results = L.load_results(args.limits)
    entry = results["binnings"][args.binning]

    masses = np.array(entry["masses"]) * 1e3          # GeV -> MeV
    limit = np.array(entry[f"limit_{args.cl}"], dtype=float)

    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    xlim = tuple(args.xlim) if args.xlim else L.XLIM
    ylim = tuple(args.ylim) if args.ylim else L.YLIM
    if args.no_background:
        handles = L.draw_axes_only(ax, xlim=xlim, ylim=ylim,
                                   xlabel=args.xlabel, ylabel=args.ylabel,
                                   ctau_delta=args.ctau_delta)
    else:
        handles = L.draw_background(ax)

    # -- this analysis -----------------------------------------------------
    finite = np.isfinite(limit)
    # zorder 1.6 puts the shading above the grey existing limits but below the
    # MiniBooNE preferred regions (zorder 2), which are what it is compared to.
    ax.fill_between(masses[finite], limit[finite],
                    np.full(finite.sum(), ylim[1] * 10),
                    facecolor=UBOONE_COLOR, alpha=0.20, edgecolor="none",
                    zorder=1.6)
    uboone, = ax.plot(masses[finite], limit[finite], color=UBOONE_COLOR,
                      lw=2.4, zorder=5)

    # -- the region the fit prefers ---------------------------------------
    # The data sit above prediction, so a signal is preferred rather than
    # merely tolerated; showing only the upper limit would hide that.
    preferred = None
    if not args.no_preferred and entry.get("chi2"):
        best = L.draw_preferred(ax, entry, d_grid=results["d_grid"],
                                color=PREFERRED_COLOR)
        preferred = plt.Rectangle((0, 0), 1, 1, facecolor=PREFERRED_COLOR,
                                  alpha=0.38, edgecolor=PREFERRED_COLOR)
        ax.plot(*best, marker="+", markersize=9, markeredgewidth=1.6,
                color=PREFERRED_COLOR, zorder=6)
        print(f"best fit over the plane: m_N = {best[0]:.0f} MeV, "
              f"d_mu = {best[1]:.3e} GeV^-1")
    elif not args.no_preferred:
        print("note: this limits file has no chi^2 curves, so the preferred "
              "region is not drawn; regenerate with scripts/compute_limits.py")

    if args.by_region:
        for region, style in (("dirt", "--"), ("detector", ":"), ("dump", "-.")):
            values = np.array(entry["regions"][region], dtype=float)
            ok = np.isfinite(values)
            if not ok.any():
                continue
            ax.plot(masses[ok], values[ok], color=P.ROLE_COLORS[region],
                    lw=1.2, ls=style, zorder=5,
                    label=f"{P.REGION_LABELS[region]} only")

    overlays = []
    for name, style in zip(args.overlay, ("--", ":", "-.")):
        other = results["binnings"][name]
        values = np.array(other[f"limit_{args.cl}"], dtype=float)
        ok = np.isfinite(values)
        line, = ax.plot(np.array(other["masses"])[ok] * 1e3, values[ok],
                        color=UBOONE_COLOR, lw=1.4, ls=style, zorder=5)
        overlays.append((line, SPECTRUM_LABELS[name]))

    # -- legends -----------------------------------------------------------
    mb_handles = [handles[k] for k in ("EnuQE", "CosTheta") if k in handles]
    mb_labels = [lab for k, lab in (("EnuQE", r"$E_\nu^{\rm QE}$"),
                                    ("CosTheta", r"$\cos\theta$")) if k in handles]
    if mb_handles:
        leg_mb = ax.legend(mb_handles, mb_labels, title=r"MiniBooNE 95\% CL",
                           loc="lower center", bbox_to_anchor=(0.42, 0.01),
                           fontsize=8, title_fontsize=8, frameon=False,
                           ncol=2, columnspacing=0.7, handletextpad=0.5)
        leg_mb._legend_box.align = "left"
        ax.add_artist(leg_mb)

    mv_handles = [handles[k] for k in ("ME FHC", "ME RHC") if k in handles]
    mv_labels = [k for k in ("ME FHC", "ME RHC") if k in handles]
    if mv_handles:
        leg_mv = ax.legend(mv_handles, mv_labels, title=r"MINER$\nu$A 95\% CL",
                           loc="lower right", fontsize=8, title_fontsize=8,
                           frameon=False)
        leg_mv._legend_box.align = "right"
        ax.add_artist(leg_mv)

    main_handles = [uboone]
    main_labels = [rf"excluded, {args.cl}\% CL"
                   + (f" ({SPECTRUM_LABELS[args.binning]})" if overlays else "")]
    if preferred is not None:
        main_handles.append(preferred)
        main_labels.append(r"preferred, 68 / 95\% CL")
    if args.by_region:
        for region, style in (("dirt", "--"), ("detector", ":"), ("dump", "-.")):
            values = np.array(entry["regions"][region], dtype=float)
            if not np.isfinite(values).any():
                continue
            proxy, = ax.plot([], [], color=P.ROLE_COLORS[region], lw=1.2, ls=style)
            main_handles.append(proxy)
            main_labels.append(f"{P.REGION_LABELS[region]} only")
    for line, label in overlays:
        main_handles.append(line)
        main_labels.append(label)
    loc = "upper left" if (args.by_region or overlays) else (0.03, 0.88)
    leg_main = ax.legend(main_handles, main_labels, loc=loc,
                         bbox_to_anchor=(0.015, 0.995) if (args.by_region or overlays) else None,
                         fontsize=8.5,
                         frameon=True, framealpha=0.85, edgecolor="none",
                         facecolor=P.SURFACE,
                         title=r"This work, MicroBooNE $1\gamma$",
                         title_fontsize=8.5)
    leg_main._legend_box.align = "left"

    ax.set_title(args.title if args.title is not None
                 else r"$d_{\tau \mathcal{N}} = 0$", fontsize=9.5, pad=8)

    os.makedirs(args.outdir, exist_ok=True)
    stem = os.path.join(args.outdir, args.name)
    for ext in ("pdf", "png"):
        fig.savefig(f"{stem}.{ext}")
    print(f"wrote {stem}.pdf / .png")

    print(f"\n{args.binning} binning, {args.cl}% CL:")
    for m, d in zip(masses, limit):
        print(f"  m_N = {m:7.1f} MeV   d_mu < {d:.3e} GeV^-1")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
