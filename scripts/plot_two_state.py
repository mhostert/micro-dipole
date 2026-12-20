"""Map the two-state fit in the (m5, Delta) plane.

Each cell shows the improvement over the background-only hypothesis,
``chi2_null - chi2_min``, with the lifetime and the production coupling
profiled.  Input: ``data/two_state_scan.npz`` from ``scan_two_state.py``.

    python scripts/plot_two_state.py
"""
from __future__ import annotations

import argparse
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bnb_dipole import plotting as P

TITLES = {"coarse": r"$1\gamma0p$ shower energy, 7 bins",
          "fine": r"$1\gamma0p$ shower energy, 12 bins",
          "angle": r"$1\gamma0p$ shower angle, 9 bins"}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scan", default=os.path.join(REPO, "data", "two_state_scan.npz"))
    parser.add_argument("--outdir", default=os.path.join(REPO, "figures"))
    parser.add_argument("--name", default="two_state_delta_chi2")
    args = parser.parse_args()

    scan = np.load(args.scan)
    masses, deltas = 1e3 * scan["masses"], scan["deltas"]
    labels = [f"{d:g}" if np.isfinite(d) else r"$m_4 = 0$" for d in deltas]

    P.use_style()
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 4.6), sharey=True,
                             gridspec_kw=dict(wspace=0.06))
    for ax, name in zip(axes, ("coarse", "fine", "angle")):
        gain = float(scan[f"chi2_null_{name}"]) - scan[f"chi2_min_{name}"].min(axis=2)
        image = ax.imshow(gain.T, origin="lower", aspect="auto", cmap="YlGnBu",
                          vmin=0.0, vmax=max(gain.max(), 1.0))
        for i in range(gain.shape[0]):
            for j in range(gain.shape[1]):
                dark = gain[i, j] > 0.55 * gain.max()
                ax.text(i, j, f"{gain[i, j]:.1f}", ha="center", va="center",
                        fontsize=5.6, color="white" if dark else P.INK)
        i, j = np.unravel_index(np.argmax(gain), gain.shape)
        ax.add_patch(plt.Rectangle((i - 0.5, j - 0.5), 1, 1, fill=False,
                                   edgecolor="#d95f02", linewidth=2.0))
        ax.set_xticks(range(len(masses)))
        ax.set_xticklabels([f"{m:.0f}" for m in masses], rotation=90, fontsize=7)
        ax.set_xlabel(r"$m_5$ [MeV]")
        ax.set_title(TITLES[name] + rf", $\chi^2_{{\rm null}} = {float(scan[f'chi2_null_{name}']):.1f}$",
                     fontsize=9.5)
        ax.grid(False)
        ax.tick_params(which="both", length=0)
        bar = fig.colorbar(image, ax=ax, pad=0.02, fraction=0.05)
        if name == "angle":
            bar.set_label(r"$\chi^2_{\rm null} - \chi^2_{\rm min}$", fontsize=9)
    axes[0].set_yticks(range(len(deltas)))
    axes[0].set_yticklabels(labels, fontsize=8)
    axes[0].set_ylabel(r"$\Delta = (m_5 - m_4)/m_4$")

    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.outdir, f"{args.name}.{ext}"), dpi=200,
                    bbox_inches="tight")
    print(f"wrote {os.path.join(args.outdir, args.name)}.pdf / .png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
