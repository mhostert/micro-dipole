"""Draw the MicroBooNE 1gamma0p spectra with dipole-portal predictions.

One panel per spectrum (shower energy and shower angle), each with the excess
over the constrained background below it.  Four signal points are drawn on
both spectra: the best fits of our energy and angle fits, and the two
MiniBooNE benchmarks of arXiv:2501.09840.

    python scripts/plot_spectra.py                  # 7-bin energy and angle
    python scripts/plot_spectra.py --energy fine    # 12-bin energy and angle
"""
from __future__ import annotations

import argparse
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from bnb_dipole import analysis, hepdata, stats
from bnb_dipole import constants as c
from bnb_dipole import plotting as P
from bnb_dipole.model import DipoleModel
from bnb_dipole.response import default_response

BACKGROUND = "#c9c7c0"
POINTS = {
    "ub_energy": dict(color="#d95f02", ls="-", lw=2.0),
    "ub_angle": dict(color="#7b1e1e", ls="-", lw=2.0),
    "mb_energy": dict(color="#e7298a", ls="--", lw=1.6),
    "mb_angle": dict(color="#1b9e77", ls="--", lw=1.6),
    "two_energy": dict(color="#1e3a8a", ls="-", lw=2.0),
    "two_common": dict(color="#0e9aa7", ls="-.", lw=2.0),
}


def best_fit(results, name):
    """Mass and coupling of the global chi^2 minimum of one spectrum."""

    entry = results["binnings"][name]
    chi2 = np.array(entry["chi2"], dtype=float)
    i, j = np.unravel_index(np.nanargmin(chi2), chi2.shape)
    return entry["masses"][i], results["d_grid"][j]


def coupling_label(d):
    exponent = int(np.floor(np.log10(d)))
    return rf"{d / 10**exponent:.1f}\times10^{{{exponent}}}"


def point_label(prefix, mass, d):
    return (rf"{prefix}: $m_N = {1e3 * mass:.0f}$ MeV, "
            rf"$d_\mu = {coupling_label(d)}$ GeV$^{{-1}}$")


def two_state_label(prefix, m5, delta, ctau, d):
    return (rf"{prefix}: $m_5 = {1e3 * m5:.0f}$ MeV, $\Delta = {delta:g}$, "
            rf"$c\tau = {ctau:.2g}$ m, $d_{{\mu5}} = {coupling_label(d)}$ GeV$^{{-1}}$")


def two_state_points(path, energy):
    """Best two-state point of the energy fit, and a point common to both spectra.

    The common point minimizes the sum of the energy and angle ``chi^2``.  The
    sum is not a test statistic, since the spectra share events.  It only
    locates a point that suits both.  Along the lifetime the fit is nearly
    degenerate in ``d_mu5^2 / (c tau)``, and we take the smallest coupling
    within one unit of the minimum.
    """

    from bnb_dipole import stats

    scan = np.load(path)
    masses, deltas, ctaus = scan["masses"], scan["deltas"], scan["ctaus"]
    chi2 = scan[f"chi2_min_{energy}"]
    i, j, k = np.unravel_index(np.argmin(chi2), chi2.shape)
    out = {"two_energy": ("Two states, energy best fit", masses[i], deltas[j],
                          ctaus[k], scan[f"best_d_{energy}"][i, j, k])}

    fits = {}
    for name, search in ((energy, hepdata.photon_search(binning=energy)),
                         ("angle", hepdata.angle_search())):
        fits[name] = stats.build_fit(search["spectrum"], search["covariance_constrained"],
                                     background_column=search["background_column"])
    amplitude = (scan["d_grid"][::3] / float(scan["d_unit"])) ** 2
    total = np.full(chi2.shape, np.inf)
    coupling = np.zeros(chi2.shape)
    for index in np.ndindex(chi2.shape):
        te = scan[f"template_{energy}"][index]
        ta = scan["template_angle"][index]
        if te.sum() <= 0:
            continue
        keep = amplitude * te.sum() < 500
        values = [fits[energy].chi2(a * te) + fits["angle"].chi2(a * ta)
                  for a in amplitude[keep]]
        n = int(np.argmin(values))
        total[index] = values[n]
        coupling[index] = scan["d_grid"][::3][keep][n]
    i, j, k = np.unravel_index(np.argmin(total), total.shape)
    near = np.nonzero(total[i, j] < total[i, j, k] + 1.0)[0]
    k = near[np.argmin(coupling[i, j, near])]
    out["two_common"] = ("Two states, common point", masses[i], deltas[j],
                         ctaus[k], coupling[i, j, k])
    return out


def display_edges(edges, overflow):
    """Edges with a trailing overflow bin drawn at the width of the others."""

    edges = np.asarray(edges, dtype=float)
    if not overflow:
        return edges
    out = edges.copy()
    out[-1] = out[-2] + (out[-2] - out[-3])
    return out


def draw(ax, ax_low, search, observable, signals, overflow, xlabel, title):
    spectrum = search["spectrum"]
    fit = stats.build_fit(spectrum, search["covariance_constrained"],
                          background_column=search["background_column"])
    edges = display_edges(spectrum.edges, overflow)
    sigma = np.sqrt(np.diag(fit.systematics))

    # top: data, background, background + signal
    P.step_histogram(ax, edges, fit.background, color=P.INK_SECONDARY, lw=1.0)
    ax.fill_between(edges, 0, np.append(fit.background, fit.background[-1]),
                    step="post", color=BACKGROUND, alpha=0.55, linewidth=0,
                    zorder=1)
    lo = np.append(fit.background - sigma, (fit.background - sigma)[-1])
    hi = np.append(fit.background + sigma, (fit.background + sigma)[-1])
    ax.fill_between(edges, lo, hi, step="post", facecolor="none",
                    edgecolor=P.INK_SECONDARY, hatch="////", linewidth=0,
                    zorder=2)
    handles = [
        (plt.Rectangle((0, 0), 1, 1, facecolor=BACKGROUND, alpha=0.55,
                       edgecolor=P.INK_SECONDARY, hatch="////", linewidth=0.6),
         rf"prediction, $\chi^2 = {fit.chi2_null:.1f}$"),
    ]
    for key, (label, counts) in signals.items():
        style = POINTS[key]
        line = P.step_histogram(ax, edges, fit.background + counts, zorder=4,
                                **style)
        P.step_histogram(ax_low, edges, counts, zorder=4, **style)
        handles.append((line, rf"$\chi^2 = {fit.chi2(counts):.1f}$"))
    data = P.data_points(ax, edges, fit.data, label=None, markersize=4.5)
    handles.insert(0, (data, "BNB data"))

    # bottom: excess over the background, with the total uncertainty
    total = np.sqrt(sigma**2 + np.maximum(fit.data, 1.0))
    ax_low.fill_between(edges, np.append(-sigma, -sigma[-1]),
                        np.append(sigma, sigma[-1]), step="post",
                        facecolor="none", edgecolor=P.INK_SECONDARY,
                        hatch="////", linewidth=0, zorder=1)
    ax_low.axhline(0.0, color=P.INK_SECONDARY, lw=0.8)
    P.data_points(ax_low, edges, fit.data - fit.background,
                  yerr=np.sqrt(np.maximum(fit.data, 1.0)), label=None,
                  markersize=4.5)

    top = max((fit.data + np.sqrt(fit.data)).max(),
              max((fit.background + s[1]).max() for s in signals.values()))
    ax.set_ylim(0, 1.45 * top)
    ax.set_xlim(edges[0], edges[-1])
    ax.set_ylabel("Events per bin")
    ax.set_title(title, fontsize=10)
    ax.legend(*zip(*handles), loc="upper left", fontsize=8.5, frameon=False,
              ncol=3, handlelength=2.0, labelspacing=0.4, columnspacing=1.2)
    span = max(np.abs(fit.data - fit.background).max() + total.max(),
               max(s[1].max() for s in signals.values()))
    ax_low.set_ylim(-0.75 * span, 1.1 * span)
    ax_low.set_ylabel("Data $-$ prediction")
    ax_low.set_xlabel(xlabel)
    if overflow:
        ticks = edges[:-1]
        ax_low.set_xticks(ticks)
        ax_low.set_xticklabels([f"{t:.0f}" for t in ticks])
        ax_low.text(0.5 * (edges[-2] + edges[-1]), -0.7 * span, "overflow",
                    ha="center", va="bottom", fontsize=7.5,
                    color=P.INK_SECONDARY)
    return fit


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--limits", default=os.path.join(REPO, "data", "limits.json"))
    parser.add_argument("--manifest", default=os.path.join(
        REPO, "data", "sim", "v3", "scan_manifest_dirac.json"))
    parser.add_argument("--energy", default="coarse", choices=("coarse", "fine"))
    parser.add_argument("--outdir", default=os.path.join(REPO, "figures"))
    parser.add_argument("--name", default=None)
    parser.add_argument("--two-state", action="store_true",
                        help="compare the single-HNL best fit with the two-state model")
    parser.add_argument("--scan", default=os.path.join(REPO, "data", "two_state_scan.npz"))
    args = parser.parse_args()

    with open(args.limits) as handle:
        results = json.load(handle)
    with open(args.manifest) as handle:
        manifest = json.load(handle)

    points = {
        "ub_energy": ("MicroBooNE energy best fit", *best_fit(results, args.energy)),
        "ub_angle": ("MicroBooNE angle best fit", *best_fit(results, "angle")),
        "mb_energy": ("MiniBooNE energy fit", *c.BENCHMARK_ENERGY_FIT),
        "mb_angle": ("MiniBooNE angle fit", *c.BENCHMARK_ANGLE_FIT),
    }
    searches = {"energy": hepdata.photon_search(binning=args.energy),
                "angle": hepdata.angle_search()}
    two = {}
    if args.two_state:
        two = two_state_points(args.scan, args.energy)
        points = {"ub_energy": points["ub_energy"], "ub_angle": points["ub_angle"]}
        points["ub_energy"] = ("One HNL, energy best fit", *points["ub_energy"][1:])
        points["ub_angle"] = ("One HNL, angle best fit", *points["ub_angle"][1:])

    by_mass = {record["m4"]: record for record in manifest.values()}
    events = {}
    signals = {name: {} for name in searches}
    for key, (prefix, mass, d) in points.items():
        record = by_mass[min(by_mass, key=lambda m: abs(m - mass))]
        reference = DipoleModel(m4=record["m4"], d_mu=record["d_ref"])
        if record["m4"] not in events:
            stems = [os.path.join(REPO, s) for s in record["stems"]]
            events[record["m4"]] = analysis.load_mass_point(stems, reference)
        target = DipoleModel(m4=record["m4"], d_mu=d)
        for name, search in searches.items():
            response = default_response(efficiency=search["efficiency"])
            counts = analysis.PREDICTORS[name](
                events[record["m4"]], reference, target, response,
                search["spectrum"].edges)
            signals[name][key] = (point_label(prefix, mass, d), counts)
            print(f"{prefix:28s} {name:6s} {counts.sum():7.1f} events")

    for key, (prefix, m5, delta, ctau, d) in two.items():
        from bnb_dipole import two_state

        record = by_mass[min(by_mass, key=lambda m: abs(m - m5))]
        reference = DipoleModel(m4=record["m4"], d_mu=record["d_ref"])
        if record["m4"] not in events:
            stems = [os.path.join(REPO, s) for s in record["stems"]]
            events[record["m4"]] = analysis.load_mass_point(stems, reference)
        fraction = float(two_state.photon_fraction(delta)) if np.isfinite(delta) else 1.0
        scaled = two_state.scaled_photon(events[record["m4"]], fraction)
        w = two_state.weights(scaled, reference, ctau) * (d / record["d_ref"]) ** 2
        for name, search in searches.items():
            response = default_response(efficiency=search["efficiency"])
            method = response.angle_spectrum if name == "angle" else response.energy_spectrum
            counts = method(scaled, search["spectrum"].edges, weights=w)
            signals[name][key] = (two_state_label(prefix, m5, delta, ctau, d), counts)
            print(f"{prefix:28s} {name:6s} {counts.sum():7.1f} events")
    points = {**points, **two}

    P.use_style()
    fig, axes = plt.subplots(
        2, 2, figsize=(11.0, 5.4), sharex="col",
        gridspec_kw=dict(height_ratios=(3, 1.25), hspace=0.06, wspace=0.2))
    nbins = searches["energy"]["spectrum"].nbins
    fits = {
        "energy": draw(axes[0, 0], axes[1, 0], searches["energy"], "energy",
                       signals["energy"], True,
                       "Reconstructed shower energy [MeV]",
                       rf"$1\gamma0p$ shower energy, {nbins} bins"),
        "angle": draw(axes[0, 1], axes[1, 1], searches["angle"], "angle",
                      signals["angle"], False,
                      r"Reconstructed shower $\cos\theta$",
                      r"$1\gamma0p$ shower angle, 9 bins"),
    }
    for name, fit in fits.items():
        for key, (label, counts) in signals[name].items():
            print(f"{name:6s} {key:10s} chi2 {fit.chi2(counts):6.2f}  (null {fit.chi2_null:.2f})")

    lines = [(plt.Line2D([], [], **POINTS[key]), signals["energy"][key][0])
             for key in points]
    fig.legend(*zip(*lines), loc="lower center", bbox_to_anchor=(0.5, 0.93),
               ncol=1 if two else 2, fontsize=9, frameon=False, columnspacing=2.5,
               title=r"Dirac HNL, MicroBooNE $6.34\times10^{20}$ POT",
               title_fontsize=10)

    name = args.name or ("spectra_best_fits" if args.energy == "coarse"
                         else "spectra_best_fits_12bins")
    if args.two_state and not args.name:
        name = name.replace("best_fits", "two_state")
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(args.outdir, f"{name}.{ext}"), dpi=200,
                    bbox_inches="tight")
    print(f"wrote {os.path.join(args.outdir, name)}.pdf / .png")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
