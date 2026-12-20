"""Scan the two-state dipole model against the MicroBooNE 1gamma0p spectra.

The prediction comes from the single-HNL events at ``m_N = m5`` with the
photon four-momentum scaled by ``f = 1 - m4^2/m5^2`` and a free lifetime
(see ``bnb_dipole.two_state``).  For every ``(m5, Delta, c tau)`` the script
stores the selected spectra at a fixed production coupling, and the fit over
``d_mu5`` of each spectrum.

    python scripts/scan_two_state.py --jobs 12
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)

import numpy as np

D_UNIT = 1e-7
"""Production coupling of the stored templates [GeV^-1]."""

DELTAS = np.array([0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.5,
                   5.0, np.inf])
"""``(m5 - m4)/m4``.  The last entry is a massless daughter, the single-HNL photon."""

CTAUS = np.geomspace(1e-3, 1e5, 25)
"""Proper decay length of ``N5`` [m]."""

D_GRID = np.geomspace(1e-9, 1e-4, 301)
"""Production coupling ``d_mu5`` scanned in the fit [GeV^-1]."""

SPECTRA = ("coarse", "fine", "angle")


def searches():
    from bnb_dipole import hepdata

    return {"coarse": ("energy", hepdata.photon_search(binning="coarse")),
            "fine": ("energy", hepdata.photon_search(binning="fine")),
            "angle": ("angle", hepdata.angle_search())}


def templates_for_mass(record):
    """Selected spectra at ``d_mu5 = D_UNIT`` for every ``(Delta, c tau)``."""

    from bnb_dipole import analysis, two_state
    from bnb_dipole.model import DipoleModel
    from bnb_dipole.response import default_response

    reference = DipoleModel(m4=record["m4"], d_mu=record["d_ref"])
    stems = [os.path.join(REPO, s) for s in record["stems"]]
    events = analysis.load_mass_point(stems, reference)
    table = searches()
    responses = {name: default_response(efficiency=search["efficiency"])
                 for name, (_, search) in table.items()}
    unit = (D_UNIT / record["d_ref"]) ** 2

    out = {name: np.zeros((len(DELTAS), len(CTAUS), search["spectrum"].nbins))
           for name, (_, search) in table.items()}
    n_eff = np.zeros((len(DELTAS), len(CTAUS)))
    for i, delta in enumerate(DELTAS):
        fraction = float(two_state.photon_fraction(delta)) if np.isfinite(delta) else 1.0
        scaled = two_state.scaled_photon(events, fraction)
        for j, ctau in enumerate(CTAUS):
            w = two_state.weights(scaled, reference, ctau) * unit
            n_eff[i, j] = w.sum() ** 2 / max((w**2).sum(), 1e-300)
            for name, (observable, search) in table.items():
                edges = search["spectrum"].edges
                if observable == "angle":
                    out[name][i, j] = responses[name].angle_spectrum(scaled, edges, weights=w)
                else:
                    out[name][i, j] = responses[name].energy_spectrum(scaled, edges, weights=w)
    return record["m4"], out, n_eff


def fit_templates(templates):
    """Best ``chi^2`` over ``d_mu5`` and the 95% CL limit, for every cell."""

    from bnb_dipole import stats

    amplitude = (D_GRID / D_UNIT) ** 2
    results = {}
    for name, (_, search) in searches().items():
        fit = stats.build_fit(search["spectrum"], search["covariance_constrained"],
                              background_column=search["background_column"])
        shape = templates[name].shape[:3]
        chi2_min = np.zeros(shape)
        best_d = np.zeros(shape)
        limit_95 = np.full(shape, np.inf)
        for index in np.ndindex(shape):
            template = templates[name][index]
            chi2 = np.array([fit.chi2(a * template) for a in amplitude])
            k = int(np.argmin(chi2))
            chi2_min[index] = chi2[k]
            best_d[index] = D_GRID[k]
            above = np.nonzero((chi2[k:] - chi2[k]) > 2.71)[0]
            if len(above):
                hi = k + above[0]
                x = np.interp(chi2[k] + 2.71, chi2[hi - 1:hi + 1],
                              np.log(D_GRID[hi - 1:hi + 1]))
                limit_95[index] = np.exp(x)
        results[name] = dict(chi2_null=fit.chi2_null, chi2_min=chi2_min,
                             best_d=best_d, limit_95=limit_95)
    return results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", default=os.path.join(
        REPO, "data", "sim", "v3", "scan_manifest_dirac.json"))
    parser.add_argument("--out", default=os.path.join(REPO, "data", "two_state_scan.npz"))
    parser.add_argument("--jobs", type=int, default=8)
    args = parser.parse_args()

    with open(args.manifest) as handle:
        manifest = json.load(handle)
    records = sorted(manifest.values(), key=lambda r: r["m4"])

    masses, per_mass, n_eff = [], [], []
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for m5, out, neff in pool.map(templates_for_mass, records):
            masses.append(m5)
            per_mass.append(out)
            n_eff.append(neff)
            print(f"m5 = {1e3 * m5:6.0f} MeV done", flush=True)

    templates = {name: np.stack([p[name] for p in per_mass]) for name in SPECTRA}
    results = fit_templates(templates)

    arrays = dict(masses=np.array(masses), deltas=DELTAS, ctaus=CTAUS,
                  d_grid=D_GRID, d_unit=D_UNIT, n_effective=np.stack(n_eff))
    for name in SPECTRA:
        arrays[f"template_{name}"] = templates[name]
        for key, value in results[name].items():
            arrays[f"{key}_{name}"] = value
    np.savez_compressed(args.out, **arrays)
    print(f"wrote {args.out}")

    for name in SPECTRA:
        r = results[name]
        i, j, k = np.unravel_index(np.argmin(r["chi2_min"]), r["chi2_min"].shape)
        print(f"{name:7s} chi2 null {r['chi2_null']:.2f}  best {r['chi2_min'][i, j, k]:.2f} at "
              f"m5 = {1e3 * masses[i]:.0f} MeV, Delta = {DELTAS[j]}, c tau = {CTAUS[k]:.3g} m, "
              f"d_mu5 = {r['best_d'][i, j, k]:.3g} GeV^-1")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
