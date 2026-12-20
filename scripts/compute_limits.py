"""Scan the coupling at every simulated mass and write the exclusion curves.

Produces ``data/limits.json``, consumed by ``scripts/plot_limits.py`` and by
the notebook.  Four released spectra are fitted separately: the two binnings
of the 1gamma0p shower energy, the 1gamma0p shower angle, and the shower energy
of the inclusive 1gammaXp sample.  Each is run at 90% and 95% CL, with the
per-region decomposition and the flux, proton-veto, and Majorana variations.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from bnb_dipole import analysis, hepdata, stats
from bnb_dipole import constants as c
from bnb_dipole.events import majorana_from_dirac
from bnb_dipole.model import Dipole32Model, DipoleModel
from bnb_dipole.response import default_response

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

REGIONS = ("detector", "dirt", "dump")

FLUX_MODELS = {"uniform": None, "collimated": 0.0, "default": 0.02,
               "divergent": 0.04}
"""Off-axis flux models: a uniform cone, and pion divergences of 0, 20 and
40 mrad in ``bnb_dipole.flux.OffAxisModel``."""


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest",
                        default=os.path.join(REPO, "data/sim/v3/scan_manifest_dirac.json"))
    parser.add_argument("--out", default=os.path.join(REPO, "data/limits.json"))
    parser.add_argument("--model", default="3+1", choices=["3+1", "3+2"],
                        help="which manifest format to read")
    parser.add_argument("--energy-resolution", type=float, default=0.15)
    parser.add_argument("--n-coupling", type=int, default=80)
    args = parser.parse_args()

    with open(args.manifest) as handle:
        manifest = json.load(handle)

    d_grid = np.geomspace(3e-9, 3e-5, args.n_coupling)

    out = {
        "model": args.model,
        "pot": c.POT_PHOTON_SEARCH,
        "energy_resolution": args.energy_resolution,
        "d_grid": d_grid.tolist(),
        "binnings": {},
    }

    searches = {"fine": ("energy", hepdata.photon_search(binning="fine")),
                "coarse": ("energy", hepdata.photon_search(binning="coarse")),
                "angle": ("angle", hepdata.angle_search()),
                "inclusive": ("inclusive", hepdata.inclusive_search())}
    for binning, (observable, search) in searches.items():
        spectrum = search["spectrum"]
        edges = spectrum.edges
        response = default_response(efficiency=search["efficiency"],
                                    energy_resolution=args.energy_resolution)
        fit = stats.build_fit(spectrum, search["covariance_constrained"],
                              background_column=search["background_column"])

        entry = {
            "nbins": spectrum.nbins,
            "edges": edges.tolist(),
            "chi2_null": fit.chi2_null,
            "pvalue_null": fit.gof_pvalue(),
            "masses": [],
            "limit_90": [],
            "limit_95": [],
            "best_d": [],
            "delta_chi2_best": [],
            "chi2": [],
            "regions": {r: [] for r in REGIONS},
            "n_events": [],
            "n_attempts": [],
            "n_effective": [],
            "limit_90_flux": {name: [] for name in FLUX_MODELS},
            "limit_90_majorana": [],
            "limit_95_majorana": [],
            "limit_90_no_proton_veto": [],
        }

        print(f"\n=== {binning} binning: {spectrum.nbins} bins, "
              f"chi2_null = {fit.chi2_null:.2f}, p = {fit.gof_pvalue():.4f} ===")

        for key in sorted(manifest, key=lambda k: manifest[k]["m4"]):
            record = manifest[key]
            m4 = record["m4"]
            if args.model == "3+2":
                reference = Dipole32Model(
                    m4=m4, delta=record["delta"], d_mu5=record["d_mu5"],
                    d_45=record["d_45"],
                    hnl_type=record.get("hnl_type", "dirac"))
            else:
                reference = DipoleModel(m4=m4, d_mu=record["d_ref"],
                                        hnl_type=record.get("hnl_type", "dirac"))
            stems = [os.path.join(REPO, v) for v in record["stems"]]
            events = analysis.load_mass_point(stems, reference)

            # one chi^2 curve serves both confidence levels
            res = analysis.limit_for_mass(events, reference, fit, response,
                                          edges, d_grid, cl=0.90, cls=(0.95,), observable=observable)

            entry["masses"].append(m4)
            entry["n_events"].append(len(events))
            entry["n_attempts"].append(events.n_generated)
            entry["limit_90"].append(res.upper_limits[0.90])
            entry["limit_95"].append(res.upper_limits[0.95])
            entry["best_d"].append(res.best_d)
            entry["delta_chi2_best"].append(fit.chi2_null - res.best_chi2)
            # the whole curve, so the *preferred* region can be contoured later
            entry["chi2"].append(res.chi2.tolist())

            # Monte Carlo statistics of the selected sample at the limit
            w = analysis.selection_weights(
                events, reference, reference.rescaled(res.upper_limits[0.90])
                if np.isfinite(res.upper_limits[0.90]) else reference,
                proton_veto=observable != "inclusive")
            w = w * (response.inclusive_selection_efficiency(events)
                     if observable == "inclusive"
                     else response.selection_efficiency(events))
            entry["n_effective"].append(
                float(w.sum() ** 2 / np.sum(w**2)) if w.sum() > 0 else 0.0)

            # the off-axis flux model
            for name, divergence in FLUX_MODELS.items():
                if name == "default":
                    entry["limit_90_flux"][name].append(res.upper_limits[0.90])
                    continue
                varied = analysis.load_mass_point(
                    stems, reference,
                    flux_model="uniform" if divergence is None else divergence)
                alt = analysis.limit_for_mass(varied, reference, fit, response,
                                              edges, d_grid, cl=0.90, observable=observable)
                entry["limit_90_flux"][name].append(alt.upper_limit)

            # the 1gamma0p proton veto on upscattering in the argon
            alt = analysis.limit_for_mass(events, reference, fit, response,
                                          edges, d_grid, cl=0.90,
                                          proton_veto=False, observable=observable)
            entry["limit_90_no_proton_veto"].append(alt.upper_limit)

            # Majorana HNL: twice the width, isotropic decay, same production
            if args.model == "3+1":
                maj = analysis.limit_for_mass(
                    majorana_from_dirac(events), reference, fit, response,
                    edges, d_grid, cl=0.90, cls=(0.95,), hnl_type="majorana", observable=observable)
                entry["limit_90_majorana"].append(maj.upper_limits[0.90])
                entry["limit_95_majorana"].append(maj.upper_limits[0.95])

            for region in REGIONS:
                subset = events.by_region(region)
                if len(subset) == 0:
                    entry["regions"][region].append(np.inf)
                    continue
                sub = analysis.limit_for_mass(subset, reference, fit, response,
                                              edges, d_grid, cl=0.95, observable=observable)
                entry["regions"][region].append(sub.upper_limit)

            print(f"  m_N = {m4 * 1e3:6.0f} MeV   "
                  f"90% {res.upper_limits[0.90]:.3e}   "
                  f"95% {res.upper_limits[0.95]:.3e}   "
                  f"best d {res.best_d:.2e}  "
                  f"(Delta chi2 = {fit.chi2_null - res.best_chi2:+.2f})")

        out["binnings"][binning] = entry

    # inf is not valid JSON; store as null and restore on read.
    def clean(obj):
        if isinstance(obj, float) and not np.isfinite(obj):
            return None
        if isinstance(obj, dict):
            return {k: clean(v) for k, v in obj.items()}
        if isinstance(obj, list):
            return [clean(v) for v in obj]
        return obj

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as handle:
        json.dump(clean(out), handle, indent=2)
    print(f"\nwrote {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
