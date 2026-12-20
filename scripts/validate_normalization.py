"""Check the absolute rate of the simulation against a one-line estimate.

At a coupling large enough for the HNL to decay within centimetres, every HNL
made inside the active volume decays inside it, and the rate from those
vertices is

    N = POT x N_Ar x int dE Phi(E) sigma(E),

with ``Phi`` the MiniBooNE flux scaled by 1/r^2 to the TPC centre, ``N_Ar`` the
number of argon nuclei in the active volume, and ``sigma`` the DarkNews cross
section per nucleus summed over the scattering regimes and helicities that were
simulated.  The estimate uses no SIREN geometry, weighting or sampling, so it
tests the point-source normalisation, the cone, and the weights together.

    python scripts/validate_normalization.py            # runs SIREN, ~10 min
"""

from __future__ import annotations

import argparse
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from bnb_dipole import constants as c
from bnb_dipole import events as E
from bnb_dipole.flux import load_bnb_flux
from bnb_dipole.geometry import BNBGeometry, fiducial_half_widths
from bnb_dipole.model import DipoleModel
from bnb_dipole.simulate import SimulationConfig, flux_reference_distance, run

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N_AVOGADRO = 6.02214076e23
A_ARGON = 39.948


def analytic_rate(config: SimulationConfig, pot: float) -> dict:
    """POT x N_Ar x int Phi sigma, by scattering regime."""

    from siren.DNModelContainer import ModelContainer

    kwargs = config.darknews_kwargs()
    container = ModelContainer(None, nuclear_targets=["Ar40"], **kwargs)

    geom = config.geometry
    flux = load_bnb_flux("FHC")                       # nu / cm^2 / GeV / POT at MB
    scale = (flux_reference_distance(geom) / geom.baseline) ** 2
    energy, phi = flux.centers, flux.columns["numu"] * scale
    width = np.diff(flux.edges)

    half = fiducial_half_widths(geom.fiducial_inset)
    volume_cm3 = np.prod(2 * half) * 1e6
    n_argon = volume_cm3 * c.DENSITY_LAR / A_ARGON * N_AVOGADRO

    out = {}
    for key, case in container.ups_cases.items():
        mask = energy > config.model.propagating_mass * 1.0001
        sigma = np.zeros_like(energy)
        sigma[mask] = [max(float(case.total_xsec(e)), 0.0) for e in energy[mask]]
        sigma = np.nan_to_num(sigma)
        name = f"{key[1]} {key[4]}"
        out[name] = out.get(name, 0.0) + pot * n_argon * np.sum(phi * sigma * width)
    return out


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", type=float, default=0.2)
    parser.add_argument("--coupling", type=float, default=1e-5)
    parser.add_argument("--attempts", type=int, default=30000)
    parser.add_argument("--cone", type=float, default=0.006)
    parser.add_argument("--outdir", default=os.path.join(REPO, "data/sim/v3/validation"))
    parser.add_argument("--stems", nargs="*", default=None,
                        help="existing runs to use, in place of running SIREN")
    args = parser.parse_args()

    model = DipoleModel(args.mass, args.coupling)
    if args.stems:
        stems = [s for pattern in args.stems for s in sorted(glob.glob(pattern))]
        meta = E.read_meta(stems[0])
        config = SimulationConfig(model=DipoleModel(**meta["model"]),
                                  cone_angle=meta["cone_angle"],
                                  include_nelastic=meta["include_nelastic"],
                                  helicity_conserving=meta["helicity_conserving"])
    else:
        config = SimulationConfig(model=model, n_attempts=args.attempts,
                                  cone_angle=args.cone, seed=0)
        stems = [run(config, args.outdir)]

    events = E.load(stems)
    half = fiducial_half_widths(config.geometry.fiducial_inset)
    inside = np.all(np.abs(events.up_vertex) <= half, axis=1)
    sim = events.select(inside)
    # production rate: no photon conversion factor
    raw = sim.weight_siren * np.exp(-sim.tau_entry)

    pot = c.POT_PHOTON_SEARCH
    parts = analytic_rate(config, pot)
    total = sum(parts.values())

    regime = np.where(sim.recoil_pdg == 2212, "p-el",
                      np.where(sim.recoil_pdg == 2112, "n-el", "coherent"))
    helicity = np.where(sim.hnl_helicity > 0, "flipping", "conserving")

    print(config.model.describe())
    print(f"{len(events)} events, {len(sim)} with the vertex in the active volume")
    print(f"mean decay probability of those: "
          f"{np.average(np.exp(-sim.tau_entry) * -np.expm1(-sim.tau_chord), weights=sim.weight_siren):.4f}")
    print()
    print(f"{'channel':24s} {'analytic':>12s} {'SIREN':>12s} {'MC error':>10s} {'ratio':>8s}")
    for name, value in sorted(parts.items()):
        reg, hel = name.split()
        mask = (regime == reg) & (helicity == hel)
        w = raw[mask] * pot
        err = np.sqrt(np.sum(w**2))
        ratio = w.sum() / value if value > 0 else float("nan")
        print(f"{name:24s} {value:12.4e} {w.sum():12.4e} {err:10.2e} {ratio:8.3f}")
    w = raw * pot
    err = np.sqrt(np.sum(w**2))
    print(f"{'total':24s} {total:12.4e} {w.sum():12.4e} {err:10.2e} {w.sum() / total:8.3f}")
    pull = (w.sum() - total) / err
    print(f"\npull of the total: {pull:+.2f} sigma")
    return 0 if abs(pull) < 4 and abs(w.sum() / total - 1) < 0.1 else 1


if __name__ == "__main__":
    raise SystemExit(main())
