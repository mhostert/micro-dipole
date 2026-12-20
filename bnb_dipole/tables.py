"""Frozen DarkNews cross-section tables, one set per HNL mass.

SIREN's ``PyDarkNewsCrossSection`` reads the total cross section and
``dsigma/dQ2`` from interpolation tables that it fills on demand and rewrites
on exit.  Filling dominates the run time, and a directory that is rewritten
cannot be shared by parallel runs.

Here the tables of a model are filled once, on SIREN's own energy grid up to
the top of the flux, and stored under a name that carries the masses but not
the couplings.  Every later run of that mass attaches them read-only, whatever
its seed, cone, or coupling.

Coupling
--------
Each upscattering case is proportional to one squared coupling, ``d_mu^2`` for
the dipole portal, so its tables at another coupling are the stored ones times
a constant.  :func:`attach` does not assume which coupling that is.  It takes
the constant from the ratio of the current ``dsigma/dQ2`` to the stored one at
a few table entries, and refuses the tables unless the ratio is the same at
all of them to ``SCALE_TOLERANCE``.  The same test rejects tables of another
mass, of another DarkNews version, or of a model whose cross section is a sum
of terms with different couplings.

Frozen
------
An attached table is never extended: a request above its last energy raises.
Requests the table cannot serve inside its range (the first 2% above
threshold, ``Q2`` beyond the last tabulated point of a row) are computed from
the amplitude, as in SIREN, and counted in :func:`direct_evaluations`.
"""

from __future__ import annotations

import json
import os

import numpy as np

SCALE_TOLERANCE = 1e-6
"""Allowed relative spread of current/stored over the probed entries."""

N_PROBES = 5
MANIFEST = "tables.json"
TOTAL_FILE = "total_cross_section_table.npz"
DIFFERENTIAL_FILE = "differential_cross_section_table.npz"


def key(config) -> str:
    """Directory name of the tables of ``config``: masses and channels only."""

    model = config.model
    if hasattr(model, "delta"):
        name = f"Dipole32_M{model.m4:.6g}_D{model.delta:.6g}"
    else:
        name = f"Dipole_M{model.m4:.6g}"
    name += "_nel" if config.nelastic else ""
    name += "" if config.helicity_conserving else "_noHC"
    return name


def table_energy_max(config) -> float:
    """Energy the tables are filled to: one grid step above the flux edge."""

    return 1.05 * config.energy_max


def _case_name(cross_section) -> str:
    return os.path.basename(os.path.normpath(cross_section.table_dir))


def _table_version() -> int:
    import siren

    module = siren.SIREN_DarkNews._darknews_tables.DarkNewsCrossSection
    return int(module.TABLE_VERSION)


def _masses(config) -> dict:
    model = config.model
    out = {"m4": float(model.m4)}
    if hasattr(model, "delta"):
        out["delta"] = float(model.delta)
    return out


def fill_and_save(controller, config) -> dict:
    """Fill every table of ``controller`` up to the flux edge and save them.

    The tables go to the directory the controller was built with.  SIREN
    rebuilds the ``(E, z)`` triangulation after every added row, which costs
    more than the cross sections themselves, so that rebuild is deferred to
    the end of each case.  The total table keeps its per-row rebuild, which
    its refinement step reads.
    """

    import DarkNews

    emax = table_energy_max(config)
    rows = {}
    for xs in controller.DN_processes.cross_sections:
        rebuild = xs._redefine_interpolation_objects
        xs._redefine_interpolation_objects = (
            lambda total=False, diff=False, _rebuild=rebuild:
            _rebuild(total=total, diff=False))
        try:
            xs.FillInterpolationTables(Emax=emax)
        finally:
            del xs._redefine_interpolation_objects
        xs.save_to_table(xs.table_dir)
        rows[_case_name(xs)] = [len(xs.total_cross_section_table),
                                len(xs.differential_cross_section_table)]

    manifest = {
        "masses": _masses(config),
        "model": config.model.to_dict(),
        "energy_max": emax,
        "table_version": _table_version(),
        "darknews": DarkNews.__version__,
        "rows": rows,
    }
    directory = controller.DN_processes.table_dir
    with open(os.path.join(directory, MANIFEST), "w") as handle:
        json.dump(manifest, handle, indent=2, sort_keys=True)
    return manifest


def _scale(xs, total, differential, name) -> float:
    """current/stored for one case, checked to be a constant."""

    positive = np.flatnonzero((differential[:, 2] > 0)
                              & np.isfinite(differential[:, 2]))
    if len(positive) == 0:
        return 1.0
    picks = positive[np.linspace(0, len(positive) - 1, N_PROBES).astype(int)]
    ratios = []
    for energy, z, stored in differential[picks]:
        q2min, q2max = xs._q2_limits(energy)
        current = xs._dxsec_dQ2(energy, q2min + z * (q2max - q2min))
        ratios.append(current / stored)
    if len(total):
        energy, stored = total[len(total) // 2]
        if stored > 0:
            ratios.append(xs._total_xsec(energy) / stored)
    ratios = np.asarray(ratios)
    scale = float(np.median(ratios))
    if not (np.isfinite(scale) and scale > 0
            and np.all(np.abs(ratios / scale - 1) < SCALE_TOLERANCE)):
        raise ValueError(
            f"the stored tables of {name} are not a multiple of the current "
            f"cross section (current/stored = {ratios}). They belong to "
            f"another mass, DarkNews version, or coupling structure. Delete "
            f"the directory to rebuild them.")
    return scale


def _frozen(name, energy_max):
    def refuse(*args, **kwargs):
        raise RuntimeError(
            f"the frozen cross-section table of {name} was asked for an "
            f"energy above its range ({energy_max:.3g} GeV). Rebuild the "
            f"tables with a higher energy_max.")

    return refuse


def attach(controller, directory: str, config) -> dict:
    """Give the cross sections of ``controller`` the tables in ``directory``.

    The stored tables are rescaled to the couplings of the controller's model
    and frozen.  Returns ``{case: scale}``.
    """

    with open(os.path.join(directory, MANIFEST)) as handle:
        manifest = json.load(handle)
    if manifest["masses"] != _masses(config):
        raise ValueError(f"{directory} holds the tables of {manifest['masses']}")
    if manifest["table_version"] != _table_version():
        raise ValueError(f"{directory} was written with table version "
                         f"{manifest['table_version']}. Delete it to rebuild.")
    if manifest["energy_max"] < table_energy_max(config):
        raise ValueError(f"{directory} reaches {manifest['energy_max']:.3g} GeV, "
                         f"below the flux edge. Delete it to rebuild.")

    scales = {}
    for xs in controller.DN_processes.cross_sections:
        name = _case_name(xs)
        case_dir = os.path.join(directory, name)
        if not os.path.isdir(case_dir):
            raise ValueError(f"{directory} has no tables for {name}. "
                             f"Delete it to rebuild.")
        with np.load(os.path.join(case_dir, TOTAL_FILE)) as saved:
            total = np.array(saved["table"], dtype=float)
        with np.load(os.path.join(case_dir, DIFFERENTIAL_FILE)) as saved:
            differential = np.array(saved["table"], dtype=float)
        scale = _scale(xs, total, differential, name)
        total[:, 1] *= scale
        differential[:, 2] *= scale
        xs.total_cross_section_table = total
        xs.differential_cross_section_table = differential
        xs._redefine_interpolation_objects(total=True, diff=True)
        xs.is_configured = True
        xs.FillInterpolationTables = _frozen(name, manifest["energy_max"])
        scales[name] = scale
    return scales


def direct_evaluations(controller) -> dict:
    """Cross sections computed from the amplitude instead of read, summed."""

    out = {"total": 0, "differential": 0, "invalid": 0}
    for xs in controller.DN_processes.cross_sections:
        for mode, count in xs.direct_evaluation_counts().items():
            out[mode] += int(count)
    return out
