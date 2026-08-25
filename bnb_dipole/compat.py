"""Compatibility shims for the installed SIREN build.

None of this is physics.  These are narrowly scoped monkey patches applied at
import time so that the rest of the package can use SIREN's DarkNews interface
unmodified, without editing the installed package.

Two problems are fixed, both of which surface as hard failures with the NumPy 2
/ SciPy 1.15 stack this project runs on.

1. ``_query_interpolation_table`` forwards a one-element list to a SciPy
   ``PchipInterpolator``/``LinearNDInterpolator``, which returns an array of
   shape ``(1,)``.  ``DifferentialDecayWidth`` likewise returns whatever
   DarkNews' ``differential_width`` hands back for a batch of one, again an
   array of shape ``(1,)``.  Those values are returned straight through
   pybind11, which refuses to cast an ``ndarray`` to ``double``::

       RuntimeError: Unable to cast Python instance of type
       <class 'numpy.ndarray'> to C++ type 'double'

   The cross-section version aborts event generation; the decay version
   survives generation and only bites during weighting, in ``SaveEvents``.

2. ``DifferentialCrossSection`` builds the ``p1.p3`` dot product with
   ``np.sum(<generator>)``, which NumPy 2 rejects outright::

       TypeError: Calling np.sum(generator) is deprecated.

Both fixes are mechanical.  No numerics change.
"""

from __future__ import annotations

import numpy as np

_APPLIED = False

#: Methods that SIREN's C++ side expects to return a plain ``double``.
_SCALAR_METHODS = {
    "PyDarkNewsCrossSection": (
        "TotalCrossSection",
        "DifferentialCrossSection",
        "InteractionThreshold",
        "Q2Min",
        "Q2Max",
        "TargetMass",
    ),
    "PyDarkNewsDecay": (
        "TotalDecayWidth",
        "TotalDecayWidthForFinalState",
        "DifferentialDecayWidth",
    ),
}


def as_scalar(value):
    """Collapse a 0-d or one-element NumPy result to a Python float.

    Anything else -- a genuine multi-element array, or a non-NumPy value -- is
    passed through untouched so that real problems still raise.
    """

    if isinstance(value, np.generic):
        return float(value)
    if isinstance(value, np.ndarray):
        if value.size == 1:
            return float(value.reshape(-1)[0])
    return value


def _coerce_scalar_returns(cls, names) -> None:
    for name in names:
        original = getattr(cls, name, None)
        if original is None or getattr(original, "_bnb_dipole_patched", False):
            continue

        def make(func):
            def wrapper(self, *args, **kwargs):
                return as_scalar(func(self, *args, **kwargs))

            wrapper._bnb_dipole_patched = True
            wrapper.__name__ = getattr(func, "__name__", "wrapped")
            wrapper.__doc__ = getattr(func, "__doc__", None)
            return wrapper

        setattr(cls, name, make(original))


def _patch_differential_cross_section(PyDarkNewsCrossSection) -> None:
    """Replace the ``np.sum(generator)`` in ``DifferentialCrossSection``.

    The body below is SIREN's original with that one expression turned into a
    list comprehension; the arithmetic is untouched.
    """

    from siren import dataclasses
    from siren.dataclasses import Particle

    original = PyDarkNewsCrossSection.DifferentialCrossSection
    if getattr(original, "_bnb_dipole_np_sum_patched", False):
        return

    def DifferentialCrossSection(self, arg1, target=None, energy=None, Q2=None):
        if type(arg1) == dataclasses.InteractionRecord:
            interaction = arg1
            # Q2 evaluated in the target rest frame
            m1sq = interaction.primary_momentum[0] ** 2 - np.sum(
                [p**2 for p in interaction.primary_momentum[1:]]
            )
            m3sq = interaction.secondary_momenta[0][0] ** 2 - np.sum(
                [p**2 for p in interaction.secondary_momenta[0][1:]]
            )
            p1p3 = interaction.primary_momentum[0] * interaction.secondary_momenta[0][
                0
            ] - np.sum(
                [
                    p1 * p3
                    for p1, p3 in zip(
                        interaction.primary_momentum[1:],
                        interaction.secondary_momenta[0][1:],
                    )
                ]
            )
            Q2 = -(m1sq + m3sq - 2 * p1p3)
            energy = interaction.primary_momentum[0]
        else:
            primary = arg1
            interaction = dataclasses.InteractionRecord()
            interaction.signature.primary_type = primary
            interaction.signature.target_type = target
            interaction.primary_momentum = [energy, 0, 0, 0]
            interaction.target_mass = self.ups_case.MA

        if interaction.signature.primary_type != Particle.ParticleType(
            self.ups_case.nu_projectile.pdgid
        ):
            return 0
        if interaction.primary_momentum[0] < self.InteractionThreshold(interaction):
            return 0

        Q2min = self.Q2Min(interaction)
        Q2max = self.Q2Max(interaction)
        if Q2 < Q2min or Q2 > Q2max:
            return 0
        z = (Q2 - Q2min) / (Q2max - Q2min)

        if self.always_interpolate:
            val = self._query_interpolation_table([energy, z], mode="differential")
            if val >= 0:
                return val

        return float(self.ups_case.diff_xsec_Q2(energy, Q2).item())

    DifferentialCrossSection._bnb_dipole_np_sum_patched = True
    PyDarkNewsCrossSection.DifferentialCrossSection = DifferentialCrossSection


def patch_darknews_interpolation() -> bool:
    """Apply every shim.  Idempotent; returns True if SIREN was importable."""

    global _APPLIED
    if _APPLIED:
        return True

    try:
        import siren.SIREN_DarkNews as SD
    except Exception:
        return False

    # The np.sum(generator) fix must go on before the scalar coercion wraps it.
    _patch_differential_cross_section(SD.PyDarkNewsCrossSection)

    for class_name, methods in _SCALAR_METHODS.items():
        cls = getattr(SD, class_name, None)
        if cls is not None:
            _coerce_scalar_returns(cls, methods)

    _APPLIED = True
    return True
