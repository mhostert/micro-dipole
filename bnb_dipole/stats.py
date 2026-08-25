"""Confront a dipole-portal prediction with the MicroBooNE 1gamma0p spectrum.

The search releases, per reconstructed-energy bin, the observed counts, the
constrained background prediction and the constrained covariance matrix of that
prediction.  A signal hypothesis adds a positive component on top of the
background, so the test statistic is

.. math::  \\chi^2(s) = (d - b - s)^T\\,V^{-1}\\,(d - b - s)

with ``V`` the systematic covariance of the prediction plus a statistical term.

Two statistical treatments are offered.  The **Pearson/CNP** default adds a
Poisson term built from the prediction, which is the standard choice for the
Wire-Cell analyses (the combined Neyman-Pearson construction of
arXiv:1903.07185); the **Neyman** alternative uses the observed counts.  They
differ by a few per cent here.

Because the excess sits at low energy, a dipole-portal HNL can *improve* the
fit rather than worsen it.  The exclusion is therefore built from the one-sided
profile likelihood ratio at fixed mass, which is the standard construction for
an upper limit on a signal strength that cannot be negative.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import optimize, stats


def covariance_with_stat(prediction: np.ndarray, data: np.ndarray,
                         syst: np.ndarray, mode: str = "cnp") -> np.ndarray:
    """Total covariance: systematic plus a statistical term.

    ``mode``:

    ``"cnp"``
        Combined Neyman-Pearson, ``3 / (1/d + 2/p)`` per bin, falling back to
        the prediction where the data are zero.  This is what the MicroBooNE
        Wire-Cell analyses use.
    ``"pearson"``
        Poisson term from the prediction.
    ``"neyman"``
        Poisson term from the data.
    """

    prediction = np.asarray(prediction, dtype=float)
    data = np.asarray(data, dtype=float)
    total = np.array(syst, dtype=float, copy=True)

    if mode == "pearson":
        stat = prediction
    elif mode == "neyman":
        stat = np.where(data > 0, data, prediction)
    elif mode == "cnp":
        with np.errstate(divide="ignore", invalid="ignore"):
            stat = np.where(
                data > 0,
                3.0 / (1.0 / np.maximum(data, 1e-12) + 2.0 / np.maximum(prediction, 1e-12)),
                prediction / 2.0,
            )
    else:
        raise ValueError(f"unknown statistical mode {mode!r}")

    total[np.diag_indices_from(total)] += np.maximum(stat, 1e-12)
    return total


@dataclass
class SpectrumFit:
    """A binned Gaussian likelihood with a full covariance matrix."""

    data: np.ndarray
    background: np.ndarray
    systematics: np.ndarray
    """Covariance of the background prediction, shape ``(nbins, nbins)``."""

    stat_mode: str = "cnp"

    def chi2(self, signal: np.ndarray | float = 0.0) -> float:
        """``chi^2`` of ``background + signal`` against the data."""

        signal = np.broadcast_to(np.asarray(signal, dtype=float),
                                 self.background.shape)
        prediction = self.background + signal
        residual = self.data - prediction
        cov = covariance_with_stat(
            prediction, self.data, self.systematics, self.stat_mode
        )
        return float(residual @ np.linalg.solve(cov, residual))

    @property
    def chi2_null(self) -> float:
        """``chi^2`` of the background-only hypothesis."""

        return self.chi2(0.0)

    def gof_pvalue(self, signal: np.ndarray | float = 0.0,
                   ndof: int | None = None) -> float:
        """Goodness-of-fit p-value for a hypothesis."""

        ndof = len(self.data) if ndof is None else ndof
        return float(stats.chi2.sf(self.chi2(signal), ndof))

    # ------------------------------------------------------------------
    def delta_chi2(self, signal_template: np.ndarray, strength: float) -> float:
        """``chi^2(mu s) - min_mu' chi^2(mu' s)`` over ``mu' >= 0``.

        This is the one-sided profile likelihood ratio used for the limit.
        """

        best = self.best_fit_strength(signal_template)[1]
        return self.chi2(strength * signal_template) - best

    def best_fit_strength(self, signal_template: np.ndarray,
                          bounds: tuple[float, float] = (0.0, 1e6)) -> tuple[float, float]:
        """Signal strength minimising ``chi^2``, restricted to ``mu >= 0``.

        Returns ``(mu_hat, chi2_min)``.
        """

        template = np.asarray(signal_template, dtype=float)
        if not np.any(template > 0):
            return 0.0, self.chi2_null

        result = optimize.minimize_scalar(
            lambda mu: self.chi2(mu * template),
            bounds=bounds,
            method="bounded",
            options={"xatol": 1e-8},
        )
        mu_hat = float(max(result.x, 0.0))
        chi2_hat = self.chi2(mu_hat * template)
        if self.chi2_null <= chi2_hat:
            return 0.0, self.chi2_null
        return mu_hat, chi2_hat

    def upper_limit_strength(self, signal_template: np.ndarray,
                             cl: float = 0.90,
                             bracket: tuple[float, float] = (1e-8, 1e8)) -> float:
        """Upper limit on the signal strength at the given confidence level.

        Solves ``delta_chi2(mu) = z^2`` with one degree of freedom, where
        ``z = Phi^-1(cl)`` for a one-sided limit --- 1.28 sigma, i.e.
        ``delta_chi2 = 1.64``, at 90% CL.
        """

        template = np.asarray(signal_template, dtype=float)
        if not np.any(template > 0):
            return np.inf

        threshold = stats.norm.ppf(cl) ** 2
        mu_hat, chi2_hat = self.best_fit_strength(template)

        def excess(mu):
            return self.chi2(mu * template) - chi2_hat - threshold

        lo = max(mu_hat, bracket[0])
        hi = bracket[1]
        if excess(lo) > 0:
            return float(lo)
        if excess(hi) < 0:
            return float(np.inf)
        return float(optimize.brentq(excess, lo, hi, xtol=1e-12, rtol=1e-10))


def build_fit(spectrum, covariance, use_constrained: bool = True,
              stat_mode: str = "cnp", background_column: str | None = None) -> SpectrumFit:
    """Assemble a :class:`SpectrumFit` from a HEPData spectrum and covariance.

    ``background_column`` names the prediction column explicitly.  The
    LEE-model table carries both a "(no LEE model)" and a "(with LEE model)"
    prediction, and the signal hypothesis here is the dipole portal, not the
    unfolded MiniBooNE excess, so the no-LEE column is the one to use.
    """

    if background_column is not None:
        background = spectrum.column(background_column)
    else:
        background = spectrum.constrained if use_constrained else spectrum.unconstrained
    return SpectrumFit(
        data=np.asarray(spectrum.data, dtype=float),
        background=np.asarray(background, dtype=float),
        systematics=np.asarray(covariance, dtype=float),
        stat_mode=stat_mode,
    )


# ---------------------------------------------------------------------------
# Coupling limits
# ---------------------------------------------------------------------------
def coupling_limit(fit: SpectrumFit, template_at_reference: np.ndarray,
                   d_reference: float, scaling, cl: float = 0.90,
                   bracket: tuple[float, float] = (1e-9, 1e-3)) -> float:
    """Upper limit on ``d_mu`` from a spectrum that is not simply ``d^2``.

    ``scaling(d)`` must return the predicted spectrum at coupling ``d``.  The
    limit is the smallest ``d`` above the best fit at which the profile
    ``delta chi^2`` crosses the one-sided threshold.
    """

    threshold = stats.norm.ppf(cl) ** 2
    chi2_ref = min(fit.chi2(scaling(d)) for d in np.geomspace(*bracket, 40))
    chi2_best = min(chi2_ref, fit.chi2_null)

    def excess(log_d):
        return fit.chi2(scaling(np.exp(log_d))) - chi2_best - threshold

    lo, hi = np.log(bracket[0]), np.log(bracket[1])
    if excess(hi) < 0:
        return np.inf
    if excess(lo) > 0:
        return float(bracket[0])
    return float(np.exp(optimize.brentq(excess, lo, hi, xtol=1e-10)))
