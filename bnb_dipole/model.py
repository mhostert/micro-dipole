"""The dipole-portal (transition magnetic moment) heavy neutral lepton.

Conventions
-----------
Ref. arXiv:2501.09840 (and most of the dipole-portal literature) writes

.. math::   \\mathcal{L} \\supset d_\\mu\\,(\\bar\\nu_L \\sigma_{\\lambda\\rho} N)
            F^{\\lambda\\rho} + \\mathrm{h.c.}

while DarkNews parameterises the same operator with ``mu_tr_mu4``.  DarkNews
builds its transition-moment matrix as ``t_aj = mu_tr / 2`` (see
``DarkNews/model.py``), so

.. math::   \\mu_{\\rm tr}^{\\mu 4} = 2\\, d_\\mu .

SIREN's own MiniBooNE dipole example uses ``mu_tr_mu4 = 2.50e-6`` for what the
literature calls ``d_mu = 1.25e-6``, which is the same factor of two.

Everything the user-facing API takes is ``d_mu`` in GeV^-1; the factor of two
is applied once, here, when handing parameters to DarkNews.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict

from . import constants as c


def d_to_mu_tr(d_mu: float) -> float:
    """Convert the literature dipole coupling to DarkNews' ``mu_tr_mu4``."""

    return 2.0 * d_mu


def mu_tr_to_d(mu_tr: float) -> float:
    """Convert DarkNews' ``mu_tr_mu4`` to the literature dipole coupling."""

    return 0.5 * mu_tr


@dataclass(frozen=True)
class DipoleModel:
    """A dipole-portal HNL that decays to a single photon.

    Parameters
    ----------
    m4:
        HNL mass in GeV.
    d_mu:
        Muon-flavour transition magnetic moment in GeV^-1, in the convention of
        arXiv:2501.09840.
    hnl_type:
        ``"dirac"`` or ``"majorana"``.  The Majorana case has twice the decay
        width for the same coupling, and both helicity-preserving and
        helicity-flipping upscattering.
    """

    m4: float
    d_mu: float
    hnl_type: str = "dirac"

    @property
    def mu_tr_mu4(self) -> float:
        """The coupling in DarkNews' convention, GeV^-1."""

        return d_to_mu_tr(self.d_mu)

    def darknews_kwargs(self) -> dict:
        """Keyword arguments for ``SIREN_Controller.InputDarkNewsModel``.

        All other portals (mass mixing, kinetic mixing, dark gauge coupling)
        are switched off, so the only production and decay channel is the
        magnetic-moment one, ``nu A -> N A`` followed by ``N -> nu gamma``.
        """

        return {
            "m4": self.m4,
            "mu_tr_mu4": self.mu_tr_mu4,
            "UD4": 0,
            "Umu4": 0,
            "epsilon": 0.0,
            "gD": 0.0,
            "decay_product": "photon",
            "noHC": True,
            "HNLtype": self.hnl_type,
        }

    @property
    def tag(self) -> str:
        """Filesystem-safe identifier, also used for the DarkNews table cache."""

        return "Dipole_M%2.2e_mu%2.2e" % (self.m4, self.mu_tr_mu4)

    def rescaled(self, d_mu: float) -> "DipoleModel":
        """The same mass with a different coupling."""

        return DipoleModel(m4=self.m4, d_mu=d_mu, hnl_type=self.hnl_type)

    def describe(self) -> str:
        return (
            f"m_N = {self.m4 * 1e3:.0f} MeV, "
            f"d_mu = {self.d_mu:.3g} GeV^-1 "
            f"(mu_tr_mu4 = {self.mu_tr_mu4:.3g} GeV^-1), {self.hnl_type}"
        )

    def to_dict(self) -> dict:
        return asdict(self)


BENCHMARKS = {
    "energy_fit": DipoleModel(*c.BENCHMARK_ENERGY_FIT),
    "angle_fit": DipoleModel(*c.BENCHMARK_ANGLE_FIT),
}
"""The two MiniBooNE-excess benchmarks of arXiv:2501.09840 Eq. (11)."""

BENCHMARK_LABELS = {
    "energy_fit": r"MB energy fit ($m_N=470$ MeV)",
    "angle_fit": r"MB angular fit ($m_N=80$ MeV)",
}


# ---------------------------------------------------------------------------
# Analytic scaling relations, useful for reweighting a single simulation
# ---------------------------------------------------------------------------
def rate_scaling(d_new: float, d_ref: float) -> float:
    """Naive ``d^4`` scaling of the event rate.

    Upscattering goes as ``d^2`` and, in the short-lifetime limit where every
    HNL decays inside the detector, that is the whole story.  In the
    long-lifetime limit the decay probability inside the detector adds another
    factor of ``d^2``, giving ``d^4``.  Neither limit holds everywhere, so this
    is only a guide --- :mod:`bnb_dipole.reweight` does the job properly by
    recomputing the decay probability event by event.
    """

    return (d_new / d_ref) ** 4


def decay_width(model: DipoleModel) -> float:
    """Rest-frame ``N -> nu gamma`` width in GeV.

    .. math::  \\Gamma = \\frac{d_\\mu^2 m_N^3}{8\\pi}

    for a Dirac HNL, doubled for Majorana.  The ``8 pi`` (rather than the
    ``4 pi`` that appears in some of the literature, which uses a different
    normalisation of the operator) is the convention DarkNews uses, verified
    against ``SIREN_Controller.DN_min_decay_width`` at several masses: the two
    agree to all printed digits.  Getting this wrong by a factor of two shifts
    every decay length by two and quietly biases the dirt and dump rates, so it
    is worth re-checking whenever DarkNews is upgraded --- see
    ``scripts/check_decay_width.py``.
    """

    import numpy as np

    width = model.d_mu**2 * model.m4**3 / (8.0 * np.pi)
    if model.hnl_type.lower().startswith("maj"):
        width *= 2.0
    return width


def proper_decay_length(model: DipoleModel) -> float:
    """Rest-frame decay length ``c tau = hbar c / Gamma`` in metres.

    Distinct from :func:`decay_length`, which is the boosted lab-frame length at
    a given energy and correctly vanishes at ``E = m_N``.
    """

    HBAR_C = 1.973269804593025e-16  # m per GeV^-1
    return HBAR_C / decay_width(model)


def decay_length(model, energy: float) -> float:
    """Lab-frame decay length in metres for the propagating HNL.

    Works for both the 3+1 and 3+2 models: the boost is set by the state that
    actually travels (``N4`` or ``N5``) and the width by that state's total
    width.
    """

    import numpy as np

    HBAR_C = 1.973269804593025e-16  # m per GeV^-1
    mass = model.propagating_mass
    gamma = energy / mass
    beta_gamma = np.sqrt(np.maximum(gamma**2 - 1.0, 0.0))
    return beta_gamma * HBAR_C / model.total_width()


def reference_coupling(m4: float, decay_length_target: float = 940.0,
                       energy: float = 1.0, hnl_type: str = "dirac") -> float:
    """A coupling at which to simulate a given mass, for later reweighting.

    Any reference coupling gives the correct answer once
    :func:`bnb_dipole.reweight.reweight` is applied, because both the
    production cross section and the decay width scale as ``d^2`` and the
    simulation samples the whole beamline regardless.  What the choice does
    affect is arithmetic: the reweighting carries a factor
    ``exp(-L/lambda_new) / exp(-L/lambda_ref)``, and if ``lambda_ref`` is far
    shorter than the beamline then ``exp(-L/lambda_ref)`` underflows to zero
    for upstream production and those events are lost for good.

    Picking ``lambda(E) ~ 2 x`` the baseline keeps every production point well
    inside the numerically safe range while leaving the cross section large
    enough to avoid the opposite problem.  Returns ``d_mu`` in GeV^-1.
    """

    import numpy as np

    gamma = energy / m4
    beta_gamma = np.sqrt(max(gamma**2 - 1.0, 1e-12))
    # lambda = beta_gamma * hbar_c / Gamma, with Gamma = k d^2 m^3 / (4 pi)
    HBAR_C = 1.973269804593025e-16
    k = 2.0 if hnl_type.lower().startswith("maj") else 1.0
    width_target = beta_gamma * HBAR_C / decay_length_target
    return float(np.sqrt(8.0 * np.pi * width_target / (k * m4**3)))


# ---------------------------------------------------------------------------
# 3+2: two heavy states, nu_mu -> N5 -> N4 gamma
# ---------------------------------------------------------------------------
@dataclass(frozen=True)
class Dipole32Model:
    """A dipole portal with two heavy states, ``nu_mu -> N5 -> N4 gamma``.

    The neutrino upscatters into the heavier state through ``d_mu5``, and ``N5``
    then decays radiatively to the lighter ``N4`` through ``d_45``.  ``N4`` is
    stable here (no ``d_mu4``), so the visible final state is a single photon
    and nothing else --- exactly the topology the MicroBooNE 1gamma0p selection
    is built for.

    Why it matters: the photon is *soft*.  In the 3+1 model the photon takes
    ``m_N/2`` in the rest frame, but here it takes only

    .. math::  E_\\gamma^* = \\frac{m_5^2 - m_4^2}{2 m_5}
               = \\frac{m_5}{2}\\left(1 - r^2\\right), \\qquad r = m_4/m_5,

    which for ``delta = (m5 - m4)/m4 = 0.2`` is ``0.183 m_4`` instead of
    ``0.5 m_4``.  In the lab the photon energy drops by a factor 3.3, moving the
    signal from ~500 MeV down towards the 150-250 MeV bin where MicroBooNE's
    excess actually sits.

    The price is the lifetime.  The width carries ``(1 - r^2)^3``, so at fixed
    coupling and fixed ``m_4`` the 3+2 state lives about 20 times longer at
    ``delta = 0.2``, and correspondingly fewer HNLs decay inside the detector.

    Scope.  DarkNews hard-codes the 3+2 chain to ``nu_alpha -> N5 -> N4`` (see
    ``ModelContainer``: *"FIXING 3+2 process chain"*), and this class adopts the
    same definition: ``N5`` decays only to ``N4 gamma``.  The competing
    ``N5 -> nu gamma`` decay that a non-zero ``d_mu5`` would also allow is taken
    to be absent, so the branching ratio is one by construction.
    :attr:`branching_ratio` reports what it *would* be were that channel active,
    purely as a diagnostic; nothing uses it.
    """

    m4: float
    """Mass of the lighter (stable) state in GeV."""

    delta: float = 0.2
    """Fractional mass splitting ``(m5 - m4) / m4``."""

    d_mu5: float = 1e-7
    """Production coupling ``nu_mu - N5`` in GeV^-1."""

    d_45: float = 1e-6
    """Decay coupling ``N5 - N4`` in GeV^-1."""

    hnl_type: str = "dirac"

    # -- masses ------------------------------------------------------------
    @property
    def m5(self) -> float:
        return self.m4 * (1.0 + self.delta)

    @property
    def mass_ratio(self) -> float:
        """``r = m4 / m5``."""

        return 1.0 / (1.0 + self.delta)

    @property
    def propagating_mass(self) -> float:
        """The state that is produced and propagates: ``N5``."""

        return self.m5

    @property
    def production_coupling(self) -> float:
        return self.d_mu5

    # -- widths ------------------------------------------------------------
    @property
    def phase_space_factor(self) -> float:
        """``(1 - r^2)^3``, the radiative-decay phase-space suppression."""

        return (1.0 - self.mass_ratio**2) ** 3

    def decay_width(self) -> float:
        """Width of ``N5 -> N4 gamma`` in GeV, the channel that is simulated."""

        import numpy as np

        width = self.d_45**2 * self.m5**3 / (8.0 * np.pi) * self.phase_space_factor
        if self.hnl_type.lower().startswith("maj"):
            width *= 2.0
        return width

    def width_to_neutrino(self) -> float:
        """Width of the competing ``N5 -> nu gamma``, which DarkNews omits."""

        import numpy as np

        width = self.d_mu5**2 * self.m5**3 / (8.0 * np.pi)
        if self.hnl_type.lower().startswith("maj"):
            width *= 2.0
        return width

    def total_width(self) -> float:
        """The width used everywhere: ``N5 -> N4 gamma`` only.

        This model *is* the chain ``nu_mu -> N5 -> N4 gamma``: the radiative
        decay to a light neutrino is taken to be absent, matching what DarkNews
        simulates.  :meth:`width_to_neutrino` and :attr:`branching_ratio` are
        kept as diagnostics --- they say how large the neglected channel would
        be if ``d_mu5`` also drove the decay --- but nothing in the simulation
        or the reweighting uses them.
        """

        return self.decay_width()

    @property
    def branching_ratio(self) -> float:
        """Diagnostic only: ``BR(N5 -> N4 gamma)`` if ``N5 -> nu gamma`` were on.

        Not applied anywhere.  The model assumes the ``nu gamma`` channel is
        absent, so the branching ratio actually used is one.
        """

        total = self.decay_width() + self.width_to_neutrino()
        return self.decay_width() / total if total > 0 else 0.0

    def photon_energy_rest_frame(self) -> float:
        """Photon energy in the ``N5`` rest frame [GeV]."""

        return 0.5 * self.m5 * (1.0 - self.mass_ratio**2)

    # -- interfaces --------------------------------------------------------
    def darknews_kwargs(self) -> dict:
        """Keyword arguments for ``SIREN_Controller.InputDarkNewsModel``.

        Supplying both ``m4`` and ``m5`` is what puts DarkNews into its 3+2
        mode; the couplings are in DarkNews' ``mu_tr`` convention, twice the
        ``d`` of the literature.
        """

        return {
            "m4": self.m4,
            "m5": self.m5,
            "mu_tr_mu4": 0.0,
            "mu_tr_mu5": d_to_mu_tr(self.d_mu5),
            "mu_tr_45": d_to_mu_tr(self.d_45),
            "UD4": 0,
            "UD5": 0,
            "Umu4": 0,
            "Umu5": 0,
            "epsilon": 0.0,
            "gD": 0.0,
            "decay_product": "photon",
            "noHC": True,
            "HNLtype": self.hnl_type,
        }

    @property
    def tag(self) -> str:
        return "Dipole32_M%2.2e_D%2.2e_mu5%2.2e_mu45%2.2e" % (
            self.m4, self.delta, d_to_mu_tr(self.d_mu5), d_to_mu_tr(self.d_45)
        )

    def rescaled(self, d_mu5: float) -> "Dipole32Model":
        """Scale the production coupling, holding the coupling ratio fixed.

        Keeping ``d_45 / d_mu5`` fixed keeps the branching ratio --- and so the
        validity of DarkNews' single-channel assumption --- unchanged along the
        scan, which is what makes a one-dimensional limit meaningful here.
        """

        ratio = self.d_45 / self.d_mu5
        return Dipole32Model(m4=self.m4, delta=self.delta, d_mu5=d_mu5,
                             d_45=d_mu5 * ratio, hnl_type=self.hnl_type)

    def describe(self) -> str:
        return (
            f"m_4 = {self.m4 * 1e3:.0f} MeV, m_5 = {self.m5 * 1e3:.1f} MeV "
            f"(Delta = {self.delta}), d_mu5 = {self.d_mu5:.3g}, "
            f"d_45 = {self.d_45:.3g} GeV^-1, "
            f"E_gamma* = {self.photon_energy_rest_frame() * 1e3:.1f} MeV, "
            f"{self.hnl_type}"
        )

    def to_dict(self) -> dict:
        return asdict(self)


# Give the 3+1 model the same interface, so the simulation and reweighting code
# does not have to know which one it is holding.
def _dipole_propagating_mass(self) -> float:
    return self.m4


def _dipole_production_coupling(self) -> float:
    return self.d_mu


def _dipole_decay_width(self) -> float:
    return decay_width(self)


def _dipole_total_width(self) -> float:
    return decay_width(self)


DipoleModel.propagating_mass = property(_dipole_propagating_mass)
DipoleModel.production_coupling = property(_dipole_production_coupling)
DipoleModel.decay_width = _dipole_decay_width
DipoleModel.total_width = _dipole_total_width
DipoleModel.branching_ratio = property(lambda self: 1.0)


def reference_coupling_32(m4: float, delta: float = 0.2,
                          decay_length_target: float = 940.0,
                          energy: float = 1.0, hnl_type: str = "dirac",
                          coupling_ratio: float = 1.0) -> float:
    """Production coupling at which to simulate a 3+2 mass point.

    Same purpose as :func:`reference_coupling`: pick ``d_mu5`` so that the
    lab-frame decay length at a typical BNB energy is a couple of baselines,
    keeping ``exp(-L/lambda)`` numerically safe over the whole beamline.
    ``coupling_ratio`` is ``d_45 / d_mu5``, held fixed along the scan.
    """

    import numpy as np

    m5 = m4 * (1.0 + delta)
    r = 1.0 / (1.0 + delta)
    gamma = energy / m5
    beta_gamma = np.sqrt(max(gamma**2 - 1.0, 1e-12))
    HBAR_C = 1.973269804593025e-16
    k = 2.0 if hnl_type.lower().startswith("maj") else 1.0

    width_target = beta_gamma * HBAR_C / decay_length_target
    # width = k * d_45^2 m5^3 (1-r^2)^3 / (8 pi),  with d_45 = ratio * d_mu5
    d45 = np.sqrt(8.0 * np.pi * width_target / (k * m5**3 * (1 - r**2) ** 3))
    return float(d45 / coupling_ratio)
