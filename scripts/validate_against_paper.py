"""Reproduce published MicroBooNE numbers from the HEPData tables.

This is the check that we are reading the right columns, the right covariance
and the right bins out of HEPData record ins2878293, and that the chi^2
machinery in :mod:`bnb_dipole.stats` matches the collaboration's.

Reference numbers come from arXiv:2502.06064v2 and its Supplemental Material
(``anc/supp_uB_inclusive_single_photon_LEE_PRL_journal_submit.pdf``):

===========================================  ==========  ====================
quantity                                     published   where
===========================================  ==========  ====================
1g0p ROI chi^2, 0-600 MeV, Pearson              14.043   Supp. Fig. 13
1g0p LEE Delta chi^2, shower energy, CNP        -3.455   Supp. Fig. 15
1g0p LEE Delta chi^2, shower angle, CNP         -3.342   Supp. Fig. 16
excess in the 1g0p ROI                          93 +- 22(stat) +- 35(syst)
                                                         abstract, Sec. V
1gXp data / prediction                         678 / 564  Sec. VI
===========================================  ==========  ====================

The two Delta chi^2 tests are ``chi2(constrained GENIE + LEE) -
chi2(constrained GENIE)``, evaluated with the combined Neyman-Pearson
statistic, exactly as the Supplemental Material describes them.  Reproducing
them pins down three choices at once: the *constrained* prediction rather than
the unconstrained one, the "(no LEE model)" column as the null, and --- for the
shower energy --- that the 1250-3000 MeV overflow bin **is** included, giving
twelve bins rather than the eleven the caption's "150-1250 MeV" might suggest.
"""

from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from bnb_dipole import hepdata, stats

TOLERANCE = 0.02
"""Fractional agreement demanded.  The published values are quoted to three or
four digits and their p-values come from pseudo-experiments, so exact equality
is not expected for every entry."""


def check(name, ours, published, tol=TOLERANCE, absolute=False):
    if absolute:
        ok = abs(ours - published) <= tol
        delta = f"{ours - published:+.4f}"
    else:
        ok = abs(ours - published) <= tol * max(abs(published), 1e-12)
        delta = f"{100 * (ours - published) / published:+.2f}%"
    status = "OK " if ok else "FAIL"
    print(f"  [{status}] {name:52s} ours {ours:9.3f}   published {published:9.3f}   {delta}")
    return ok


def main() -> int:
    ok = True
    print(__doc__.split("Reference numbers")[0].strip())
    print()

    # ------------------------------------------------------------------
    print("1g0p ROI, 0-600 MeV (first 6 bins of the Fig. 4 table), Pearson chi^2")
    coarse = hepdata.photon_search(binning="coarse")
    sp, cov = coarse["spectrum"], coarse["covariance_constrained"]
    data = sp.data
    bkg = sp.column(coarse["background_column"])
    roi = slice(0, 6)
    fit = stats.SpectrumFit(data=data[roi], background=bkg[roi],
                            systematics=cov[roi, roi], stat_mode="pearson")
    ok &= check("chi^2 (Supp. Fig. 13)", fit.chi2_null, 14.043)
    ok &= check("excess in the ROI [events]",
                float(data[roi].sum() - bkg[roi].sum()), 93.0, tol=0.05)
    print()

    # ------------------------------------------------------------------
    print("1g0p shower energy, 150-3000 MeV (12 bins), constrained, CNP")
    fine = hepdata.photon_search(binning="fine")
    spf, covf = fine["spectrum"], fine["covariance_constrained"]
    d = spf.data
    h0 = spf.column("Total Constrained Prediction (no LEE model)")
    h1 = spf.column("Total Constrained Prediction (with LEE model)")
    f0 = stats.SpectrumFit(data=d, background=h0, systematics=covf, stat_mode="cnp")
    f1 = stats.SpectrumFit(data=d, background=h1, systematics=covf, stat_mode="cnp")
    ok &= check("Delta chi^2 for the LEE model (Supp. Fig. 15)",
                f1.chi2_null - f0.chi2_null, -3.455, tol=0.05)
    print()

    # ------------------------------------------------------------------
    print("1g0p shower angle (9 bins), constrained, CNP")
    spa = hepdata.load_spectrum("1_gamma_0p_Shower_Angle")
    cova = hepdata.load_covariance(
        "1_gamma_0p_Shower_Angle_Constrained_Covariance_Matrix")
    da = spa.data
    a0 = spa.column("Total Constrained Prediction (no LEE model)")
    a1 = spa.column("Total Constrained Prediction (with LEE model)")
    g0 = stats.SpectrumFit(data=da, background=a0, systematics=cova, stat_mode="cnp")
    g1 = stats.SpectrumFit(data=da, background=a1, systematics=cova, stat_mode="cnp")
    ok &= check("Delta chi^2 for the LEE model (Supp. Fig. 16)",
                g1.chi2_null - g0.chi2_null, -3.342, tol=0.01)
    print()

    # ------------------------------------------------------------------
    print("1gXp inclusive sample (Table I and Sec. IV)")
    spx = hepdata.load_spectrum("1_gamma_Xp_Shower_Energy")
    covx = hepdata.load_covariance(
        "1_gamma_Xp_Shower_Energy_Constrained_Covariance_Matrix")
    ok &= check("data events", float(spx.data.sum()), 678.0, tol=0.01)
    ok &= check("unconstrained prediction", float(spx.unconstrained.sum()), 608.0,
                tol=0.01)
    # Table I quotes 564 +- 24(stat) +- 51(syst); the released binned constrained
    # prediction sums to 557.8, 1.1% lower.  Six events out of 564, far inside the
    # quoted uncertainty, and this sample is context only -- the analysis uses the
    # 1g0p tables, which reproduce exactly.  Flagged rather than tuned away.
    ok &= check("constrained prediction", float(spx.constrained.sum()), 564.0,
                tol=0.02)
    # "chi^2/n.d.f. after constraint of 23/16, corresponding to a p-value of 0.11"
    fx = stats.SpectrumFit(data=spx.data, background=spx.constrained,
                           systematics=covx, stat_mode="cnp")
    print(f"         1gXp table has {spx.nbins} bins; paper quotes n.d.f. = 16")
    # Sec. IV quotes 23/16 and p = 0.11; their p-value comes from
    # pseudo-experiments rather than the asymptotic distribution.
    ok &= check("chi^2 after constraint (Sec. IV)", fx.chi2_null, 23.0, tol=0.10)
    ok &= check("goodness-of-fit p-value", fx.gof_pvalue(ndof=16), 0.11,
                tol=0.04, absolute=True)
    print()

    # ------------------------------------------------------------------
    print("Selection efficiency (Supp. Fig. 2, paper Sec. V)")
    eff = fine["efficiency"]
    forward = eff.values[:, -1]          # cos(theta) > 0.8, where the signal is
    print(f"         1g0p efficiency at cos(theta) > 0.8 spans "
          f"{np.nanmin(forward):.3f} to {np.nanmax(forward):.3f}")
    print(f"         published inclusive 1g efficiency spans ~0.10 to ~0.20;")
    print(f"         paper quotes 10% for the 1g0p ROI")
    ok &= check("mean forward efficiency in the plausible published range",
                float(np.nanmean(forward)), 0.15, tol=0.05, absolute=True)
    print()

    print("PASS" if ok else "FAIL -- a released number is not being reproduced")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
