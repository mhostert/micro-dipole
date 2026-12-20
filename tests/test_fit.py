"""The fit against the public MicroBooNE spectra, from the files in data/."""

import numpy as np
import pytest

from bnb_dipole import hepdata, limits, stats


def searches():
    return {"fine": hepdata.photon_search(binning="fine"),
            "coarse": hepdata.photon_search(binning="coarse"),
            "angle": hepdata.angle_search()}


def build(search):
    return stats.build_fit(search["spectrum"], search["covariance_constrained"],
                           background_column=search["background_column"])


@pytest.mark.parametrize("name, nbins", [("fine", 12), ("coarse", 7), ("angle", 9)])
def test_binning(name, nbins):
    assert searches()[name]["spectrum"].nbins == nbins


@pytest.mark.parametrize("name", ["fine", "coarse", "angle"])
def test_null_chi2_matches_stored_fit(name):
    stored = limits.load_results()["binnings"][name]["chi2_null"]
    assert build(searches()[name]).chi2_null == pytest.approx(stored, rel=1e-6)


def test_zero_signal_is_the_null():
    fit = build(searches()["coarse"])
    assert fit.chi2(np.zeros(7)) == pytest.approx(fit.chi2_null)


def test_stored_limits_are_ordered_and_finite():
    results = limits.load_results()
    for entry in results["binnings"].values():
        l90 = np.asarray(entry["limit_90"], dtype=float)
        l95 = np.asarray(entry["limit_95"], dtype=float)
        assert len(entry["masses"]) == 19
        ok = np.isfinite(l90) & np.isfinite(l95)
        assert ok.any() and np.all(l95[ok] >= l90[ok])


def test_preferred_region_minimum_is_zero():
    results = limits.load_results()
    entry = results["binnings"]["coarse"]
    _, _, delta, thresholds = limits.preferred_region(entry, d_grid=results["d_grid"])
    assert np.nanmin(delta) == pytest.approx(0.0)
    assert thresholds == [2.30, 5.99]
