"""Widths, lifetimes, and the two-state kinematics."""

import numpy as np
import pytest

from bnb_dipole import two_state
from bnb_dipole.model import DipoleModel, decay_width, proper_decay_length


def test_dirac_width():
    model = DipoleModel(m4=0.47, d_mu=1.25e-6)
    assert decay_width(model) == pytest.approx(1.25e-6**2 * 0.47**3 / (4 * np.pi))


def test_majorana_width_is_twice_dirac():
    dirac = DipoleModel(m4=0.1, d_mu=1e-6)
    majorana = DipoleModel(m4=0.1, d_mu=1e-6, hnl_type="majorana")
    assert decay_width(majorana) == pytest.approx(2 * decay_width(dirac))


def test_decay_length_scales_as_inverse_coupling_squared():
    short = proper_decay_length(DipoleModel(m4=0.1, d_mu=2e-6))
    long = proper_decay_length(DipoleModel(m4=0.1, d_mu=1e-6))
    assert long / short == pytest.approx(4.0)


def test_photon_fraction_limits_and_inverse():
    assert two_state.photon_fraction(0.0) == pytest.approx(0.0)
    assert two_state.photon_fraction(1e12) == pytest.approx(1.0)
    deltas = np.array([0.01, 0.2, 1.0, 5.0])
    fractions = two_state.photon_fraction(deltas)
    assert np.allclose(two_state.delta_from_fraction(fractions), deltas)


def test_two_state_lifetime_round_trip():
    m5, fraction, ctau = 0.8, float(two_state.photon_fraction(0.2)), 10.0
    d_45 = two_state.decay_coupling(m5, fraction, ctau)
    assert two_state.proper_decay_length(m5, fraction, d_45) == pytest.approx(ctau)


def test_two_state_matches_single_state_for_massless_daughter():
    model = DipoleModel(m4=0.3, d_mu=1e-6)
    assert two_state.proper_decay_length(0.3, 1.0, 1e-6) == pytest.approx(
        proper_decay_length(model))
