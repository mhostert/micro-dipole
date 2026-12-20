# Changelog

Versions follow [semantic versioning](https://semver.org). The version is
defined once, in `bnb_dipole/__init__.py`, and each release is tagged `vX.Y.Z`.

## 0.2.0 (2026-12-20)

### Added
- Fits to the $1\gamma0p$ shower angle spectrum and to the $1\gamma Xp$ sample.
- One-proton counting limit (`scripts/proton_bin_limit.py`).
- Two-state model from scaled single-HNL photons (`bnb_dipole/two_state.py`),
  with a scan, a direct-simulation validation, and preferred regions.
- Best-fit spectra and region figures (`scripts/plot_spectra.py`,
  `scripts/plot_regions.py`).
- Frozen, shared cross-section tables per mass (`bnb_dipole/tables.py`).
- Unit tests, `ruff` configuration, and a GitHub Actions workflow.

### Changed
- Event generation moved to DarkNews 1.1 and SIREN 0.1.0, on a grid of 19 masses.
- The selection uses a 3 cm fiducial inset, photon conversion, and an
  extrapolated efficiency.
- Coupling reweighting averages the photon conversion over the decay position.
  The earlier treatment biased the rate by 12% at 470 MeV and 22% at 1 GeV.
- Data paths are defined in `bnb_dipole/paths.py`.
- Python 3.10 or later is required. `h5py` and `awkward` are no longer dependencies.

### Removed
- The fixed-splitting 3+2 limits and figures, and `bnb_dipole/compat.py`.

## 0.1.0 (2026-08-26)

- First analysis of dipole-portal HNLs on the BNB against the MicroBooNE
  $1\gamma$ search, with an audit of the decay rate and of the photon angle.
