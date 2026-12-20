# bnb-dipole

Dipole-portal heavy neutral leptons (HNLs) on the Fermilab Booster Neutrino
Beam (BNB), confronted with the MicroBooNE inclusive single-photon search.

A muon neutrino with a transition magnetic moment to an HNL upscatters on a
nucleus, and the HNL decays to a single photon,

```
nu_mu + A  ->  N + A,        N -> nu gamma,
L  =  d_mu (nubar_L sigma_{lr} N) F^{lr} + h.c.
```

The coherent cross section grows as `Z^2`, so production happens along the
whole beamline. We simulate it in three regions of the SIREN model of the
Short-Baseline Neutrino (SBN) program:

| region | material | on-axis column depth | share |
|---|---|---|---|
| **Dump** | 50 m absorber: 3.36 m of steel and 1.49 m of concrete | 2961 g/cm² | 3.6% |
| **Dirt** | 390 m of glacial till at 1.9 g/cm³, 15.2 m of fill at 1.7 g/cm³, enclosure, and cryostat | 7.68e4 g/cm² | 94.3% |
| **Detector** | liquid argon, 86.7 t active | 1702 g/cm² | 2.1% |

The dump, dirt, and detector decomposition follows Dutta, Goswami,
Karthikeyan, and Kelly, JHEP **05** (2025) 240,
[arXiv:2501.09840](https://arxiv.org/abs/2501.09840).

We compare the prediction with MicroBooNE, *Inclusive Search for Anomalous
Single-Photon Production in MicroBooNE*, Phys. Rev. Lett. **136** (2026)
181806, [arXiv:2502.06064](https://arxiv.org/abs/2502.06064), HEPData
[ins2878293](https://www.hepdata.net/record/ins2878293). The search reports an
excess of 93 events below 600 MeV in its zero-proton sample.

[SIREN](https://github.com/Harvard-Neutrino/SIREN) 0.1.0 handles the geometry,
transport, and event weighting. DarkNews 1.1 supplies the upscattering cross
sections and the HNL decay. [WRITEUP.md](WRITEUP.md) gives the full account.

## Install

```bash
pip install -e .                 # fits and figures, from the files in data/
pip install -e ".[simulation]"   # adds SIREN and DarkNews, to generate events
pip install -e ".[dev]"          # adds pytest and ruff
```

The package reads its inputs from `data/` in the checkout, so the editable
install is required. We check changes with `ruff check .` and `pytest`, which
also run on every push (`.github/workflows/ci.yml`). The version is set in
`bnb_dipole/__init__.py` and the history is in [CHANGELOG.md](CHANGELOG.md).

The analysis modules (HEPData, response, statistics, plotting) do not import
SIREN or DarkNews, so the notebooks run from cached simulation output.

## Quick start

```bash
python scripts/run_scan.py                 # simulate the 3+1 mass grid
python scripts/validate_reweight.py        # check the coupling reweighting
python scripts/validate_reweight_high_mass.py  # the same near the limit at high mass
python scripts/compute_limits.py           # scan the coupling at each mass
python scripts/plot_limits.py              # the exclusion plane
jupyter lab notebooks/bnb_dipole_microboone.ipynb
```

For the model with two heavy states:

```bash
python scripts/scan_two_state.py --jobs 12   # the model with two heavy states
python scripts/plot_two_state.py
python scripts/plot_two_state_regions.py
python scripts/plot_spectra.py --two-state
```

`run_scan.py` runs every (mass, cone, seed) job in parallel (`--jobs`), caches
each run under `data/sim/v3/`, and skips completed work. The default 3+1 grid
is 19 masses with eight runs of 200,000 attempts each. The DarkNews
cross-section tables are filled once per mass (6 min at 80 MeV) and shared
read-only by all seeds, cones, and couplings. The grid took 7.2 hours on
12 cores, in two passes of ten and nine masses. The
event files are not committed. The HEPData tables, the
digitized constraints, the beamline profile, and the computed limits are
committed.

## Layout

| module | content |
|---|---|
| `paths.py` | locations of the files in `data/` |
| `constants.py` | detector, exposure, and selection numbers, each with its source |
| `geometry.py` | the SIREN SBN geometry: regions, density profile, column depths |
| `model.py` | the dipole models, `d_mu` to `mu_tr_mu4`, decay widths, benchmarks |
| `simulate.py` | drives SIREN and stores one flat `.npz` per run |
| `tables.py` | frozen DarkNews cross-section tables, one set per mass, rescaled to the coupling of each run |
| `events.py` | pools runs, applies the flux model, the survival factor, and the photon conversion, observables |
| `reweight.py` | reweighting in the coupling from one simulation |
| `flux.py` | the tabulated BNB flux and the off-axis flux model |
| `hepdata.py` | reads HEPData record ins2878293 |
| `response.py` | published 2D efficiencies, their extrapolation, and energy smearing |
| `stats.py` | covariance χ² and profile-likelihood limits |
| `analysis.py` | predictions and limits |
| `limits.py` | the (m_N, d_mu) plane: external constraints and lifetime contours |
| `plotting.py` | shared matplotlib style |

| script | content |
|---|---|
| `run_scan.py` | simulate the HNL mass grid |
| `run_scan_32.py` | the same for `nu_mu -> N5 -> N4 gamma` |
| `scan_two_state.py` | fit the two-state model from the single-HNL events |
| `plot_two_state.py` | improvement map in the (m5, Delta) plane |
| `plot_two_state_regions.py` | two-state preferred regions in (m5, d_mu5) and (m5, Delta) |
| `validate_two_state.py` | two-state shortcut against a direct run |
| `compute_limits.py` | energy, angle, and inclusive fits with variations, written to `data/limits.json` |
| `plot_regions.py` | draw the excluded and preferred regions of the energy and angle fits |
| `plot_spectra.py` | draw both spectra with the best fits and the MiniBooNE benchmarks |
| `proton_bin_limit.py` | counting limit from the one-proton bin of the proton multiplicity |
| `plot_limits.py` | draw the exclusion plane of one fit, optionally by production region |
| `validate_reweight.py` | compare the reweighting with direct simulation |
| `validate_reweight_high_mass.py` | the same near the limit at 470 MeV and 1 GeV |
| `validate_normalization.py` | compare the SIREN rate with an analytic integral |
| `validate_against_paper.py` | reproduce published MicroBooNE numbers from HEPData |
| `validate_delta_radiative.py` | pass NC Δ radiative photons through the selection chain and compare with the published count |
| `check_decay_width.py` | compare our width with DarkNews |
| `check_decay_kinematics.py` | audit the decay angle, analytically and on the events |
| `derive_dipole_width.py` | independent helicity-amplitude derivation of the width |

## Results

We test the model with two projections of the 1γ0p sample at 6.34e20 POT, the
shower energy and the shower angle. The two spectra contain the same events
and no covariance between them is published, so we treat them as separate
tests and never add their χ². The table gives the 95% CL upper limits on
`d_mu` [GeV⁻¹] for a Dirac HNL and the best-fit Δχ² with respect to the
background-only hypothesis. We simulate 19 masses from 10 MeV to 1 GeV and
list ten of them. The limits are strongest at 100 MeV: 4.0e-7 (7 bins) and
3.3e-7 GeV⁻¹ (angle).

| m_N [MeV] | 10 | 20 | 50 | 80 | 120 | 200 | 300 | 470 | 600 | 1000 |
|---|---|---|---|---|---|---|---|---|---|---|
| energy, 7 bins, 95% CL | 1.85e-6 | 1.04e-6 | 5.24e-7 | 4.15e-7 | 4.16e-7 | 5.99e-7 | 9.33e-7 | 1.78e-6 | 3.24e-6 | 1.07e-5 |
| energy, 12 bins, 95% CL | 2.41e-6 | 1.28e-6 | 6.09e-7 | 4.56e-7 | 4.54e-7 | 6.08e-7 | 9.34e-7 | 1.77e-6 | 3.16e-6 | 1.11e-5 |
| angle, 9 bins, 95% CL | 1.76e-6 | 9.61e-7 | 4.60e-7 | 3.48e-7 | 3.35e-7 | 4.95e-7 | 8.56e-7 | 2.23e-6 | 4.69e-6 | 2.31e-5 |
| energy, 7 bins, Δχ² | 2.9 | 3.7 | 4.5 | 4.6 | 4.5 | 3.8 | 3.0 | 0.9 | 0.5 | 0.0 |
| energy, 12 bins, Δχ² | 7.8 | 7.5 | 6.6 | 5.4 | 4.8 | 4.1 | 4.0 | 2.5 | 1.7 | 1.5 |
| angle, 9 bins, Δχ² | 2.4 | 2.4 | 2.3 | 2.4 | 2.5 | 2.6 | 2.9 | 3.1 | 3.4 | 3.3 |

![Regions](figures/final_regions_energy7_angle.png)

*Left: the plane tested with the 7-bin 1γ0p shower-energy spectrum. Right: the
same with the shower-angle spectrum. Solid lines are our 95% CL limits, the
dashed line repeats the limit of the other panel, and the navy regions are
preferred at 68% CL for two degrees of freedom.*

![Spectra](figures/spectra_best_fits.png)

*Left: the 7-bin 1γ0p shower-energy spectrum. Right: the shower-angle spectrum.
Solid lines add the signal at the best fits of our energy (orange) and angle
(dark red) fits, and dashed lines at the two MiniBooNE benchmarks. Each legend
gives the χ² of the hypothesis on that spectrum.*

The angle is the stronger test up to 300 MeV and the energy from 380 MeV. Neither
MiniBooNE benchmark is excluded: at 470 MeV the 95% CL limits are 1.8e-6
(energy) and 2.2e-6 GeV⁻¹ (angle), above the 1.25e-6 GeV⁻¹ of the
energy-spectrum fit, and at 80 MeV they are 4.2e-7 and 3.5e-7 GeV⁻¹, above the
1.7e-7 GeV⁻¹ of the angular fit.

The preference for a signal is weak and depends on the spectrum. It reaches
Δχ² = 7.8 (2.8σ local) in the 12-bin energy fit at 10 MeV, 5.0 in the 7-bin
fit at 100 MeV, and 3.6 in the angle fit at 800 MeV. The couplings preferred by
the 12-bin fit up to 65 MeV raise the angle χ² by 6 to 19, so the angular
spectrum disfavors that preference. From 200 to 470 MeV all three fits improve
at the same coupling, by Δχ² of 2 to 4 each. All values are local, with no
penalty for the mass scan.

The dirt sets the limit up to 120 MeV and the argon sets it from 200 MeV. The
absorber alone gives no limit above 50 MeV.

No 1γNp spectrum is published with a constrained covariance. A counting test
of the one-proton bin of the unconstrained proton multiplicity (161 events
against 186.4 ± 45.7) gives a limit 19 times weaker than 1γ0p at 10 MeV and
1.2 times weaker at 800 MeV (`scripts/proton_bin_limit.py`).

The selection efficiency is the largest unquantified input. The published
efficiency ranges from 4% (photons from outside the fiducial volume) to 21%
(NC Δ radiative photons) between event categories, and the 1γ0p map that we
assume gives 10% to 13% for our signal. We estimate that the limits would move
down by 12% to 17% or up by 25% to 33% between those two cases.

| variation | effect on the 90% CL limit (12-bin energy fit unless stated) |
|---|---|
| energy resolution 0 to 30% | at most 18% |
| efficiency outside the published grid (nearest row, or none) | 0.2% with the nearest row. With none, 3% at 80 and 470 MeV and 27% at 800 MeV |
| shower direction smeared by 10° (20°), angle fit | at most 4% (11%) weaker |
| off-axis flux model (σ_π = 0, 40 mrad, or on-axis flux everywhere) | at most 8% |
| Majorana HNL | 24% to 33% stronger up to 530 MeV, 11% at 1 GeV |
| no proton veto | 1% or less up to 300 MeV, 35% stronger at 1 GeV |
| inclusive 1γXp sample | from 16% stronger (10 MeV) to 19% weaker (470 MeV) |

## A second heavy state: 3+2

We study `nu_mu + A -> N5 + A`, `N5 -> N4 gamma` with a splitting
`Delta = (m5 - m4)/m4`. The photon energy in the `N5` rest frame is
`(m5/2) f` with `f = 1 - m4^2/m5^2`, against `m_N/2` for a single HNL.

No new simulation is needed. The upscattering is that of the single-HNL model
at `m_N = m5`, and DarkNews gives the decay the same angular distribution, so
the photon four-momentum of a single-HNL event times `f` is the two-state
photon (`bnb_dipole/two_state.py`). A direct DarkNews and SIREN run at
m5 = 470 MeV and Delta = 0.2 agrees event by event to 1e-12
(`scripts/validate_two_state.py`). We scan m5, Delta, and the proper decay
length, and fit `d_mu5` in each cell (`scripts/scan_two_state.py`).

![Two-state improvement](figures/two_state_delta_chi2.png)

*Improvement over the background-only hypothesis in the (m5, Delta) plane,
with the lifetime and `d_mu5` profiled, for the 7-bin energy, 12-bin energy,
and angle spectra.*

![Two-state preferred regions](figures/two_state_regions.png)

*Regions preferred in the two-state model at 68% and 95% CL (two degrees of
freedom), with the other two parameters profiled. Left: (m5, `d_mu5`). Right:
(m5, Delta). Navy shading is the 7-bin energy spectrum and the dark red line
is the 68% CL outline of the angle spectrum. No external limit is drawn.*

* The splitting improves the 7-bin energy fit from Δχ² = 5.0 (single HNL, two
  parameters) to 7.8 (four parameters), at m5 = 1 GeV and Delta = 0.1. The
  data do not require it.
* The fit selects the photon energy: on the preferred ridge `f m5` lies
  between 170 and 250 MeV.
* One point fits both spectra, which no single-HNL point does. At
  m5 = 800 MeV, Delta = 0.2, cτ = 10 m, and d_mu5 = 6.3e-6 GeV⁻¹ the energy
  χ² is 7.5 (from 13.8) and the angle χ² is 7.5 (from 10.9).
* The 12-bin improvement reaches 12.0 but is 8 to 10 over most of the plane,
  because soft photons that fill only the first bin suffice. The 7-bin
  spectrum rejects those solutions.
* The fit is degenerate in `d_mu5^2 / cτ` at long lifetime.

![Spectra in the two-state model](figures/spectra_two_state.png)

The external constraints are derived for the single-HNL portal and have not
been recast for this model. We expect that recast to be the decisive test of
the preferred `d_mu5` of 6e-6 to 2e-5 GeV⁻¹. We follow DarkNews in taking
`N5 -> nu gamma` to be absent. `notebooks/three_plus_two.ipynb` predates this
method and has not been updated.

## Validation

**Against the publication.** `scripts/validate_against_paper.py` reproduces
numbers of arXiv:2502.06064v2 and its Supplemental Material from the HEPData
tables alone.

| quantity | ours | published | source |
|---|---|---|---|
| 1γ0p ROI χ², 0 to 600 MeV, Pearson | 14.04 | 14.04 | Supp. Fig. 13 |
| LEE Δχ², shower energy, CNP | −3.485 | −3.455 | Supp. Fig. 15 |
| LEE Δχ², shower angle, CNP | −3.342 | −3.342 | Supp. Fig. 16 |
| 1γ0p ROI excess | 92.2 | 93 ± 22 ± 35 | abstract |
| 1γXp data, unconstrained prediction | 678, 608.4 | 678, 608 | Table I |

The two Δχ² tests fix the choices that matter: the constrained prediction,
the "(no LEE model)" column as the null, the CNP statistic, and the inclusion
of the 1250 to 3000 MeV overflow bin in the shower-energy fit. The 1γXp
constrained prediction sums to 557.8 against 564 ± 24 ± 51 in Table I, a 1.1%
difference. The HEPData tables cached in `data/hepdata` are identical to
version 1 of the record.

**Of the simulation.**

| check | result | script |
|---|---|---|
| decay width against DarkNews | agree to all printed digits | `check_decay_width.py` |
| ⟨cos θ*_γ⟩ on generated events, ten masses | −1/3 (flipped) and +1/3 (conserved helicity), pulls below 2.9σ | `check_decay_kinematics.py --events` |
| SIREN rate against an analytic integral | ratio 1.07, a +0.7σ pull on 147 active-volume events (200 MeV) | `validate_normalization.py` |
| SIREN decay probability against straight-line transport | 1.0001 | notebook, Section 5 |
| 5, 20, and 80 mrad strata in their common range | agree within Monte Carlo errors | notebook, Section 3 |
| coupling reweighting against direct simulation, 80 MeV, d_mu from 1e-7 to 1.5e-6 GeV⁻¹ | ratios 0.97 to 1.02, pulls below 0.5σ | `validate_reweight.py` |
| the same near the limit at 470 MeV and 1 GeV, paired events | ratio 1.001 at both | `validate_reweight_high_mass.py` |
| NC Δ radiative photons through our conversion and fiducial requirements, with the published Δ efficiency | 21.8 selected against 19 ± 21 published | `validate_delta_radiative.py` |

## Spectra

MicroBooNE releases the 1γ0p shower energy in two binnings: six bins of
100 MeV up to 600 MeV plus one bin to 3000 MeV (Fig. 4), and eleven bins of
100 MeV from 150 to 1250 MeV plus an overflow bin (Fig. 6). The 7-bin spectrum
covers the range where the excess is reported and includes the photons below
150 MeV. The shower angle comes in nine bins of cos θ. We also fit the
16-bin shower energy of the inclusive 1γXp sample. `scripts/compute_limits.py`
runs all four, and `scripts/plot_regions.py` draws them.

## Modeling notes

**Neutrino directions.** Neutrinos are injected from a point at the target
into cones of 5, 20, and 80 mrad around the beam axis, and the runs are pooled
as SIREN pools several injectors. The narrow cones supply the statistics near
the axis and the wide cone supplies the tail. With the default flux model the
rate converges within 80 mrad at all masses.

**Off-axis flux.** The tabulated BNB flux holds on axis. We model the flux at
an angle θ with `pi -> mu nu` kinematics and a Gaussian spread of pion
directions of width σ_π = 20 mrad, fitted to reproduce the table on axis
(`flux.OffAxisModel`). The flux at 80 mrad is 35% of the on-axis flux, and the
mean energy drops from 0.81 to 0.31 GeV. The value of σ_π is our choice and
is not taken from a beam simulation.

**Decay volume and photon conversion.** The published signal is a photon
above 20 MeV whose shower starts at least 3 cm inside the TPC boundary. SIREN
places the HNL decay in a box that extends the active TPC by 0.5 m in x and y,
1.0 m upstream, and 0.3 m downstream. We propagate the photon and weight the
event by the probability that it converts inside the fiducial volume, with a
conversion length of `17.9 cm (1 + 0.1/sqrt(E/GeV))`, our approximation for
argon. The net rate is 0.90 to 0.98 of the rate with decays in the active
volume and no conversion requirement. The decay vertex moves along the HNL
path with the coupling, so the reweighting averages the conversion probability
over the decay position at each coupling.

**Survival factor.** SIREN's event weight contains the probability
`1 - exp(-l/lambda)` to decay inside the decay volume, but not the
probability `exp(-L/lambda)` to survive from the production vertex to the
detector. SIREN 0.1.0 exposes the latter through
`Weighter.GetSurvivalProbabilities`. We store both per event and multiply
them at load time. At 80 MeV and the reference coupling the survival factor
reduces the dirt rate that decays in the decay volume from 721 to 518 events.

**Coupling reweighting.** Production and decay both scale as `d_mu^2`, so one
simulation per mass covers the coupling axis,

```
w(d) = w(d_ref) (d/d_ref)^2 P(d)/P(d_ref),
P(d) = exp(-L/lambda) (1 - exp(-l/lambda)),   lambda ∝ 1/d^2,
```

where `L` is the distance from production to the decay volume and `l` the
chord through it. Both optical depths at the reference coupling come from the
stored SIREN probabilities.

**Proton veto.** The 1γ0p sample has no proton above 35 MeV of kinetic
energy. We veto events produced inside the active volume by scattering on a
proton with a recoil above that threshold. The veto removes 19% of the
detector-produced rate at 470 MeV and a negligible fraction at 80 MeV.

## Conventions

The literature writes the operator with coefficient `d_mu`. DarkNews uses
`mu_tr_mu4`, with

```
mu_tr_mu4 = 2 * d_mu.
```

`DipoleModel` takes `d_mu` and applies the factor once.

The decay width in DarkNews 1.1 is

```
Gamma(N -> nu gamma) = d_mu^2 m_N^3 / (4 pi)      (Dirac, twice that for Majorana),
```

which is the normalization that follows from the Lagrangian above
(`scripts/derive_dipole_width.py`). DarkNews 0.4 used `8 pi` for the Dirac
case.

The photon distribution in the rest frame of a Dirac HNL of helicity `h` is
`dGamma/dcos(theta_gamma) ∝ 1 - 2 h cos(theta_gamma)`, and it is flat for a
Majorana HNL. Upscattering flips the helicity in more than 99% of the rate at
80 MeV and in 93% at 470 MeV. The photon is then emitted backward on average,
with `<cos theta*> = -1/3` and `<E_gamma> ≃ E_N / 3`. DarkNews 1.1 samples
this distribution correctly, and the correction we applied to earlier versions
(`fix_decay_angle`) is removed.

## Assumptions

* The neutrino source is a point at the target, although the decay region is
  50 m long.
* The off-axis flux follows the model above, with σ_π = 20 mrad.
* The flux table is rescaled from 541 m to the MicroBooNE baseline by `1/r^2`.
* MicroBooNE publishes the efficiency in true photon energy and angle, but no
  migration matrix. We apply a Gaussian energy smearing of 15%.
* The 1γ0p efficiency grid spans 150 to 1250 MeV. Outside it we use the
  energy dependence of the inclusive 1γXp map, and no efficiency below 20 MeV.
* We assume the 1γ0p efficiency map applies to HNL photons.
* The fiducial volume is the active volume of the SIREN model, 86.7 t, reduced
  by 3 cm on each face. All materials attenuate photons like argon per unit
  mass.
* The energy and angle fits are never combined.
* The densities are those of the SIREN SBN model. The dirt rate is linear in
  the density of the till.
* The dirt class contains all material that is neither the absorber nor the
  argon, including the target hall, the enclosure, and the cryostat.
* No timing cut is applied.

## License

MIT, see [LICENSE](LICENSE).
