# Dipole-portal heavy neutral leptons on the BNB, confronted with MicroBooNE

A muon neutrino with a transition magnetic moment to a heavy neutral lepton
(HNL) upscatters on a nucleus, and the HNL decays to a single photon,

$$\nu_\mu + A \to N + A, \qquad N \to \nu\,\gamma, \qquad
\mathcal{L} \supset d_\mu\,(\bar\nu_L \sigma_{\lambda\rho} N) F^{\lambda\rho} + \text{h.c.},$$

where $d_\mu$ is the dipole coupling and $N$ the HNL of mass $m_N$. The
coherent cross section grows as $Z^2$, so production happens along the whole
Booster Neutrino Beam (BNB): in the 50 m absorber, in 405 m of dirt, and in
the liquid argon of MicroBooNE. We simulate all three, following the dump,
dirt, and detector decomposition of
[arXiv:2501.09840](https://arxiv.org/abs/2501.09840).

We confront the prediction with the MicroBooNE inclusive single-photon search
([arXiv:2502.06064](https://arxiv.org/abs/2502.06064), HEPData
[ins2878293](https://www.hepdata.net/record/ins2878293)), which reports an
excess of 93 events below 600 MeV in its zero-proton ($1\gamma0p$) sample.

**Tools.** [SIREN](https://github.com/Harvard-Neutrino/SIREN) 0.1.0 for the
geometry, transport, and event weighting. DarkNews 1.1 for the upscattering
cross sections and the HNL decay.

This document is divided as follows. Section 1 gives the results. Sections 2
and 3 describe the geometry and the treatment of the neutrino directions.
Section 4 covers the decay rate and the photon angle, and Section 5 the event
weights. Section 6 collects the validation. Sections 7 and 8 confront the data
and vary the assumptions. Section 9 turns to a model with two heavy states,
and Sections 10 and 11 list the assumptions and the commands.

---

## 1. Results

We test the model with two projections of the $1\gamma0p$ sample at
$6.34\times10^{20}$ POT: the shower energy and the shower angle. The two
spectra contain the same events and no covariance between them is published,
so we treat them as separate tests and never add their $\chi^2$.

**Limits.** The table gives the 95% CL upper limits on $d_\mu$ [GeV$^{-1}$]
for a Dirac HNL from each spectrum, and the best-fit $\Delta\chi^2$ with
respect to the background-only hypothesis. The limits are one-sided, with one
degree of freedom at fixed mass. The energy spectrum comes in two published
binnings: seven bins from 0 to 600 MeV plus overflow (Fig. 4 of the paper),
and twelve bins from 150 to 1250 MeV plus overflow (Fig. 6). The last rows
use the inclusive $1\gamma Xp$ energy spectrum without the proton veto. We
simulate 19 masses from 10 MeV to 1 GeV and list ten of them. The limits are
strongest at 100 MeV, where they reach $4.0\times10^{-7}$ (7 bins),
$4.4\times10^{-7}$ (12 bins), and $3.3\times10^{-7}$ GeV$^{-1}$ (angle).

| $m_N$ [MeV] | 10 | 20 | 50 | 80 | 120 | 200 | 300 | 470 | 600 | 1000 |
|---|---|---|---|---|---|---|---|---|---|---|
| energy, 7 bins, 95% CL | 1.85e-6 | 1.04e-6 | 5.24e-7 | 4.15e-7 | 4.16e-7 | 5.99e-7 | 9.33e-7 | 1.78e-6 | 3.24e-6 | 1.07e-5 |
| energy, 12 bins, 95% CL | 2.41e-6 | 1.28e-6 | 6.09e-7 | 4.56e-7 | 4.54e-7 | 6.08e-7 | 9.34e-7 | 1.77e-6 | 3.16e-6 | 1.11e-5 |
| angle, 9 bins, 95% CL | 1.76e-6 | 9.61e-7 | 4.60e-7 | 3.48e-7 | 3.35e-7 | 4.95e-7 | 8.56e-7 | 2.23e-6 | 4.69e-6 | 2.31e-5 |
| $1\gamma Xp$ energy, 16 bins, 95% CL | 2.03e-6 | 1.15e-6 | 5.88e-7 | 4.72e-7 | 5.00e-7 | 7.08e-7 | 1.09e-6 | 2.11e-6 | 3.54e-6 | 8.79e-6 |
| energy, 7 bins, $\Delta\chi^2$ | 2.9 | 3.7 | 4.5 | 4.6 | 4.5 | 3.8 | 3.0 | 0.9 | 0.5 | 0.0 |
| energy, 12 bins, $\Delta\chi^2$ | 7.8 | 7.5 | 6.6 | 5.4 | 4.8 | 4.1 | 4.0 | 2.5 | 1.7 | 1.5 |
| angle, 9 bins, $\Delta\chi^2$ | 2.4 | 2.4 | 2.3 | 2.4 | 2.5 | 2.6 | 2.9 | 3.1 | 3.4 | 3.3 |
| $1\gamma Xp$ energy, $\Delta\chi^2$ | 2.5 | 3.3 | 4.7 | 5.5 | 6.1 | 6.4 | 6.2 | 4.7 | 4.7 | 1.3 |

**The angle is the stronger test up to 300 MeV, and the energy from 380 MeV.** The
signal photons are forward, with 98% of the selected signal at
$\cos\theta > 0.78$ for $m_N = 80$ MeV, so the last angular bin carries the
sensitivity at low mass. At 1 GeV the energy limit is stronger by a factor of
2.1 to 2.2.

**Neither MiniBooNE benchmark is excluded.** At 470 MeV the 95% CL limits are
$1.8\times10^{-6}$ (energy) and $2.2\times10^{-6}$ GeV$^{-1}$ (angle), above
the $1.25\times10^{-6}$ GeV$^{-1}$ of the MiniBooNE energy-spectrum fit. At
80 MeV they are $4.2\times10^{-7}$ and $3.5\times10^{-7}$ GeV$^{-1}$, above the
$1.7\times10^{-7}$ GeV$^{-1}$ of the MiniBooNE angular fit.

**The preference for a signal is weak and depends on the spectrum.** The
background-only $\chi^2$ is 13.8 for 7 bins ($p = 0.055$), 23.8 for 12 bins
($p = 0.022$), and 10.9 for 9 angular bins ($p = 0.28$). The largest
improvement is $\Delta\chi^2 = 7.8$ ($2.8\sigma$ local) in the 12-bin energy
fit at 10 MeV, 5.0 in the 7-bin fit at 100 MeV, and 3.6 in the angle fit at
800 MeV. For two parameters, only the 12-bin fit disfavors the background-only
hypothesis at 95% CL ($\Delta\chi^2 > 5.99$).

**The angle disfavors the low-mass preference of the 12-bin fit.** At the
couplings preferred by that fit, the angle $\chi^2$ rises by 14, 19, 19, 6,
and 11 at 10, 20, 30, 50, and 65 MeV, and by 1 to 3 from 80 to 120 MeV. The couplings preferred by the 7-bin fit are lower
and change the angle $\chi^2$ by $-3.0$ to $+1.2$ over the whole mass range.
At 1 GeV the coupling preferred by the angle raises the energy $\chi^2$ by 14
to 18. From 200 to 470 MeV all three fits improve at the same coupling: at
470 MeV and $d_\mu = 1.3\times10^{-6}$ GeV$^{-1}$, next to the MiniBooNE
energy-fit benchmark, the 12-bin energy $\chi^2$ falls by 2.5 and the angle
$\chi^2$ by 2.4. These are local values below $2\sigma$ each, and they cannot
be added.

**The dirt sets the limit up to 120 MeV, and the argon from 200 MeV.** Both
contribute at 150 MeV. The absorber never drives the limit at this baseline.

**The one-proton sample gives a weaker limit.** No $1\gamma Np$ spectrum is
published with a constrained covariance. The one-proton bin of the
unconstrained proton multiplicity (Fig. 3 of the paper) holds 161 events
against a prediction of $186.4 \pm 45.7$ (syst), which allows 57 signal events
at 95% CL. Only upscattering on a proton in the active argon with a recoil
above 35 MeV enters, and we pass it through the inclusive $1\gamma Xp$
efficiency. The resulting limit is 19 times weaker than the 7-bin $1\gamma0p$
limit at 10 MeV, 2.3 times at 470 MeV, and 1.2 times at 800 MeV
(`scripts/proton_bin_limit.py`).

![Regions from the energy and angular spectra](figures/final_regions_energy7_angle.png)

*Left: the $(m_N, d_\mu)$ plane tested with the 7-bin $1\gamma0p$ shower-energy
spectrum. Right: the same with the shower-angle spectrum. Solid lines are our
95% CL limits and the shading above them the excluded regions. The dashed line
in each panel repeats the limit of the other. The navy regions are preferred
at 68% CL for two degrees of freedom, and are interpolated between the
simulated masses. We draw a preferred region only at confidence levels where
the fit disfavors the absence of a signal. Grey regions are existing
constraints, pink and green the MiniBooNE preferred regions, and the blue and
black lines the MINERvA limits, all taken from `nu-dipole`. Dashed diagonals
show constant proper decay length. The star is the MiniBooNE energy-fit
benchmark. The two spectra exclude similar regions. The energy fit prefers
masses up to 300 MeV and not 380 MeV, and the angle fit does not select a
mass.*

![Regions with the 12-bin energy spectrum](figures/final_regions_energy_angle.png)

*As above, with the 12-bin shower-energy spectrum on the left. Its preferred
region is drawn at 68% (solid) and 95% CL (dashed). The 68% region below
100 MeV lies above the angle limit.*

![Summary](figures/final_regions_summary.png)

*Both tests on one plane: the 95% CL limits from the 7-bin energy (orange) and
angle (dark red) spectra, and their 68% CL preferred regions (navy for the
energy, hatched with a dashed outline for the angle).
The dashed brown line is the 95% CL counting limit from the one-proton bin.*

**What limits the result.** The selection efficiency is the largest
unquantified input. The published efficiency depends on the event category:
about 21% for NC $\Delta$ radiative photons and 4% for photons from outside
the fiducial volume (Supplemental Fig. 4). The $1\gamma0p$ map that we assume
gives 10% to 13% for our signal. With the rate scaling as $d_\mu^4$ at small
coupling, we estimate that a $\Delta$-like efficiency would lower the limits
by 12% to 17%, and an out-of-volume-like one would raise them by 25% to 33%.
The preferred regions shift by the same factors. The second gap is the energy migration, for which no matrix
is published.

---

## 2. The beamline

We use the SBN geometry shipped with SIREN,
`load_detector("SBN", detector="MicroBooNE")`, without modification. The
target center sits 468.2 m upstream of the TPC center.

![Beamline density](figures/02_beamline_density.png)

*Density of the SIREN model on the beam axis, from the target to the TPC.*

The table gives the on-axis column depth of each production region, computed
from the profile in `data/beamline/beamline_profile.json`.

| region | content | column depth [g/cm²] | share |
|---|---|---|---|
| Decay region | 45.7 m of air and target-hall aluminum | 22 | 0.03% |
| **Absorber** | 3.36 m of steel (7.86 g/cm³) and 1.49 m of concrete (2.15 g/cm³) | 2961 | 3.6% |
| **Dirt** | 390 m of glacial till (1.9 g/cm³), 15.2 m of fill (1.7 g/cm³), 0.46 m of concrete, cryostat | 7.68e4 | 94.3% |
| **Detector** | liquid argon (1.4 g/cm³), 10.4 m active | 1702 | 2.1% |

The active argon mass is 86.7 t. We classify each upscattering vertex by the
SIREN sector that contains it. The dirt class holds everything that is neither
the absorber nor the argon, so it includes the enclosure and the cryostat
steel.

The absorber of the SIREN model is 5.2 m long and mostly steel. The earlier
version of this analysis used a 4.21 m iron block and dirt at 2.9 g/cm³. The
dirt column depth is 35% lower in the SIREN model.

---

## 3. Neutrino directions and the off-axis flux

The earlier analysis injected neutrinos along a tube parallel to the beam
axis. We now inject them from a point at the target, so that the angle of the
neutrino with respect to the axis, $\theta_\nu$, is physical. This matters for
two reasons: the upscattered HNL is deflected by tens of milliradians, so
neutrinos that miss the detector contribute, and the flux away from the axis
is lower and softer.

### Stratified cones

SIREN keeps an attempt only if the HNL crosses the decay volume (Section 5). The kept
fraction falls from 3.5% for a 6 mrad cone to 0.2% for a 60 mrad cone, while
most of the rate sits near the axis. We therefore simulate each mass with
cones of 5, 20, and 80 mrad (2, 3, and 3 runs of 200,000 attempts) and pool
them. An event at angle $\theta$ from run $j$ gets the weight

$$w = \frac{w_j\,N_j/\Delta\Omega_j}{\sum_{i:\,\theta<\theta_i} N_i/\Delta\Omega_i},$$

where $w_j$ is the SIREN weight, $N_i$ the number of attempts, and
$\Delta\Omega_i$ the solid angle of run $i$.

The strata agree in their common range. At 80 MeV and the reference coupling,
the rate within 5 mrad is $73.3\pm0.5$, $71.9\pm1.4$, and $64.7\pm5.4$ events
from the 5, 20, and 80 mrad cones.

### The flux model

The tabulated BNB flux holds on axis. No off-axis BNB flux is public, so we
model the angular dependence with three assumptions: i) all $\nu_\mu$ come
from $\pi\to\mu\nu$, ii) the source is a point at the target, and iii) the
pion directions are Gaussian around the axis with width $\sigma_\pi$ in each
transverse projection. We fit the pion spectrum so that the model reproduces
the table on axis, and weight each event by the ratio
$R(E_\nu,\theta_\nu) = \Phi(E_\nu,\theta_\nu)/\Phi(E_\nu,0)$.

We take $\sigma_\pi = 20$ mrad. This value is our choice and is not taken
from a beam simulation. Section 8 varies it.

| $\theta_\nu$ [mrad] | 0 | 5 | 10 | 20 | 40 | 80 |
|---|---|---|---|---|---|---|
| flux / on-axis | 1 | 0.993 | 0.972 | 0.895 | 0.677 | 0.350 |
| $\langle E_\nu\rangle$ [GeV] | 0.808 | 0.804 | 0.790 | 0.738 | 0.576 | 0.313 |

![Off-axis flux](figures/03b_off_axis_flux.png)

*The flux model of `flux.OffAxisModel` at several angles from the beam axis.*

![Neutrino angle](figures/04b_neutrino_angle.png)

*Rate within a maximum neutrino angle, relative to the default total, at the
reference couplings. Solid lines use the off-axis flux model and dotted lines
the on-axis flux at all angles. Pink is $m_N = 80$ MeV and orange 470 MeV.
With the flux model the rate converges within 80 mrad. With the on-axis flux
everywhere it does not at 470 MeV.*

The pion model treats kaon parents as pions, so it falls too steeply with
angle above $E_\nu \simeq 2.5$ GeV. A flux prediction binned in angle from the BNB beam
simulation would replace it.

---

## 4. The decay rate and the photon angle

**Normalization.** DarkNews 1.1 uses

$$\Gamma(N \to \nu\gamma) = \frac{d_\mu^2 m_N^3}{4\pi}\quad(\text{Dirac}),$$

and twice that for a Majorana HNL. This is the width that follows from the
Lagrangian above, as we verify with an independent helicity-amplitude
calculation (`scripts/derive_dipole_width.py`). DarkNews 0.4, used in the
earlier version of this analysis, had $8\pi$ for the Dirac case, so all decay
lengths are now half as long at the same coupling. The conventions are related
by $\mu_{\rm tr}^{\mu4} = 2 d_\mu$.

| benchmark | $m_N$ | $d_\mu$ [GeV$^{-1}$] | $c\tau$ |
|---|---|---|---|
| MiniBooNE energy fit | 470 MeV | 1.25e-6 | 1.53 cm |
| MiniBooNE angular fit | 80 MeV | 1.7e-7 | 168 m |

**Angle.** For a Dirac HNL of helicity $h$, the photon distribution in the HNL
rest frame is

$$\frac{d\Gamma}{d\cos\theta^*_\gamma} \propto 1 - 2h\cos\theta^*_\gamma,$$

where $\theta^*_\gamma$ is the angle between the photon and the HNL direction
of flight. It is flat for a Majorana HNL. The lab energy is
$E_\gamma = \gamma E^*(1+\beta\cos\theta^*_\gamma)$, so the sign of the
asymmetry changes the mean photon energy by a factor of two.

The dipole vertex flips chirality, so the upscattered HNL is mostly
right-handed ($h=+1/2$) and the photon is emitted backward on average. The
generated events reproduce this at the ten masses of the base grid, with every
pull below $2.9\sigma$ (`scripts/check_decay_kinematics.py --events`).

| $m_N$ [MeV] | helicity | rate share | $\langle\cos\theta^*_\gamma\rangle$ | expected | $\langle E_\gamma/E_N\rangle$ |
|---|---|---|---|---|---|
| 80 | flipped | 99.8% | $-0.334\pm0.002$ | $-1/3$ | 0.33 |
| 80 | conserved | 0.2% | $+0.351\pm0.033$ | $+1/3$ | 0.65 |
| 470 | flipped | 93.1% | $-0.332\pm0.003$ | $-1/3$ | 0.36 |
| 470 | conserved | 6.9% | $+0.309\pm0.009$ | $+1/3$ | 0.60 |

DarkNews 0.4 sampled the mirrored distribution, which the earlier analysis
repaired after the fact with `events.fix_decay_angle`. DarkNews 1.1 samples
the correct one and the repair is removed. We now also simulate the
helicity-conserving channels, and scattering on the neutron magnetic moment
for $m_N \geq 250$ MeV.

---

## 5. Event weights

### The decay volume and the photon conversion

The published signal is a photon above 20 MeV whose shower starts at least
3 cm inside the TPC boundary. The HNL may therefore decay outside that
fiducial volume, and a photon from a decay inside it may leave before it
converts. We let SIREN place the decay in a box that extends the active TPC by
0.5 m in $x$ and $y$, 1.0 m upstream, and 0.3 m downstream (hereafter the
decay volume). We then propagate the photon from the decay vertex and weight
the event by the probability that it converts inside the fiducial volume,

$$P_{\rm conv} = e^{-X/(\rho\lambda_\gamma)}\left(1-e^{-\ell_\gamma/\lambda_\gamma}\right),
\qquad \lambda_\gamma(E) = 17.9\ {\rm cm}\times\left(1+\frac{0.1}{\sqrt{E/{\rm GeV}}}\right),$$

where $X$ is the column depth between the decay vertex and the fiducial
volume, taken from the SIREN geometry, $\rho$ the density of liquid argon,
$\ell_\gamma$ the chord of the photon through the fiducial volume, and
$\lambda_\gamma$ the conversion length. The expression for $\lambda_\gamma$ is
our approximation to the pair-production length in argon (24 cm at 100 MeV),
and we assume that all materials attenuate like argon per unit mass.

At the limit, $P_{\rm conv}$ averages 0.88 to 0.95 for decays inside the active
volume, and decays outside it supply 3% to 6% of the rate. The net rate is
0.90 to 0.98 of the one obtained with decays in the full active volume and no
conversion requirement.

### The survival factor

SIREN's event weight contains the probability to decay inside the decay
volume given that the HNL arrived, $1-e^{-\ell/\lambda}$, where $\ell$ is the
chord through the volume and $\lambda$ the decay length. It does not contain
the probability to survive from the production vertex, $e^{-L/\lambda}$, where
$L$ is the distance to the volume. SIREN 0.1.0 exposes that factor through
`Weighter.GetSurvivalProbabilities`. We store both probabilities for every
event at generation time and multiply them when loading.

At 80 MeV and the reference coupling ($\lambda \gg 468$ m), the survival
factor reduces the dirt rate that decays in the decay volume from 721 to 518
events. Its effect grows with the coupling, i.e., toward the region where the
limit is set. SIREN's decay probability agrees with a straight-line
calculation that uses our analytic width to a mean ratio of 1.0001.

### Reweighting in the coupling

Production and decay both scale as $d_\mu^2$, so one simulation per mass
covers the coupling axis. The cross-section tables are also filled once per
mass and rescaled by $d_\mu^2$ (`bnb_dipole/tables.py`). The weights follow

$$w(d) = w(d_{\rm ref})\left(\frac{d}{d_{\rm ref}}\right)^{2}\frac{P(d)}{P(d_{\rm ref})},
\qquad P(d) = e^{-L/\lambda}\left(1-e^{-\ell/\lambda}\right),$$

where $\lambda \propto 1/d^2$. We take $L/\lambda$ and $\ell/\lambda$ at the
reference coupling from the two stored SIREN probabilities, so the reweighting
needs no geometry of its own. The rate scales as $d^4$ at small coupling and
turns over once the HNL decays before it arrives.

The decay vertex also moves with the coupling. The reference run spreads the
decays along the chord, while at large coupling they sit within centimeters
of its start, and the photon conversion probability follows the vertex. We
therefore replace the conversion probability of the simulated vertex by its
average over the decay position, distributed as $e^{-x/\lambda}$ on the chord
at the target coupling (`reweight.mean_conversion`). We evaluate it in 14
cells of the chord and assume liquid argon between the decay vertex and the
fiducial volume, which reproduces the rate from the SIREN column depth to 1%.
Without this step the rate at the limit is 12% to 16% too low from 300 to
800 MeV, and within 3% below 200 MeV.

![Reweight validation](figures/09_reweight_validation.png)

*Top: rate at 80 MeV against the coupling, from direct simulations (points)
and from the reweighted reference sample (line). Bottom: their ratio.*

`scripts/validate_reweight.py` simulates $m_N = 80$ MeV directly at
$d_\mu = 10^{-7}$, $2.5\times10^{-7}$, $6\times10^{-7}$, and
$1.5\times10^{-6}$ GeV$^{-1}$, and reweights the $2.5\times10^{-7}$ sample to
the others. The ratios are 0.97 to 1.02 with pulls below $0.5\sigma$, while
the rate changes by a factor of 3000. `scripts/validate_reweight_high_mass.py`
repeats the test near the limit, at 470 MeV ($1.9\times10^{-6}$ GeV$^{-1}$)
and 1 GeV ($9\times10^{-6}$ GeV$^{-1}$), where the reweighting spans a factor
of 275 and $5.5\times10^{6}$ in coupling. The ratio is 1.001 at both, against
0.87 and 0.79 without the average over the decay position. Runs with the same
seed contain the same upscattering events, so the comparisons are paired and
test the coupling dependence of the weights. The high-mass samples have only
20 and 11 effective events at these couplings.

### The proton veto

The $1\gamma0p$ sample has no proton with kinetic energy above 35 MeV. We veto
events produced inside the active volume by scattering on a proton that
recoils above that threshold. The veto removes 19% of the detector-produced
rate at 470 MeV and a negligible fraction at 80 MeV, where coherent scattering
dominates. The fit to the inclusive $1\gamma Xp$ sample applies no veto and
uses the inclusive efficiency map for events with a visible proton.

---

## 6. Validation

### Against the publication

`scripts/validate_against_paper.py` reproduces the collaboration's test
statistics from the HEPData tables alone.

| quantity | ours | published | source |
|---|---|---|---|
| $1\gamma0p$ ROI $\chi^2$, 0 to 600 MeV, Pearson | 14.04 | 14.04 | Supp. Fig. 13 |
| LEE $\Delta\chi^2$, shower angle, CNP | −3.342 | −3.342 | Supp. Fig. 16 |
| LEE $\Delta\chi^2$, shower energy, CNP | −3.485 | −3.455 | Supp. Fig. 15 |
| $1\gamma0p$ ROI excess | 92.2 | 93 ± 22 ± 35 | abstract |
| $1\gamma$Xp data, unconstrained prediction | 678, 608.4 | 678, 608 | Table I |

The two $\Delta\chi^2$ tests fix the choices that matter: the constrained
prediction, the "(no LEE model)" column as the null, the CNP statistic, and
the inclusion of the 1250 to 3000 MeV overflow bin in the shower-energy fit.
The $1\gamma$Xp constrained prediction sums to 557.8 against $564\pm24\pm51$
in Table I, a 1.1% difference. The seven-bin $1\gamma0p$ spectrum with its
overflow bin gives a Pearson $\chi^2$ of 14.40 for 7 bins, as quoted in the
Supplemental Material.

The HEPData tables cached in `data/hepdata` are identical to version 1 of the
record, the only one released. Version 3 of the paper changes no number used
here.

### Of the simulation

| check | result |
|---|---|
| decay width against DarkNews (`check_decay_width.py`) | agree to all printed digits |
| SIREN rate against an analytic integral (`validate_normalization.py`) | ratio 1.07, a +0.7σ pull on 147 active-volume events (200 MeV) |
| SIREN decay probability against straight-line transport | 1.0001 |
| rest-frame photon angle on the events, ten masses | pulls below $2.9\sigma$ |
| cone strata in their common angular range | agree within Monte Carlo errors |
| coupling reweighting against direct simulation, 80 MeV, $d_\mu$ from $10^{-7}$ to $1.5\times10^{-6}$ GeV$^{-1}$ | ratios 0.97 to 1.02, pulls below $0.5\sigma$ |
| the same near the limit at 470 MeV and 1 GeV, paired events (`validate_reweight_high_mass.py`) | ratio 1.001 at both |
| shared cross-section tables rescaled to another coupling | totals within $2\times10^{-4}$ of a direct fill |
| rate with shared tables against per-run tables, 80 MeV, three runs | $-1.4\%\pm1.7\%$ |

### Of the selection chain

`scripts/validate_delta_radiative.py` tests our normalization conventions on a
Standard Model process. We generate NC $\Delta\to N\gamma$ photons with a toy
model (free nucleon at rest, Breit-Wigner in the invariant mass, isotropic
decay), normalize them to the 124.1 events in the active volume that
MicroBooNE quotes for $6.80\times10^{20}$ POT (arXiv:2110.00409), and pass them
through our conversion and fiducial requirements.

| quantity | value |
|---|---|
| NC $\Delta$ radiative events in the active volume, $6.34\times10^{20}$ POT | 115.7 |
| fraction converting in the fiducial volume above 20 MeV | 0.88 |
| selected, with the $\Delta$ efficiency of Supp. Fig. 4 | 21.8 |
| selected, published (Table II) | $19\pm21$ |
| selected, with the $1\gamma0p$ efficiency map | 9.1 |
| selected, with the inclusive $1\gamma Xp$ efficiency map | 7.4 |

With the efficiency published for this category we recover the published
count to 15%. The two efficiency maps on HEPData underestimate it by a factor
of 2.1 to 2.6, because they average over categories with lower efficiency.
This is the origin of the efficiency uncertainty quoted in Section 1.

### The detector response

![Selection efficiency](figures/11_selection_efficiency.png)

*The published $1\gamma0p$ selection efficiency in true photon energy and
angle.*

The published $1\gamma0p$ efficiency is defined for true single-photon events
with no other particles, which matches our signal. It spans 150 to 1250 MeV,
while the signal definition starts at 20 MeV and the spectra extend to
3000 MeV. Outside that range we use the energy dependence of the inclusive
$1\gamma Xp$ map, which is tabulated from 0 to 1500 MeV: no efficiency below
20 MeV, the 150 to 250 MeV row scaled by 0.65 from 20 to 100 MeV and by 0.80
from 100 to 150 MeV, and the last row above 1250 MeV. We assume that the two
maps have the same energy dependence outside the $1\gamma0p$ grid. Below
150 MeV sit 33% of the selected signal at 20 MeV and 4% at 470 MeV, and above
1250 MeV sit 12% at 470 MeV and 33% at 1 GeV.

MicroBooNE does not release a migration matrix, so we assume a Gaussian energy
smearing of 15%, integrated analytically over each bin, and no smearing in
angle.

---

## 7. Confronting the data

![1g0p spectrum](figures/10_uboone_1g0p_spectrum.png)

*The $1\gamma0p$ shower-energy spectrum from HEPData, with the constrained
prediction.*

### Where the signal comes from

![Production vertex](figures/04_production_vertex_z.png)

*Position of the upscattering vertex along the beam axis for events that decay
in the decay volume, at the reference couplings.*

| | | |
|---|---|---|
| ![Photon energy](figures/06_photon_energy_by_region.png) | ![Photon angle](figures/07_photon_angle_by_region.png) | ![Arrival delay](figures/08_arrival_delay_by_region.png) |

*Left: true photon energy by production region. Center: photon angle with
respect to the beam. Right: arrival delay relative to a light-speed particle
that reaches the same decay vertex from the target.*

At the 80 MeV angular-fit benchmark the selected signal is 4.3 events, 95%
from the dirt. The photons are forward, with 98% of the selected signal at
$\cos\theta > 0.78$.

HNLs produced in the argon arrive with the beam (median delay 0.1 ns at
80 MeV). Those produced in the dirt are late. At the reference couplings the
median dirt delay is 3.7 ns at 80 MeV, with 10% of events later than 18 ns,
and 22 ns at 470 MeV. No timing cut is applied here or in the published
search.

### The energy spectrum

![Signal vs excess](figures/13_signal_vs_excess.png)

*The best-fit signal of the 12-bin energy fit at $m_N = 80$ MeV, stacked by
production region, against the observed excess over the constrained
prediction.*

At 80 MeV the 12-bin fit prefers $d_\mu = 3.8\times10^{-7}$ GeV$^{-1}$, with 70
selected signal events, and lowers $\chi^2$ from 23.8 to 18.2 ($2.4\sigma$
local). The excess is concentrated at low energy: 48 of the 83 excess events
sit in the 150 to 250 MeV bin, which the soft photon of the right-handed HNL
populates. The 7-bin spectrum adds the 0 to 150 MeV range, where the data
show no comparable excess, and its preference is weaker ($\Delta\chi^2 = 4.6$
at $d_\mu = 3.6\times10^{-7}$ GeV$^{-1}$).

![Shape comparison](figures/15_shape_comparison.png)

*Shapes of the two MiniBooNE benchmarks (pink: 80 MeV, orange: 470 MeV) and of
the observed excess (black), each normalized over the plotted range.*

The MiniBooNE benchmarks predict 4.3 (80 MeV) and 28.1 (470 MeV) selected
events and lower the 12-bin $\chi^2$ by 0.7 and 2.5.

### The angular spectrum

![Angular distribution](figures/16_angular_distribution.png)

*The $1\gamma0p$ shower-angle spectrum from HEPData, the constrained
prediction, and the prediction with the 80 MeV MiniBooNE benchmark added.*

The background-only $\chi^2$ of the angular spectrum is 10.9 for 9 bins. The
signal enters almost only the last bin, so this fit measures one number, the
excess at $\cos\theta > 0.78$. At 80 MeV it prefers
$d_\mu = 2.8\times10^{-7}$ GeV$^{-1}$ with $\Delta\chi^2 = 2.4$. The coupling
preferred by the 12-bin energy fit puts 93 events in the angular spectrum and
raises its $\chi^2$ by 4.1. A common rescaling of the efficiency shifts the
preferred coupling and leaves this tension unchanged. The tension does depend
on the efficiency below 150 MeV, which we extrapolate: a quarter of these events
fall below the range of the 12-bin spectrum.

### Best fits and MiniBooNE benchmarks on both spectra

![Spectra with best fits](figures/spectra_best_fits.png)

*Left: the 7-bin $1\gamma0p$ shower-energy spectrum, with the last bin holding
600 to 3000 MeV. Right: the shower-angle spectrum. Points are the data with
statistical errors, the grey histogram the constrained prediction, and the
hatching its systematic uncertainty. Solid lines add the signal at the best
fit of our energy (orange) and angle (dark red) fits, and dashed lines at the
MiniBooNE energy-fit (pink) and angle-fit (green) benchmarks. The lower panels
show the data and the signals after subtracting the prediction. Each legend
gives the $\chi^2$ of the hypothesis on that spectrum. The best fit of each
spectrum gains little or loses on the other.*

We compare four parameter points on the two spectra with
`scripts/plot_spectra.py`. The table gives the selected signal events and the
$\chi^2$ on each spectrum, against 13.8 (energy, 7 bins) and 10.9 (angle)
without a signal.

| point | $m_N$ [MeV] | $d_\mu$ [GeV$^{-1}$] | events | $\chi^2$ energy | $\chi^2$ angle |
|---|---|---|---|---|---|
| our energy best fit | 100 | $3.2\times10^{-7}$ | 66 | 8.8 | 10.3 |
| our angle best fit | 800 | $8.3\times10^{-6}$ | 65 to 67 | 21.2 | 7.4 |
| MiniBooNE energy fit | 470 | $1.25\times10^{-6}$ | 29 to 30 | 13.1 | 8.3 |
| MiniBooNE angle fit | 80 | $1.7\times10^{-7}$ | 5.9 | 12.9 | 10.1 |

The energy best fit fills the bins below 300 MeV and overshoots the last
angular bin, which limits its gain on the angle to 0.6. The angle best fit
puts 36 events in the energy overflow bin, where the data show no excess, and
raises the energy $\chi^2$ by 7.4. The MiniBooNE energy-fit benchmark lowers
both, by 0.7 and 2.7. The MiniBooNE angle-fit
benchmark predicts too few events to matter. With the 12-bin energy spectrum
(`--energy fine`, `figures/spectra_best_fits_12bins.png`) the best fit moves
to 10 MeV and $2.1\times10^{-6}$ GeV$^{-1}$, lowers the energy $\chi^2$ from
23.8 to 16.0, and raises the angle $\chi^2$ from 10.9 to 25.4.

### Limitations

We stress four limitations. i) The preferences are local, with no penalty for
the mass scan, and the largest one sits at the edge of our mass grid. ii) The
collaboration finds that mismodeled backgrounds can also describe the excess.
iii) The preferred regions below 100 MeV overlap existing constraints as drawn
in the exclusion plane. iv) The energy and angle preferences cannot be
combined without the joint covariance of the two spectra, which is not
public. The preference also makes the observed limits weaker than a
background-only data set would give.

### Rate turnover and the limit

| | |
|---|---|
| ![Rate vs coupling](figures/17_rate_vs_coupling.png) | ![Delta chi2](figures/18_delta_chi2_vs_coupling.png) |

*Left: selected signal rate against the coupling, by production region.
Right: $\Delta\chi^2$ against the coupling.*

At small coupling the rate rises as $d^4$. Once $\lambda$ drops below the
distance from production to the detector, the upstream regions are cut off:
first the absorber, then the dirt. The detector contribution keeps rising as
$d^2$.

![Exclusion by region](figures/final_exclusion_by_region.png)

*The 95% CL limit of the 12-bin energy fit (orange) and its preferred regions
(blue), with the limits from one production region at a time: dirt (dashed),
detector (dotted), and dump (dash-dotted).*

The table gives the 95% CL limits of the 12-bin energy fit by production
region.

| $m_N$ [MeV] | 10 | 20 | 50 | 80 | 120 | 200 | 300 | 470 |
|---|---|---|---|---|---|---|---|---|
| all regions | 2.41e-6 | 1.28e-6 | 6.09e-7 | 4.56e-7 | 4.54e-7 | 6.08e-7 | 9.34e-7 | 1.77e-6 |
| detector only | 7.13e-6 | 3.76e-6 | 1.65e-6 | 1.16e-6 | 8.70e-7 | 7.01e-7 | 9.42e-7 | 1.77e-6 |
| dirt only | 2.46e-6 | 1.30e-6 | 6.22e-7 | 4.63e-7 | 4.72e-7 | 6.42e-6 | 6.76e-6 | 1.63e-5 |
| dump only | 4.88e-6 | 2.80e-6 | 5.39e-6 | none | none | none | none | none |

---

## 8. Variations

| | |
|---|---|
| ![Response systematics](figures/21_response_systematics.png) | ![Dirt density](figures/22_dirt_density_systematics.png) |
| ![Flux model](figures/23_flux_model_systematics.png) | ![Majorana and proton veto](figures/24_majorana_and_proton_veto.png) |

*Top left: 90% CL limit for different response assumptions. Top right: for
till densities of 1.5, 1.9, and 2.3 g/cm³. Bottom left: for the flux-model
variations. Bottom right: for a Majorana HNL and without the proton veto.*

The numbers below refer to the 90% CL limit of the 12-bin energy fit unless
stated otherwise.

* **Energy resolution** (0 to 30%): the limit moves by at most 18%, without
  smearing.
* **Efficiency outside the published grid** (nearest row, or no efficiency):
  the limit moves by 0.2% with the nearest row. With no efficiency outside
  the grid it moves by 3% at 80 and 470 MeV and by 27% at 800 MeV. Photons above
  1250 MeV are 33% of the selected signal at 1 GeV.
* **Angular resolution**: smearing the shower direction by 10° (20°) weakens
  the angle limit by at most 4% (11%). The default applies no smearing.
* **Off-axis flux** ($\sigma_\pi = 0$, 40 mrad, and the on-axis flux at all
  angles): the limit moves by at most 8%, at 1 GeV for $\sigma_\pi = 0$. The
  on-axis case is truncated at 80 mrad, where its rate has not converged at
  high mass, so it is not a strict upper bound on the flux.
* **Dirt density**: the dirt rate is linear in the density of the till. We
  take 1.9 g/cm³ from the SIREN model and have not checked it against site
  data.
* **Majorana HNL**: the energy limits are 24% to 33% stronger up to 530 MeV
  and 11% at 1 GeV. The angle limits are 15% to 19% stronger up to 80 MeV and
  6% to 13% above. We build the Majorana prediction from the Dirac events
  (twice the width, flat decay angle).
* **Proton veto**: removing it changes the limit by 1% or less up to 300 MeV,
  by 2% to 5% from 380 to 530 MeV, by 14% at 600 MeV, and by 35% at 1 GeV.
* **Sample**: the inclusive $1\gamma Xp$ spectrum, with no veto, gives limits
  from 16% stronger (10 MeV) to 19% weaker (470 MeV) and 21% stronger
  (1 GeV) than the 12-bin
  $1\gamma0p$ fit.

| $m_N$ [MeV] | 10 | 80 | 200 | 470 | 1000 |
|---|---|---|---|---|---|
| Dirac, 90% CL | 2.36e-6 | 4.41e-7 | 5.75e-7 | 1.66e-6 | 1.02e-5 |
| Majorana, 90% CL | 1.74e-6 | 3.14e-7 | 3.98e-7 | 1.26e-6 | 9.04e-6 |
| Dirac, no proton veto | 2.36e-6 | 4.41e-7 | 5.74e-7 | 1.62e-6 | 6.68e-6 |

---

## 9. A second heavy state

We now turn to the model with two heavy states, $\nu_\mu A \to N_5 A$,
$N_5 \to N_4\gamma$. Can a mass splitting improve the fit to the MicroBooNE
spectra?

### Model and method

The parameters are the mass $m_5$, the splitting $\Delta = (m_5-m_4)/m_4$, the
production coupling $d_{\mu5}$, and the decay coupling $d_{45}$. The photon
energy in the $N_5$ rest frame is

$$E_\gamma^* = \frac{m_5}{2}\,f, \qquad f = 1-\frac{m_4^2}{m_5^2},$$

against $m_N/2$ in the single-HNL model, and the width of a Dirac $N_5$ is
$\Gamma = d_{45}^2 m_5^3 f^3/(4\pi)$. We follow DarkNews in taking
$N_5\to\nu\gamma$ to be absent, so that BR$(N_5\to N_4\gamma) = 1$, and we
treat $N_4$ as invisible.

The two-state prediction needs no new simulation. The upscattering is that of
the single-HNL model with $m_N = m_5$. DarkNews gives the decay the angular
distribution $1 - h\cos\theta_\gamma$ of $N\to\nu\gamma$ for any $m_4$. A boost
is linear, so the photon four-momentum of a single-HNL event times $f$ is the
photon of the two-state model. We therefore scale the photon, and reweight
the decay probability to the proper decay length $c\tau$, which we take as a
free parameter in place of $d_{45}$ (`bnb_dipole/two_state.py`).
`scripts/validate_two_state.py` compares a direct DarkNews and SIREN run at
$m_5 = 470$ MeV and $\Delta = 0.2$ with the single-HNL run of the same seed.
The 1995 events pair one to one, and the vertices, weights, and photon
four-momenta agree to $10^{-12}$ or better.

`scripts/scan_two_state.py` scans the 19 masses, 13 values of $\Delta$ from
0.01 to a massless $N_4$, and 25 values of $c\tau$ from 1 mm to 100 km. In
each cell it fits $d_{\mu5}$ to the 7-bin energy, 12-bin energy, and angle
spectra.

### Results

![Two-state improvement](figures/two_state_delta_chi2.png)

*Improvement over the background-only hypothesis,
$\chi^2_{\rm null}-\chi^2_{\rm min}$, in the $(m_5, \Delta)$ plane, with
$c\tau$ and $d_{\mu5}$ profiled. Left: the 7-bin energy spectrum. Middle: the
12-bin energy spectrum. Right: the angle spectrum. The top row is a massless
$N_4$ and the orange box marks the best cell. The 7-bin spectrum selects a
ridge of constant photon energy, and the other two do not constrain $\Delta$.*

![Two-state preferred regions](figures/two_state_regions.png)

*Regions preferred by the $1\gamma0p$ spectra in the two-state model, at
$\chi^2-\chi^2_{\rm min} = 2.30$ and $5.99$ (two degrees of freedom). Left:
the $(m_5, d_{\mu5})$ plane, with $\Delta$ and $c\tau$ profiled. Right: the
$(m_5, \Delta)$ plane, with $c\tau$ and $d_{\mu5}$ profiled, where the top
edge is a massless $N_4$. Navy shading is the 7-bin energy spectrum at 68%
(solid outline) and 95% CL (dashed outline). The dark red line is the 68% CL
outline of the angle spectrum, which contains the whole right panel. Crosses
mark the best fits. No external limit is drawn. The energy region is open
toward large $d_{\mu5}$ because the rate depends on $d_{\mu5}^2/c\tau$ at long
lifetime, and it reaches the upper edge of the mass grid at 1 GeV.*

**The splitting improves the 7-bin energy fit by $\Delta\chi^2 = 2.8$.** The
best point is $m_5 = 1$ GeV, $\Delta = 0.1$, $c\tau = 2.2$ m, and
$d_{\mu5} = 1.7\times10^{-5}$ GeV$^{-1}$, with $\chi^2 = 6.0$ against 13.8
without a signal and 8.8 for the single HNL. The improvement of 7.8 comes with
four parameters ($p = 0.10$), against 5.0 with two for the single HNL
($p = 0.08$), so the data do not require the splitting. The best point sits at
the upper edge of our mass grid.

**The fit selects the photon energy, and neither $m_5$ nor $\Delta$ alone.**
The improvement is 6.6 to 7.8 along a ridge from $\Delta = 0.75$ at 250 MeV to
0.3 at 470 to 600 MeV, 0.2 at 800 MeV, and 0.1 at 1 GeV. On the ridge
$f m_5 = 2E^*_\gamma$ lies between 170 and 250 MeV. Below 200 MeV the fit
prefers $\Delta \geq 1$, where it differs little from a massless $N_4$.

**One point fits both spectra.** At $m_5 = 800$ MeV, $\Delta = 0.2$,
$c\tau = 10$ m, and $d_{\mu5} = 6.3\times10^{-6}$ GeV$^{-1}$ the energy
$\chi^2$ is 7.5 (from 13.8) and the angle $\chi^2$ is 7.5 (from 10.9), with 66
selected events. No single-HNL point does this: its energy best fit leaves the
angle at 10.3, and its angle best fit raises the energy $\chi^2$ to 21.2. We
locate the common point by the smallest sum of the two $\chi^2$. The sum is
not a test statistic, since the spectra share events.

![Spectra in the two-state model](figures/spectra_two_state.png)

*As the spectra figure of Section 7, with the two single-HNL best fits (orange
and dark red), the two-state best fit of the 7-bin energy spectrum (navy), and
the two-state common point (teal, dash-dotted).*

**The 12-bin gain is not evidence for a splitting.** The 12-bin improvement
reaches 12.0 at the same best cell, but it is 8 to 10 over most of the plane.
Soft photons that fill only the 150 to 250 MeV bin are enough, at any $m_5$.
The 7-bin spectrum covers 0 to 150 MeV and rejects those solutions: for
$\Delta \leq 0.05$ its improvement is at most 1.0 below 1 GeV. The 12-bin
result also rests on the efficiency below 150 MeV, which we extrapolate.

**The lifetime and $d_{\mu5}$ are degenerate.** For $c\tau$ much longer than
the detector, the rate depends on $d_{\mu5}^2/c\tau$ only, so the fit does not
fix $d_{\mu5}$. The points quoted above take the smallest coupling within one
unit of $\chi^2$ of the minimum. They need $d_{45} \ll d_{\mu5}$:
$d_{45} = 1.3\times10^{-7}$ GeV$^{-1}$ at the common point and
$4.7\times10^{-7}$ GeV$^{-1}$ at the energy best fit.

### Limitations

i) The external constraints (CHARM-II, Borexino, SN 1987A, Super-K, NOMAD,
MINERvA) are derived for the single-HNL portal and have not been recast for
this model. The preferred $d_{\mu5}$ of $6\times10^{-6}$ to
$2\times10^{-5}$ GeV$^{-1}$ is large, and we expect such a recast to be the
decisive test. ii) The preferences are local, and the best cell is at the edge
of the mass grid. iii) The grid in $\Delta$ is coarse. iv) The old notebook
`three_plus_two.ipynb` predates this method and has not been updated.

---

## 10. Assumptions

* **Point source.** Neutrinos originate at the target, although the decay
  region is 50 m long.
* **Off-axis flux.** Pion two-body kinematics with $\sigma_\pi = 20$ mrad,
  fitted to the on-axis table. Kaon parents are treated as pions.
* **Flux normalization.** The BNB table is rescaled from 541 m to the
  MicroBooNE baseline by $1/r^2$.
* **Geometry and densities.** Those of the SIREN SBN model.
* **Fiducial volume.** The active volume of the SIREN model, 86.7 t, reduced
  by 3 cm on each face.
* **Photon conversion.** Our approximation to the conversion length in argon,
  applied to all materials per unit mass.
* **Detector response.** Published $1\gamma0p$ efficiency, extrapolated
  outside 150 to 1250 MeV with the energy dependence of the inclusive map. A
  15% Gaussian energy smearing and no angular smearing. We assume this
  efficiency applies to HNL photons, although the published efficiency ranges
  from 4% to 21% between event categories.
* **Two spectra, no combination.** The energy and angle fits use the same
  events and are never added.
* **Dirt class.** All material that is neither the absorber nor the argon.
* **No timing cut**, as in the published selection.
* **Statistics.** The effective number of selected events at the limit is
  above 1200 up to 300 MeV, and falls to 534 at 470 MeV, 260 at 600 MeV, and
  93 at 1 GeV, so the 1 GeV limit carries the largest Monte Carlo uncertainty.

---

## 11. Reproducing

```bash
pip install -e . && pip install siren DarkNews

python scripts/validate_against_paper.py     # HEPData handling
python scripts/check_decay_width.py          # width against DarkNews
python scripts/run_scan.py                   # simulate the mass grid
python scripts/check_decay_kinematics.py --events
python scripts/validate_reweight.py          # coupling reweighting
python scripts/validate_reweight_high_mass.py  # the same near the limit at 470 MeV and 1 GeV
python scripts/validate_delta_radiative.py   # selection chain on NC Delta photons
python scripts/compute_limits.py             # energy, angle, and inclusive fits
python scripts/plot_regions.py --panels coarse angle --name final_regions_energy7_angle
python scripts/plot_spectra.py               # spectra with best fits and benchmarks
python scripts/plot_spectra.py --energy fine
python scripts/plot_regions.py --panels fine angle
python scripts/proton_bin_limit.py           # counting limit from the one-proton bin
python scripts/plot_regions.py --panels coarse angle --summary --name final_regions_summary
python scripts/plot_limits.py                # the 12-bin exclusion plane
python scripts/plot_limits.py --by-region --name final_exclusion_by_region

python scripts/validate_two_state.py        # two-state shortcut against a direct run
python scripts/scan_two_state.py --jobs 12   # the model with two heavy states
python scripts/plot_two_state.py             # improvement map in (m5, Delta)
python scripts/plot_two_state_regions.py     # preferred regions, two projections
python scripts/plot_spectra.py --two-state   # spectra at the two-state points
```

Notebooks: [`bnb_dipole_microboone.ipynb`](notebooks/bnb_dipole_microboone.ipynb)
walks through the single-HNL analysis, and
[`three_plus_two.ipynb`](notebooks/three_plus_two.ipynb) holds an earlier study
of the model with two heavy states and predates Section 9.

The event files under `data/sim/v3/` are not committed. The HEPData tables,
the digitized constraints, the beamline profile, and the computed limits are.
