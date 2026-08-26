# bnb-dipole

Dipole-portal heavy neutral leptons on the Fermilab Booster Neutrino Beam,
confronted with the MicroBooNE inclusive single-photon search.

A neutrino with a transition magnetic moment to an HNL upscatters coherently off
a nucleus and gives a single photon when the HNL decays,

```
nu_mu + A  ->  N + A,        N -> nu gamma,
L  =  d_mu (nubar_L sigma_{lr} N) F^{lr} + h.c.
```

Upscattering is Primakoff-like and grows as `Z^2`, so it strongly prefers heavy,
dense targets.  Along the BNB the neutrinos traverse three of them before
reaching MicroBooNE, and this package simulates all three:

| region | material | position |
|---|---|---|
| **Dump** | 4 x 4 x 4.21 m³ iron absorber | 50 m from the target |
| **Dirt** | ~415 m of SiO₂ | between absorber and detector hall |
| **Detector** | 86 t liquid argon | 470 m from the target |

The beamline layout and the dump/dirt/detector decomposition follow
Dutta, Goswami, Karthikeyan and Kelly, *Dirt/Detector/Dump: Complementary BSM
production at Short-Baseline Neutrino Facilities*, JHEP **05** (2025) 240,
[arXiv:2501.09840](https://arxiv.org/abs/2501.09840).

The prediction is compared against
MicroBooNE, *Inclusive Search for Anomalous Single-Photon Production in
MicroBooNE*, Phys. Rev. Lett. **136** (2026) 181806,
[arXiv:2502.06064](https://arxiv.org/abs/2502.06064),
HEPData [ins2878293](https://www.hepdata.net/record/ins2878293) —
which reports a 93-event excess in its zero-proton sample below 600 MeV.

[**SIREN**](https://github.com/Harvard-Neutrino/SIREN) handles the geometry,
transport and event weighting; **DarkNews** supplies the upscattering cross
sections and the HNL decay.

## Install

```bash
pip install -e .
pip install siren DarkNews      # for the simulation
```

The analysis half of the package (HEPData, response, statistics, plotting) has
no SIREN or DarkNews dependency, so the notebook runs from cached simulation
output on a machine without them.

## Quick start

```bash
python scripts/run_scan.py                 # simulate the HNL mass grid
python scripts/validate_reweight.py        # cross-check coupling reweighting
jupyter lab notebooks/bnb_dipole_microboone.ipynb
```

For the two-heavy-state variant:

```bash
python scripts/run_scan_32.py --delta 0.2
python scripts/compute_limits.py --model 3+2 \
    --manifest data/sim/scan32_manifest_D0.2.json --out data/limits32_D0.2.json
jupyter lab notebooks/three_plus_two.ipynb
```

`run_scan.py` parallelises by mass:

```bash
python scripts/run_scan.py --masses 0.02 0.05 0.08 --manifest data/sim/scan_part_a.json &
python scripts/run_scan.py --masses 0.12 0.20 0.30 --manifest data/sim/scan_part_b.json &
python scripts/run_scan.py --masses 0.40 0.47 0.60 --manifest data/sim/scan_part_c.json &
wait
python scripts/merge_manifests.py
```

Everything is cached under `data/sim/`, so re-running skips completed work.  The
full grid is ~2.3 GB of event files, which `.gitignore` keeps out of the
repository; the HEPData tables in `data/hepdata/` are small and are committed,
so the analysis half of the notebook runs without regenerating anything.

## Layout

| module | what it does |
|---|---|
| `constants.py` | beamline, detector and exposure numbers, each with its source |
| `geometry.py` | writes the SIREN detector and material models for the BNB |
| `model.py` | the dipole model, `d_mu` ↔ `mu_tr_mu4`, decay widths, benchmarks |
| `simulate.py` | drives SIREN; `run_regions` does the three runs per mass point |
| `events.py` | SIREN HDF5 → flat per-event arrays and derived observables |
| `reweight.py` | exact reweighting in the coupling from one simulation |
| `hepdata.py` | reads HEPData record ins2878293 |
| `response.py` | published 2D efficiency plus energy smearing |
| `stats.py` | covariance χ², profile-likelihood limits |
| `analysis.py` | ties it together: predictions and limits |
| `flux.py` | the tabulated BNB flux |
| `limits.py` | the (m_N, d_mu) plane: external constraints, lifetime contours |
| `plotting.py` | shared matplotlib style and plot helpers |
| `compat.py` | shims for two NumPy-2 bugs in the installed SIREN |

| script | what it does |
|---|---|
| `run_scan.py` | simulate the HNL mass grid (parallelisable by `--masses`) |
| `run_scan_32.py` | the same for the 3+2 model, `nu_mu -> N5 -> N4 gamma` |
| `compute_limits.py` | scan the coupling at each mass → `data/limits.json` |
| `plot_limits.py` | draw the exclusion plane |
| `validate_reweight.py` | cross-check reweighting against direct simulation |
| `validate_against_paper.py` | reproduce published MicroBooNE numbers from HEPData |
| `check_decay_width.py` | verify the decay width against DarkNews |
| `check_decay_kinematics.py` | audit the decay: normalisation, angle, Dirac/Majorana |
| `merge_manifests.py` | combine parallel `run_scan.py` manifests |

## Results

90% / 95% CL upper limits on `d_mu` [GeV⁻¹] from the 1γ0p shower-energy
spectrum at 6.34e20 POT, fine binning:

| m_N [MeV] | 20 | 50 | 80 | 120 | 200 | 300 | 470 | 600 | 1000 |
|---|---|---|---|---|---|---|---|---|---|
| 90% CL | 1.03e-6 | 4.48e-7 | 3.09e-7 | 2.48e-7 | **2.43e-7** | 4.07e-7 | 9.30e-7 | 1.63e-6 | 6.22e-6 |
| 95% CL | 1.06e-6 | 4.63e-7 | 3.22e-7 | 2.60e-7 | **2.61e-7** | 4.54e-7 | 1.01e-6 | 1.78e-6 | 6.77e-6 |

The MiniBooNE energy-spectrum benchmark (470 MeV, 1.25e-6) is **excluded**; the
angular-fit benchmark (80 MeV, 1.7e-7) is not.

**A 2σ excess, but only ~1σ preference for the dipole.**  The two are not in
tension — it is a shape mismatch.  48 of the 83 excess events sit in the single
150–250 MeV bin, and a dipole-portal HNL cannot put photons there: the photon
takes roughly half the HNL energy and the HNL inherits a BNB spectrum peaking
near 700 MeV, so the signal peaks well *above* the excess.  Turning the signal
on buys little at low energy and costs immediately at high energy, so the best
fit improves χ² by only ~1.  The corollary is that the exclusion is strong
*because* the fit is indifferent: the limit is set by the bins above 400 MeV
where data and prediction agree.  See `figures/15_shape_mismatch.pdf`.

## A second heavy state: 3+2

`notebooks/three_plus_two.ipynb` studies the variant where the neutrino
upscatters into a heavier `N5` that decays radiatively to a lighter `N4`:

```
nu_mu + A -> N5 + A,    N5 -> N4 gamma
```

This exists because the single-HNL model **cannot fit the shape** of the excess.
With a splitting `Delta = (m5 - m4)/m4`, the photon carries only what the
splitting allows,

```
E_gamma* = (m5^2 - m4^2) / (2 m5) = 0.183 m4    at Delta = 0.2
```

against `0.5 m4` in 3+1 — and 3.3x softer in the lab. Simulated median photon
energy drops from 573 MeV to 181 MeV, landing on the 150–250 MeV bin that holds
most of the excess.

| | 3+1 | 3+2, Δ=0.2 |
|---|---|---|
| median E_γ at m₄ = 80 MeV | 573 MeV | **181 MeV** |
| best Δχ² over background | 1.2–2.0 (≈1σ) | **5.8–7.3 (≈2.6σ)** |
| 95% CL limit at m₄ = 80 MeV | 3.2e-7 | 1.0e-6 |

The fit improves markedly because the shape now matches; the limit weakens by a
factor of a few because the width carries `(1-r^2)^3` and the `N5` lives ~20x
longer at the same coupling, so fewer decay inside the TPC.

Two cautions. The preference is a **local** significance at fixed mass and
splitting, with no penalty for scanning either, and a preferred signal is not a
discovery — the collaboration finds no simple explanation for the excess and
out-of-FV / NC π⁰ mismodelling fit the shape at least as well. And the external
constraints (CHARM-II, Borexino, SN 1987A, Super-K, NOMAD) are all derived for
the **single-HNL** portal and do not transfer: production and decay are
different couplings here. The comparison in that notebook is deliberately
internal, between our own two models on identical data.

Following DarkNews, which hard-codes the 3+2 chain to `nu_alpha -> N5 -> N4`,
`N5 -> nu gamma` is taken to be absent, so BR(N5 -> N4 gamma) = 1 by
construction. The scan holds `d_45/d_mu5 = 1`; `--coupling-ratio` changes it.

## Validation against the publication

`scripts/validate_against_paper.py` reproduces numbers from arXiv:2502.06064v2
and its Supplemental Material using only the HEPData tables:

| quantity | ours | published | source |
|---|---|---|---|
| 1γ0p ROI χ², 0–600 MeV, Pearson | 14.043 | 14.043 | Supp. Fig. 13 |
| LEE Δχ², shower energy, CNP | −3.485 | −3.455 | Supp. Fig. 15 |
| LEE Δχ², shower angle, CNP | −3.342 | −3.342 | Supp. Fig. 16 |
| 1γ0p ROI excess | 92.2 | 93 ± 22 ± 35 | abstract |
| 1γXp data / unconstrained pred. | 678 / 608.4 | 678 / 608 | Table I |

Reproducing the two Δχ² tests pins down several choices at once: the
**constrained** prediction rather than the unconstrained one, the
"(no LEE model)" column as the null, the **CNP** statistic, and — for the
shower energy — that the 1250–3000 MeV overflow bin **is** in the fit, despite
the figure caption describing the range as "150 to 1250 MeV".

One number does not reproduce exactly: the 1γXp *constrained* prediction sums
to 557.8 against Table I's 564 ± 24 ± 51, a 1.1% difference. That is six events
out of 564, well inside the quoted uncertainty, on a sample this analysis does
not use. It is reported rather than tuned away.

The collaboration's p-values come from pseudo-experiments rather than the
asymptotic χ² distribution, so those differ at the few-per-cent level by
construction.

## Binning

MicroBooNE releases the same 1γ0p data in two binnings and the choice matters.
The default here is the **fine** one published with the LEE model: 100 MeV bins
from 150 to 1250 MeV plus an overflow.  Its edges coincide exactly with the
published 2D efficiency grid, so nothing has to be extrapolated, and it leaves
only 6–24% of the signal in the overflow bin.  The **coarse** Fig. 4 binning
(0–600 MeV in 100 MeV bins, then a single 600–3000 MeV bin) puts 44–74% of the
signal into that one 2400 MeV-wide bin.  Limits agree between the two to within
8%.

## Four things worth knowing

**A correction to SIREN's weight.**  SIREN's secondary-vertex weight is missing
the probability that the HNL *survives* the trip from where it was made to the
detector.  `ProcessWeighter::PhysicalProbability` integrates the interaction
depth between the injection bounds, and for the decay those bounds are the
fiducial volume itself, so the factor applied is `1 - exp(-l/lambda)` — the
chance of decaying inside the TPC *given the HNL got there*. The survival factor
`exp(-L/lambda)` never enters, and an HNL made in the dirt 400 m upstream with a
100 m decay length is counted as though it always arrived.

This was checked directly rather than inferred: binning fiducial dirt events by
distance-to-detector, the true survival factor falls 5.5x across the sampled
range while SIREN's weights show no such trend.  It does not affect production
inside the detector (`L = 0`), which is the regime SIREN's shipped dipole
examples mostly sit in, but it inflates the dirt and dump rates by orders of
magnitude at large coupling — exactly where an exclusion limit is set.
`events.load(..., model=...)` applies `exp(-L/lambda)` and records it in
`EventSet.survival_applied`; `reweight()` warns if handed uncorrected weights.
Raw SIREN weights are kept in `EventSet.weight_siren` for comparison.

**Coupling reweighting.**  Production and decay both scale as `d_mu^2`, so every
shape is coupling-independent.  One simulation per mass therefore covers the
whole coupling axis:

```
w(d) = w(d_ref) (d/d_ref)^2 P(d)/P(d_ref),
P(d) = exp(-L/lambda) (1 - exp(-l/lambda)),   lambda ∝ 1/d^2
```

with `L` the distance from production to the fiducial volume and `l` the chord
through it.  This is *not* the naive `d^4` scaling — the rate turns over once the
HNL dies before it arrives.  `scripts/validate_reweight.py` checks it against
direct simulations and reproduces them to better than 3% over a factor 10 in
coupling.

**Three runs per mass.**  SIREN samples the vertex in proportion to column
depth, and the dirt carries ~96% of it — leaving ~3% in the absorber and ~1% in
the argon.  So each mass is run three times, with the material outside the
region of interest replaced by air, and the regions spliced.  This is exact:
upscattering is rare enough that the flux is unattenuated, so a region does not
care what is upstream of it, and once the HNL exists the material it flies
through is irrelevant.  `analysis.region_consistency` checks it.

**The beam-tube geometry.**  SIREN samples along a parallel tube carrying the
detector-location flux.  That gives the correct rate — the `1/r^2` growth of the
flux upstream cancels against the narrowing of the detector-bound neutrino cone
— but not the correct *material*, since at the dump the true cone is only tens
of centimetres across and lies wholly inside the iron.  The upstream regions are
therefore inflated transversely to the tube radius, preserving the column depth
a detector-bound neutrino actually sees.  Exact at the detector, approximate at
the target end.

## Conventions

The literature writes the operator with coefficient `d_mu`; DarkNews uses
`mu_tr_mu4` and builds its transition-moment matrix as `t_aj = mu_tr/2`, so

```
mu_tr_mu4 = 2 * d_mu
```

`DipoleModel` takes `d_mu` throughout and applies the factor once, when handing
parameters to DarkNews.  SIREN's own MiniBooNE example uses the same convention
(`mu_tr_mu4 = 2.50e-6` for `d_mu = 1.25e-6`).

The decay width is

```
Gamma(N -> nu gamma) = d_mu^2 m_N^3 / (8 pi)      (Dirac; x2 for Majorana)
```

with `k = 1` for Dirac and `k = 2` for Majorana — note the `8 pi`, not the
`4 pi` that appears in some of the literature. `nu-dipole` uses
`d^2 m^3 / (4 pi)`, which is exactly the DarkNews **Majorana** width. This
analysis runs Dirac; the lifetime contours on the exclusion plane are drawn with
the Majorana width to match the MiniBooNE/MINERvA curves they annotate.

For a Dirac HNL the photon is emitted with a maximally asymmetric
`dGamma/dcos ~ (1 -+ cos)`; for Majorana it is flat. That sign changes the mean
lab photon energy by a factor of two, so it is worth checking — and DarkNews'
`differential_width` disagrees with its own sampler about which particle's angle
`cost` refers to. Harmless here (the factor cancels in SIREN's weight ratio), but
`scripts/check_decay_kinematics.py` documents and verifies all of it.

## What is assumed

* MicroBooNE releases the selection efficiency in *true* photon energy and
  angle, but no migration matrix.  A 15% Gaussian energy smearing is applied;
  the notebook varies it from 0 to 30%.
* The efficiency grid stops at 150 MeV while the data spectrum starts at 0, so
  softer photons are extrapolated (or dropped, as a bracket).
* Dirt density 2.9 g/cm³, following SIREN's own `ROCK` medium.  The dirt rate is
  exactly linear in it.
* Flux rescaled from 541 m to 470 m by `1/r^2`, a point-source approximation for
  a 50 m decay pipe.
* No timing or angular cut is applied beyond the published selection, so the
  limits are conservative.

## License

MIT.
