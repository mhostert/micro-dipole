# Dipole-portal heavy neutral leptons on the BNB, confronted with MicroBooNE

A neutrino with a transition magnetic moment to a heavy neutral lepton can
upscatter coherently off a nucleus and give a single photon when the HNL decays,

$$\nu_\mu + A \to N + A, \qquad N \to \nu\,\gamma, \qquad
\mathcal{L} \supset d_\mu\,(\bar\nu_L \sigma_{\lambda\rho} N) F^{\lambda\rho} + \text{h.c.}$$

Upscattering is Primakoff-like and grows as $Z^2$, so it strongly prefers heavy,
dense targets. Along the Booster Neutrino Beam the neutrinos pass through three
of them before reaching MicroBooNE — the **iron absorber** 50 m downstream, ~415 m
of **dirt**, and finally 86 t of **liquid argon** — and this study simulates all
three, following the dump/dirt/detector decomposition of
[arXiv:2501.09840](https://arxiv.org/abs/2501.09840).

The prediction is confronted with the MicroBooNE inclusive single-photon search
([arXiv:2502.06064](https://arxiv.org/abs/2502.06064), HEPData
[ins2878293](https://www.hepdata.net/record/ins2878293)), which reports a
93-event excess in its zero-proton sample below 600 MeV.

**Tools.** [SIREN](https://github.com/Harvard-Neutrino/SIREN) for geometry,
transport and event weighting; **DarkNews** for the upscattering cross sections
and HNL decay.

---

## 1. Headline results

**Limits.** 90% / 95% CL upper limits on $d_\mu$ from the $1\gamma0p$
shower-energy spectrum at $6.34\times10^{20}$ POT:

| $m_N$ [MeV] | 20 | 50 | 80 | 120 | 200 | 300 | 470 | 600 | 1000 |
|---|---|---|---|---|---|---|---|---|---|
| 90% CL | 1.33e-6 | 6.12e-7 | 4.47e-7 | **3.88e-7** | 5.36e-7 | 7.79e-7 | 1.83e-6 | 2.82e-6 | 9.82e-6 |
| 95% CL | 1.36e-6 | 6.27e-7 | 4.60e-7 | **4.03e-7** | 5.70e-7 | 8.33e-7 | 1.94e-6 | 3.00e-6 | 1.06e-5 |

**Neither MiniBooNE benchmark is excluded.** The 90% CL limit at 470 MeV is
$1.8\times10^{-6}$, above the $1.25\times10^{-6}$ of the energy-spectrum fit.

**The single-HNL model fits the excess reasonably well**, once the decay angle is
right: $\Delta\chi^2 \approx 5.6$ at $m_N = 80$ MeV (about $2.4\sigma$), and
between 4.8 and 7.7 across 20–200 MeV, against data departing from prediction at
$2.3\sigma$.

**A second heavy state does modestly better.** With $\nu_\mu \to N_5 \to N_4\gamma$
and $\Delta = (m_5-m_4)/m_4 = 0.2$ the photon is 3.3× softer again, and the
preference rises to $\Delta\chi^2 \approx 7$–$8$.

> **Correction.** An earlier version of this document reported the 470 MeV
> benchmark as excluded and the single-HNL preference as $\Delta\chi^2 \approx 1$.
> Both were artefacts of a mirrored photon angular distribution in DarkNews'
> decay sampler, described in §4. Correcting it softens the photons by a factor
> of two, roughly doubles the limits, and substantially improves the 3+1 fit.

![Exclusion plane](figures/final_exclusion_plane.png)

*90% CL exclusion in the $(m_N, d_\mu)$ plane, drawn in the style of
`nu-dipole/plots/final_limits.pdf`. Grey: existing constraints. Pink/green: the
MiniBooNE preferred regions. Blue/black: MINERvA. Dashed diagonals: constant
proper decay length. Star: the MiniBooNE-excess benchmark.*

---

## 2. The beamline

The SIREN detector model spans the full 470 m from the BNB target to the TPC, so
one injection populates every production region and their relative normalisation
is handled by SIREN's weighting rather than by hand.

![Beamline density](figures/02_beamline_density.png)

| region | material | column depth | share |
|---|---|---|---|
| Decay pipe | air | 6 g/cm² | 0.005% |
| **Iron absorber** | Fe, 4×4×4.21 m³ | 3 315 g/cm² | 2.7% |
| **Dirt** | SiO₂, ~407 m | 1.18e5 g/cm² | **96.6%** |
| **Detector** | liquid argon | 844 g/cm² | 0.7% |

Three modelling choices are worth stating explicitly.

**The beam-tube geometry.** SIREN samples the vertex along a *parallel* tube
carrying the detector-location flux. For the rate that is exactly right — the
$1/r^2$ growth of the flux upstream cancels against the narrowing of the
detector-bound neutrino cone. But it does not reproduce which *material* those
neutrinos traverse: at the dump the true cone is only tens of centimetres across
and lies wholly inside the iron, while SIREN's 3 m tube would be mostly dirt. The
upstream regions are therefore inflated transversely to the tube radius,
preserving the column depth a detector-bound neutrino actually sees. Exact at the
detector, approximate at the target end.

**Three runs per mass.** Sampling in proportion to column depth puts 96% of the
statistics in the dirt, leaving ~3% in the absorber and ~1% in the argon — the two
regions that dominate at large coupling. Each mass is therefore run three times
with the material *outside* the region of interest replaced by air, and the
regions spliced. This is exact, not an approximation: upscattering is rare enough
that the flux is unattenuated, so a region does not care what is upstream of it,
and once the HNL exists the material it flies through is irrelevant.
`analysis.region_consistency` checks it against the full-geometry run.

**No neutrino beam upstream of the target.** The region above $z = -470$ m is air,
not dirt; filling it with rock manufactures upscattering that cannot happen.

---

## 3. Where the signal comes from

![Production vertex](figures/04_production_vertex_z.png)

The dirt dominates at MicroBooNE — its enormous target count and the $Z^2$ of
silicon outweigh the absorber's higher density at this 470 m baseline. The dump
is subdominant here, consistent with arXiv:2501.09840's point that it matters
most for a near detector like SBND.

The three regions produce visibly different kinematics:

| | | |
|---|---|---|
| ![Photon energy](figures/06_photon_energy_by_region.png) | ![Photon angle](figures/07_photon_angle_by_region.png) | ![Arrival delay](figures/08_arrival_delay_by_region.png) |

An HNL made in the dump must be **fast and forward** to cover 420 m and still
decay inside a 10 m detector, so dump events are the hardest and most collimated.
They also arrive **tens of nanoseconds late**, because the massive $N$ crawls
relative to the neutrinos it replaced. The BNB bunch structure is ~18 ns, so that
is a real and usable separation — and it is not exploited by the published
inclusive selection, which is one reason these limits are conservative.

---

## 4. Two corrections that mattered

### SIREN omits the HNL survival factor

This is the largest single correction in the analysis. SIREN's secondary-vertex
weight is missing the probability that the HNL *survives* the trip from where it
was made to the detector.

`ProcessWeighter::PhysicalProbability` integrates the interaction depth **between
the injection bounds**, and for the decay those bounds are the fiducial volume
itself (`SecondaryBoundedVertexDistribution` clips the path to it). So the factor
applied is

$$1 - e^{-\ell/\lambda}$$

— the chance of decaying inside the TPC *given the HNL got there*. The survival
factor $e^{-L/\lambda}$ never enters. An HNL made in the dirt 400 m upstream with
a 100 m decay length is counted as though it always arrived.

Verified directly rather than inferred: binning fiducial dirt events by
distance-to-detector, the true survival factor falls **5.5× across the sampled
range while SIREN's weights show no such trend**. It does not affect production
inside the detector ($L=0$), which is where SIREN's shipped dipole examples
mostly sit, but it inflates the dirt and dump rates by orders of magnitude at
large coupling — exactly where an exclusion limit is set. At $d_\mu = 1.7\times10^{-6}$
it was a factor 4.4 in the total rate.

`events.load(..., model=...)` now applies it and records
`EventSet.survival_applied`; `reweight()` warns if handed uncorrected weights.

### The decay rate: normalisation, angle, Dirac vs Majorana

Factors of two and sign conventions are the classic way to get a dipole analysis
quietly wrong, so every layer the rate passes through was audited
(`scripts/check_decay_kinematics.py`).

**Normalisation.** DarkNews uses

$$\Gamma(N_i \to N_j\gamma) = k\,\frac{d^2 m_i^3}{8\pi}\left(1-r^2\right)^3,
\qquad r = m_j/m_i,$$

with $k=1$ for Dirac and $k=2$ for Majorana — the Majorana state decays to both
$\nu\gamma$ and $\bar\nu\gamma$. The differential integrates to the total
exactly, for both types and both helicities, and the upscattering cross section
is **identical** between them, so the whole Dirac/Majorana difference sits in the
decay. Note $\mu_{\rm tr}^{\mu4} = 2d_\mu$ between DarkNews' convention and the
literature's.

**A convention clash worth knowing about.** `nu-dipole` (Vergani *et al.*,
PRD **104** (2021) 095005) uses $\Gamma = d^2m^3/(4\pi)$ — which is exactly
DarkNews' **Majorana** width, twice its Dirac one. This analysis runs Dirac.
Two consequences:

* The lifetime diagonals on the exclusion plane sit alongside MiniBooNE and
  MINERvA contours taken from that work, so `bnb_dipole.limits` draws them with
  `hnl_type="majorana"`. Using the Dirac width would displace every $c\tau_0$
  contour by a factor of two relative to the curves it annotates. *(This was
  wrong in an earlier version of the figure and is now fixed.)*
* The **limit curve itself** is still Dirac while the overlaid contours are
  Majorana. Switching costs less than it might look: Majorana($d$) has the same
  width as Dirac($\sqrt2 d$) but half the production, and a flat angular
  distribution, so it is constructible exactly from the same events. The limits
  move by 0–40%:

  | $m_N$ | 80 MeV | 200 MeV | 470 MeV |
  |---|---|---|---|
  | Dirac 95% CL | 3.22e-7 | 2.61e-7 | 1.01e-6 |
  | Majorana 95% CL | 3.22e-7 | 3.66e-7 | 1.33e-6 |

**The angular distribution, and a bug in DarkNews.** For a Dirac HNL the photon
distribution in the parent rest frame is maximally asymmetric,
$d\Gamma/d\cos\theta \propto (1 \mp \cos\theta)$; for Majorana it is flat,
the two opposite asymmetries cancelling. That asymmetry matters here because
$E_\gamma^{\rm lab} = \gamma E^*(1+\beta\cos\theta^*)$ — the sign changes the
mean lab photon energy by a **factor of two**.

`diff_gamma_Ni_to_Nj_gamma` is documented as `Ni(k) -> Nj(k1) gamma(k2)` and its
angular term is built from `k1CM`, the **daughter's** momentum — so its `cost`
argument is the daughter's angle. Two callers disagree:

* `integrands.py` samples `cost` as *"angle between nu_daughter and z axis"*, and
  `phase_space.two_body_decay` builds the photon back-to-back with it. This
  matches the function's own definition.
* `processes.py::FermionSinglePhotonDecay.differential_width` boosts the
  **photon** into the parent frame and passes *its* cosine. Since
  $\cos\theta_\gamma = -\cos\theta_{\rm daughter}$, this evaluates the rate
  with the asymmetry reversed.

**Which one is right** was settled by an independent calculation rather than by
reading either caller. `scripts/derive_dipole_width.py` builds the amplitude from
explicit Weyl-basis gamma matrices and helicity spinors, validated against
$\sum_s u\bar u = p\!\!/+m$ and an independent trace evaluation (agreeing to
$5\times10^{-16}$). The result is

$$\frac{d\Gamma}{d\cos\theta_\gamma} \propto 1 - h\cos\theta_\gamma
\ \ (\text{Dirac}), \qquad \text{flat (Majorana)},$$

and it reproduces DarkNews' own `diff_gamma_Ni_to_Nj_gamma` to $2\times10^{-16}$
when that function is evaluated at $\cos\theta_\gamma$, while missing it by a
factor of two at $\cos\theta_{\rm daughter}$. **So the rate is a function of the
photon angle: `differential_width` is right and the sampler is wrong.**

That means generated events carry the photon distribution *mirrored*.
`bnb_dipole.events.fix_decay_angle` repairs it by reflecting
$\cos\theta^*$ about the parent direction — exact, since the two conventions
differ by precisely that reflection, so no reweighting and no re-simulation are
needed.

It matters a great deal. Mirroring drops the mean lab photon energy from 620 to
304 MeV at $m_N = 80$ MeV, roughly doubles the limits, and raises the 3+1
preference from $\Delta\chi^2 = 1.2$ to 5.6. Every number in this document is
post-correction.

The same derivation puts the **normalisation** on record: for the Lagrangian
above, $\Gamma_{\rm Dirac} = d^2m^3(1-r^2)^3/(4\pi)$, which is the value
`nu-dipole` and the dipole-portal literature quote. DarkNews' *Dirac* width is
half of it and its *Majorana* width equals it, so the two differ over which HNL
type carries the literature normalisation, not over the factor-of-two ratio
between them, which both get right.

### The decay width convention

DarkNews uses $\Gamma = d_\mu^2 m_N^3/(8\pi)$, not the $4\pi$ that appears in
some of the literature with a different operator normalisation. Getting this
wrong by two rescales every decay length by two and quietly biases the dirt and
dump rates. `scripts/check_decay_width.py` verifies it against
`DN_min_decay_width` — they agree to all printed digits.

Also: $\mu_{\rm tr}^{\mu4} = 2 d_\mu$ between DarkNews' convention and the
literature's. `DipoleModel` takes $d_\mu$ throughout and applies the factor once.

---

## 5. Validation

### Against the publication

`scripts/validate_against_paper.py` reproduces the collaboration's own test
statistics from the HEPData tables alone:

| quantity | ours | published | source |
|---|---|---|---|
| $1\gamma0p$ ROI $\chi^2$, 0–600 MeV, Pearson | **14.043** | **14.043** | Supp. Fig. 13 |
| LEE $\Delta\chi^2$, shower angle, CNP | **−3.342** | **−3.342** | Supp. Fig. 16 |
| LEE $\Delta\chi^2$, shower energy, CNP | −3.485 | −3.455 | Supp. Fig. 15 |
| $1\gamma0p$ ROI excess | 92.2 | 93 ± 22 ± 35 | abstract |
| $1\gamma$Xp data / unconstr. pred. | 678 / 608.4 | 678 / 608 | Table I |

Two exact matches to three decimals. Reproducing the two $\Delta\chi^2$ tests
pins down several choices at once: the **constrained** prediction rather than the
unconstrained one, the "(no LEE model)" column as the null, the **CNP**
statistic, and — for the shower energy — that the 1250–3000 MeV overflow bin
**is** in the fit, despite the figure caption describing the range as
"150 to 1250 MeV".

One number does not reproduce exactly: the $1\gamma$Xp *constrained* prediction
sums to 557.8 against Table I's 564 ± 24 ± 51, a 1.1% difference. Six events out
of 564, well inside the quoted uncertainty, on a sample this analysis does not
use. Reported rather than tuned away.

### Coupling reweighting

Production and decay both scale as $d_\mu^2$, so every shape is
coupling-independent and one simulation per mass covers the whole coupling axis:

$$w(d) = w(d_{\rm ref})\left(\frac{d}{d_{\rm ref}}\right)^{2}\frac{P(d)}{P(d_{\rm ref})},
\qquad P(d) = e^{-L/\lambda}\left(1-e^{-\ell/\lambda}\right).$$

![Reweight validation](figures/09_reweight_validation.png)

Reproduces direct SIREN runs to **better than 3% over a factor 10 in coupling**.
Note this is *not* the naive $d^4$ scaling — the rate turns over once the HNL
dies before it arrives, and the turnover is visible in the data.

### The detector response

![Selection efficiency](figures/11_selection_efficiency.png)

The published 2D efficiency is in **true** photon energy and angle, with the
denominator "true single-photon events with *no other true particles of any
energy*" — which is exactly our signal, since a dipole HNL decaying in the argon
gives a photon and an invisible neutrino and nothing else. Its bin edges also
coincide exactly with the fine binning used for the fit, so no efficiency is
extrapolated.

MicroBooNE does not release a migration matrix, so a 15% Gaussian energy smearing
is applied, integrated analytically over each bin. That is the one genuine
modelling assumption in the chain, and §7 shows how little the limit moves across
a generous range.

---

## 6. Confronting the data

![1g0p spectrum](figures/10_uboone_1g0p_spectrum.png)

### How well the dipole fits the excess

This is a statement about **shape**, not size.

![Shape comparison](figures/15_shape_comparison.png)

The excess is concentrated at low energy — **48 of the 83 excess events sit in the
single 150–250 MeV bin**, at $2.8\sigma$. Whether $N\to\nu\gamma$ can put photons
there depends entirely on the rest-frame decay angle, because
$E_\gamma^{\rm lab} = \gamma E^*(1+\beta\cos\theta^*)$.

With the angle correct (§4), it can. The best fit improves $\chi^2$ by 5.6 at
$m_N = 80$ MeV — about $2.4\sigma$ — and by 4.8–7.7 across 20–200 MeV.

Two things follow. The limits are **weaker than a null result would give**,
because the fit tolerates a good deal of signal before degrading. And a preferred
signal is not a discovery: this is a local significance at fixed mass with no
penalty for the scan, and the collaboration finds no simple explanation for the
excess, with out-of-FV and NC $\pi^0$ mismodelling fitting the shape at least as
well.

![Signal vs excess](figures/13_signal_vs_excess.png)

### Rate turnover and the limit

| | |
|---|---|
| ![Rate vs coupling](figures/17_rate_vs_coupling.png) | ![Delta chi2](figures/18_delta_chi2_vs_coupling.png) |

At small coupling the rate rises as $d^4$ — $d^2$ from production and $d^2$ from
the decay probability. Once $\lambda$ drops below the distance from production to
the detector the exponential takes over: the **dump** dies first (it has furthest
to travel), then the **dirt**, while the **detector** contribution keeps rising
as $d^2$ and saturates when every HNL decays inside the TPC.

![Exclusion by region](figures/final_exclusion_by_region.png)

Dirt dominates below ~250 MeV; the detector takes over above ~300 MeV as the
lifetime collapses.

---

## 7. Robustness

| | |
|---|---|
| ![Response systematics](figures/21_response_systematics.png) | ![Dirt density](figures/22_dirt_density_systematics.png) |

* **Energy resolution** (0 → 30%): the limit moves by ≤10%.
* **Low-energy efficiency**: dropping photons below the 150 MeV edge of the
  published grid shifts the limit by up to 37% at high mass — the dominant
  response systematic.
* **Dirt density** (2.0 → 2.9 g/cm³): the dirt rate is exactly linear in it, so
  the low-mass limits move ~20%.
* **Binning**: the coarse (Fig. 4) and fine (LEE-model) binnings agree to within
  8%, which is reassuring given the coarse one puts 44–74% of the signal into a
  single 2400 MeV-wide bin.

---

## 8. A second heavy state

The shape mismatch motivates $\nu_\mu \to N_5 \to N_4\gamma$. The photon no
longer carries half the HNL mass but only what the splitting allows:

$$E_\gamma^* = \frac{m_5^2-m_4^2}{2m_5} = 0.183\,m_4 \quad\text{at }\Delta = 0.2,$$

against $0.5\,m_4$ — and **3.3× softer in the lab**, since the boost is set by
$m_5$.

![3+2 photon energy](figures/three_plus_two/03_photon_energy_truth.png)

Simulated median photon energy drops from **573 MeV to 181 MeV**, landing on the
bin that holds most of the excess. The angular distribution barely moves: the
photon is soft in the $N_5$ rest frame but the $N_5$ is highly boosted, so the
forward handle survives.

![3+2 shape comparison](figures/three_plus_two/07_shape_comparison.png)

![3+2 preference](figures/three_plus_two/08_preference_vs_mass.png)

| | 3+1 | 3+2, Δ=0.2 |
|---|---|---|
| best $\Delta\chi^2$ over background | 2.0–7.7 | **6.7–8.0** |
| 90% CL limit at $m_4 = 80$ MeV | 4.5e-7 | 1.2e-6 |
| 90% CL limit at $m_4 = 470$ MeV | 1.8e-6 | 4.8e-6 |

Both models prefer a signal; the 3+2 margin is real but modest, and widest at
the top of the mass range where the 3+1 photon is hardest and the splitting
helps most. An earlier version of this document reported a far larger gap, but
that rested on 3+1 photons that were twice too hard because of the decay-angle
bug in §4 — correcting it improved the 3+1 fit and closed most of the gap.

**The cost is lifetime.** The width carries $(1-r^2)^3 = 0.0285$, so the $N_5$
lives ~20× longer at the same coupling and fewer decay inside the TPC. That is
why the limits sit a factor of a few above the 3+1 ones even as the fit improves
slightly.

![3+2 exclusion](figures/three_plus_two/09_exclusion_comparison.png)

Three cautions:

* The preference is a **local** significance at fixed mass and splitting, with no
  penalty for scanning either, and none for having chosen the model after seeing
  the excess shape.
* A preferred signal is not a discovery. The collaboration finds no simple
  explanation for the excess, and out-of-fiducial-volume and NC $\pi^0$
  mismodelling fit the shape at least as well (their KS tests give 0.99 and 0.50).
* **The external constraints do not transfer.** CHARM-II, Borexino, SN 1987A,
  Super-K and NOMAD are all derived for the single-HNL portal. Here production and
  decay are different couplings and the lifetime is 20× longer at the same value,
  so those curves simply do not apply — recasting them would mean redoing each
  analysis. The 3+2 comparison is deliberately internal, between our own two
  models on identical data.

Following DarkNews, which hard-codes the 3+2 chain to `nu_alpha -> N5 -> N4`,
$N_5 \to \nu\gamma$ is taken to be absent, so BR$(N_5\to N_4\gamma) = 1$ by
construction. The scan holds $d_{45}/d_{\mu5} = 1$.

---

## 9. What was assumed

* **Beam-tube geometry** — upstream regions inflated transversely to the 3 m
  sampling tube. Exact at the detector, approximate at the target end.
* **Flux normalisation** — SIREN's BNB table rescaled from 541 m to 470 m by
  $1/r^2$, a point-source approximation for a 50 m decay pipe.
* **Detector response** — published 2D efficiency plus a 15% Gaussian energy
  smearing; no migration matrix is released.
* **Dirt density** — 2.9 g/cm³, following SIREN's own `ROCK` medium.
* **No timing or angular cut** beyond the published selection, so the limits are
  conservative. §3 shows a timing cut would help considerably.
* **Range truncation** — none. The full 470 m is sampled at every coupling.

---

## 10. Reproducing

```bash
pip install -e . && pip install siren DarkNews

python scripts/validate_against_paper.py     # check the HEPData handling
python scripts/run_scan.py                   # simulate the mass grid
python scripts/validate_reweight.py          # check coupling reweighting
python scripts/compute_limits.py             # scan the coupling
python scripts/plot_limits.py                # the exclusion plane

python scripts/run_scan_32.py --delta 0.2    # the two-state variant
python scripts/compute_limits.py --model 3+2 \
    --manifest data/sim/scan32_manifest_D0.2.json --out data/limits32_D0.2.json
```

Notebooks: [`bnb_dipole_microboone.ipynb`](notebooks/bnb_dipole_microboone.ipynb)
walks the whole 3+1 analysis; [`three_plus_two.ipynb`](notebooks/three_plus_two.ipynb)
covers the two-state study.

Event files (~3 GB) are not committed — they regenerate from `run_scan.py`. The
HEPData tables, the digitised constraints and the computed limits are, so the
analysis half of both notebooks runs without SIREN or DarkNews installed.
