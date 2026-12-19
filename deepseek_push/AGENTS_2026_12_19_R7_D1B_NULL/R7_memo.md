# R7 — D1b null test: is the −0.10 within-galaxy SB slope an artefact?

Lane `deepseek_push/AGENTS_2026_12_19_R7_D1B_NULL`, 2026-12-19.
Scripts `r7_common.py`, `r7_zoo.py`, `r7_null.py`, `r7_scan.py`, `r7_estimator.py`, `r7_family.py`,
`r7_boot.py`, `r7_structure.py`, `r7_scatter.py`, `r7_ml.py` (+ matching `.json`, `.out`).
Nothing outside this directory was written or modified; no git operation; no gate word moved;
information only; footings never pooled.

## Verdict

**Not expected under the null — D1b is not closed as a statistical artefact.**

With constant a0, the real SPARC arrays and the real per-point errors, the identical estimator,
cuts and weighting zoo produce a per-galaxy SB slope of

* **−0.0143 ± 0.0150** (eV noise, the record's a0-line law) — observed −0.1011 ± 0.0293 (bootstrap), **z −2.6**;
* **+0.0249 ± 0.0214** when the noise is raised to the level the data themselves imply (2× eV: it reproduces the
  observed 2700 surviving points and the observed 6.7 % of points with a0_eff < 0) — **z −3.5**;
* **+0.0514 ± 0.0284** when the noise is raised to match the observed SD of slopes (0.368) — **z −3.7**.

The null is on the **wrong side of zero** in every noise-matched configuration, and **none of the 500
simulations** reaches −0.10 (range −0.060 … +0.042 at eV noise). So the unweighted mean is not a
property of the estimator, the cuts, or the selection.

**But the second number is a null success, and it splits the case.** The pooled fixed-effect slope is
**−0.0086 ± 0.0055** in the same null against **−0.0089 ± 0.0141** observed (**z 0.03**). The pooled FE is
*entirely* explained by the estimator's algebra. **No single constant-a0 law reproduces both numbers, and
not for want of trying:** the a0-line explains the pooled FE and fails the unweighted mean; simple-μ
explains the unweighted mean (−0.1215) and fails the pooled FE catastrophically (−0.1937 vs −0.009);
and a one-parameter family of legitimate interpolations joining them moves the two statistics together,
so its best member is χ² 6.7 (2.6σ) and gets the unweighted mean right only where the pooled FE is 8σ
wrong (§4b). The two D1b statistics cannot both be null artefacts.

What survives is a real within-galaxy trend in a0_eff, **opposite in sign to a density response**
(a0_eff *falls* where the stars are dense), which is (i) numerically identical to R4's radial gradient
(`sSB = sR/sSBR`, corr 0.953), (ii) not robust to the stellar M/L (it runs −0.012 → −0.227 as Υ_d goes
0.3 → 0.9 and crosses zero at Υ_d ≈ 0.27), and (iii) carried by the low-mass, gas-rich, high-inclination
galaxies where the mass model is weakest. It is a real trend, not a density response, and not a
measurement of κ.

---

## 0. Reproduction of the background zoo (151 galaxies, 2700 points)

`r7_zoo.py` — all 14 targets reproduced, largest relative deviation 4.7e-3 (the pooled FE, quoted to two
significant figures):

| quantity | target | reproduced |
|---|---|---|
| n_gal / n_pts | 151 / 2700 | **151 / 2700** |
| unweighted mean | −0.1011 ± 0.0299 | **−0.101133 ± 0.029907** |
| median | −0.061 | **−0.061071** |
| pooled FE | −0.0082 | **−0.008238** |
| n-weighted | −0.0525 | **−0.052454** |
| IVW | +0.0383 | **+0.038289** |
| random effects (DL) | −0.0527 ± 0.0141, τ² 0.0229 | **−0.052721 ± 0.014119, τ² 0.022850** |
| Q(150) | 3424 | **3424.485** |
| SD of slopes | 0.368 | **0.36751** |
| median per-galaxy se | 0.067 | **0.066700** |
| fraction negative | 58.3 % | **58.28 %** (sign-test p 0.0504) |

Galaxy bootstrap (4000 resamples, `r7_boot.py`): unweighted **−0.1004 ± 0.0293**, pooled FE
**−0.0089 ± 0.0141**, median −0.0538 ± 0.0318 (bootstrap means; the point values are in the table).
Note the pooled FE's own error bar is 1.7× its value —
it is a poorly determined statistic, dominated by the largest spirals, which is why the null's match to
it (§2) is a weaker statement than it looks and its rejection of simple-μ (§4) is a strong one.

## 1. What the estimator does when a0 is constant (the algebra)

The record's inversion is exact for the law `gobs(gobs−gbar) = a0 gbar`, **not** for the a0-line.
Feed it a0-line truth and it returns, identically,

    a0_eff/a0 = y/(1+y),      y = gobs/gbar = sqrt(1 + a0/gbar)

i.e. **1.0 a0 in deep MOND → 0.5 a0 in the Newtonian limit**, a monotone compression of 0.30 dex with
`dlog10(a0_eff/a0)/dlog10 gbar = −0.104` at gbar = a0. Multiplied by the *measured* within-galaxy gain
`dlog10 gbar/dlog10 SB = +0.206 ± 0.259` that is **−0.021 per dex** — the whole geometric null.
(Feeding it simple-μ truth returns `1 + a0/gbar`, a 0.7-dex rise, hence a large negative slope; feeding
it its own law returns exactly a0 and zero slope.) The analytic prediction run on the real `gbar, SB`
arrays is −0.0221 ± 0.0019 (a0-line) and −0.1295 (simple-μ); the Monte-Carlo noiseless nulls are
−0.0213 and −0.1225 — the algebra is confirmed to 0.001.

**The geometry needs `dlog gbar/dlog SB ≈ 1` to make −0.10; the data give 0.21.** That alone caps the
artefact at −0.02 for the a0-line.

## 2. The two nulls (`r7_null.py`, 500 simulations each, real R/Vgas/Vdisk/Vbul/SB/eV, identical cuts)

Null columns are mean ± sd **over simulations** (the observed column is ± its own SE).

| | observed | **a0-line, eV noise** | **simple-μ, eV noise** | a0-line, noiseless |
|---|---|---|---|---|
| unweighted mean | −0.1011 | **−0.0143 ± 0.0150** (5–95: −0.040 … +0.009) | **−0.1215 ± 0.0078** | −0.0213 |
| median | −0.0611 | −0.0174 | −0.1749 | −0.0266 |
| pooled FE | −0.0082 | **−0.0086 ± 0.0055** | −0.1937 ± 0.0045 | −0.0341 |
| n-weighted | −0.0525 | −0.0048 | −0.1413 | −0.0267 |
| IVW | +0.0383 | −0.0225 | −0.1968 | −0.0306 |
| random effects | −0.0527 ± 0.0141 | −0.0166 ± 0.0055 | −0.1631 ± 0.0075 | −0.0231 |
| Q(150) | 3424 | **383 ± 125** (5–95: 293 … 508) | 1879 ± 490 | 13006 |
| SD of slopes | 0.368 | **0.182 ± 0.029** (5–95: 0.145 … 0.235) | 0.217 ± 0.013 | 0.0227 |
| fraction negative | 58.3 % | **58.7 ± 3.7 %** | 82.9 ± 1.7 % | **85.5 %** |
| n_gal / n_pts | 151 / 2700 | 152 / 2794 | 152 / 2847 | 152 / 2897 |

Three things follow.

* **Q, SD and the sign fraction are not discriminators here.** The observed slope SD is 0.368 against
  the null's 0.182, and Q is 3424 against 383 — the data carry roughly twice the quoted velocity noise
  (mass-model, non-circular, inclination, M/L), so Q measures *unmodelled scatter*, not a trend. And the
  58.3 % sign fraction is
  matched trivially: the **noiseless** a0-line null is already 85.5 % negative from pure algebra, and
  noise dilutes it to 58.7 % — the fraction carries no information.
* **The pooled FE is a genuine null success** (z 0.03). It is a real constraint, and it kills simple-μ.
* The unweighted mean is 2.6σ low at eV noise and further off once the noise is honest.

## 3. Raising the noise makes the null *less* negative, not more (`r7_scan.py`, `r7_scatter.py`)

Two independent calibrations of the missing noise agree that the data behave like **k ≈ 2× eV**:
the point-loss statistic (6.7 % of SB>0 points have a0_eff<0, vs 3.2 % at k 1 and 6.3 % at k 2) and the
surviving-point count (2700 vs 2794 at k 1 and 2696 at k 2).

| k = σ_V/eV | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 | 4.0 | observed |
|---|---|---|---|---|---|---|---|
| a0-line unweighted | −0.0151 | +0.0009 | **+0.0249** | **+0.0514** | +0.0711 | +0.1266 | −0.1011 |
| a0-line SD slopes | 0.185 | 0.240 | 0.292 | **0.349** | 0.379 | 0.453 | 0.368 |
| a0-line n_pts | 2794 | 2744 | **2696** | 2647 | 2601 | 2515 | 2700 |
| simple-μ unweighted | −0.1217 | −0.1196 | −0.1190 | −0.1159 | −0.1107 | −0.0978 | −0.1011 |
| simple-μ pooled FE | −0.1933 | −0.1854 | −0.1783 | −0.1701 | −0.1617 | −0.1440 | −0.0082 |

The a0-line null drifts **positive** with noise, and the reason is the estimator's own degeneracy at high
acceleration. In the Newtonian limit `y − 1 ≈ a0/(2 gbar)`, so the estimator is differencing two nearly
equal accelerations and its fractional error scales with `gbar/a0`. A single-point Monte Carlo
(s = σ_V/V = 0.10, 4e5 draws, R = 3 kpc) shows how violent that is:

| gbar/a0 | 0.05 | 0.1 | 1 | 5 | 20 | 100 |
|---|---|---|---|---|---|---|
| noiseless a0_eff/a0 | 0.821 | 0.768 | 0.586 | 0.523 | 0.506 | 0.501 |
| surviving **mean** after the a0_eff>0 cut | 0.883 | 0.832 | 0.739 | **1.486** | **4.697** | **21.98** |
| surviving **median** | 0.822 | 0.769 | 0.624 | 1.131 | 3.489 | 16.15 |
| fraction surviving | 1.000 | 1.000 | 0.944 | 0.671 | 0.547 | 0.508 |

The boost is monotone in gbar, i.e. it is a **high-SB** effect, and it grows with noise — exactly the
opposite of what is needed to explain a negative SB slope. It is not a modelling choice either: injecting
the extra scatter where the real scatter lives (multiplicatively in a0_eff, symmetric in log —
`r7_scatter.py`) leaves the mean **pinned** at −0.021 for σ = 0.10 … 0.40 while the SD grows
0.059 → 0.220. **No amount of scatter moves the mean**; only an asymmetric, high-gbar-directed selection
does, and it moves it the wrong way.

## 4. Does any single law reproduce both numbers? No. (`r7_estimator.py`)

3 estimators × 3 truths, noiseless / eV-noise, unweighted mean and pooled FE:

| estimator ↓ / truth → | a0-line | simple-μ | form-B |
|---|---|---|---|
| **form-B** (the record) | unw −0.021 / **−0.015**  FE −0.034 / **−0.009** | unw −0.122 / −0.122  FE −0.204 / −0.195 | 0 / 0  FE 0 / +0.013 |
| **a0-line** (exact for the framework's law) | 0 / +0.007  0 / +0.023 | −0.095 / −0.094  −0.160 / −0.151 | +0.020 / +0.021  +0.033 / +0.045 |
| **simple-μ** (exact for μ = x/(1+x)) | +0.040 / +0.045  +0.068 / +0.089 | 0 / +0.002  0 / +0.009 | +0.062 / +0.062  +0.105 / +0.115 |

The diagonals are zero to 0.007 — the machinery is verified. **Every off-diagonal cell fed a0-line truth
gives ≥ −0.021; every cell fed form-B truth gives ≥ 0. Only simple-μ truth manufactures a large negative
slope.** A negative within-galaxy SB slope is therefore a *law* discriminator, not an estimator artefact:
it requires the truth to be softer than the a0-line, or real structure.

Applied to the data (same cuts, all 151 galaxies):

| estimator on the real data | unweighted mean | pooled FE | median | % neg |
|---|---|---|---|---|
| form-B (as published) | **−0.1011 ± 0.0299** | −0.0082 | −0.0611 | 58.3 |
| a0-line (exact for the framework's law) | **−0.0714 ± 0.0277** (2.6σ) | +0.0234 | −0.0329 | 53.6 |
| simple-μ (exact for μ = x/(1+x)) | −0.0101 ± 0.0208 (0.5σ) | +0.0991 | +0.0358 | 41.1 |

So the estimator's algebraic mismatch accounts for about **0.03 of the 0.10**; with the framework's own
inversion the data still give −0.071 ± 0.028. And the law that makes the data consistent with zero on
this statistic (simple-μ) is the one the pooled FE excludes by 13σ. There is no self-consistent
constant-a0 reading of the pair.

### 4b. No member of the a0-line ↔ simple-μ family fits both (`r7_family.py`)

Interpolating the interpolation function itself — `μ_λ(x) = (1−λ)√(x/(1+x)) + λ x/(1+x)`, which is
exactly the a0-line at λ 0 and exactly simple-μ at λ 1 and a legitimate μ throughout — with 120
simulations per λ:

| λ | 0.0 | 0.2 | 0.4 | 0.6 | 0.8 | 1.0 | observed |
|---|---|---|---|---|---|---|---|
| unweighted mean | −0.0155 | −0.0265 | −0.0411 | −0.0610 | −0.0863 | −0.1215 | **−0.1011** |
| pooled FE | −0.0092 | −0.0273 | −0.0505 | −0.0823 | −0.1266 | −0.1939 | **−0.0082** |
| fraction negative | 59.1 % | 65.4 | 71.8 | 77.7 | 81.2 | 83.0 | 58.3 % |

The two statistics move **together** along the family, and the χ² against the observed pair
(−0.1011 ± 0.0293, −0.0089 ± 0.0141) is

| λ | 0.0 | 0.2 | 0.4 | 0.6 | 0.8 | 1.0 |
|---|---|---|---|---|---|---|
| z(unweighted) | +2.58 | +2.28 | +1.85 | +1.26 | +0.46 | −0.70 |
| z(pooled FE) | −0.07 | −1.26 | −2.81 | −4.93 | **−7.93** | −12.56 |
| χ² (2 dof) | **6.7** | 6.8 | 11.4 | 25.9 | 63.1 | 158.2 |

The best any member does is χ² 6.7 (2.6σ), and the residual there is *entirely* the unweighted mean.
By the time the unweighted mean is right (λ 0.8) the pooled FE is 8σ wrong. **No constant-a0 law in this
family reproduces the observed pair** — and this is before any question of noise-model completeness.

## 5. Shuffling SB destroys the slope (`r7_null.py`, observed Vobs kept)

| SB treatment | unweighted | pooled FE | median |
|---|---|---|---|
| real | −0.1011 | −0.0082 | −0.0611 |
| permuted **within** each galaxy (200 draws) | **−0.0007 ± 0.0147** | −0.0004 | −0.0008 |
| **reversed** in radius (deterministic) | **+0.0816** | +0.0264 | +0.0077 |
| transplanted from another galaxy (rank-matched) | **+0.0683 ± 0.0166** | +0.0144 | +0.0445 |
| a0-line null + within-galaxy shuffle | −0.0005 | −0.0008 | — |

The slope is carried entirely by the *association* between SB and position along the rotation curve:
destroy it and the slope is 0 to ±0.015; reverse it and the sign flips with 80 % of the magnitude;
swap in another galaxy's SB profile and it also goes positive. There is no generic leverage artefact
(the null with shuffled SB gives −0.0005).

## 6. No cut drives the mean (`r7_zoo.py` + `r7_null.py`)

Point budget: 3168 rotmod points → 268 removed by SB>0 (SBdisk+SBbul = 0) → 194 removed by a0_eff>0 →
2706 → 2700 after n ≥ 4. One cut at a time, real data:

| configuration | n_gal / n_pts | unweighted | pooled FE |
|---|---|---|---|
| baseline | 151 / 2700 | −0.1011 | −0.0082 |
| n ≥ 3 instead of 4 | 153 / 2706 | −0.1096 | −0.0085 |
| n ≥ 5 | 147 / 2684 | −0.0901 | −0.0076 |
| n ≥ 6 | 142 / 2659 | −0.0853 | −0.0072 |
| std(log SB) ≥ 0 dropped | 151 / 2700 | −0.1011 | −0.0082 (**inert — no galaxy is cut**) |
| std ≥ 0.10 | 151 / 2700 | −0.1011 | −0.0082 (**inert**) |
| SB = 0 points retained at the galaxy's minimum SB | 152 / 2971 | −0.0878 | −0.0068 |
| a0_eff > 0 dropped (log&#124;a0_eff&#124;) | 152 / 2897 | −0.1095 | −0.0230 |

The largest single contribution is the SB>0 cut at −0.013; the a0_eff>0 cut and the n ≥ 4 cut each push
the other way by +0.008. **No single cut carries more than 13 % of the −0.10, and their signs do not add
up to it.** The std(log SB)>0.05 cut never fires. Nothing here is a selection artefact.

## 7. Where the slope lives (`r7_structure.py`)

`sSB` is not a separate fact from R4's radial gradient: per galaxy `sSB = sR/sSBR` with **corr 0.953**
and mean ratio 0.957; mean `sSBR` −2.398, mean `sSB` −0.1011 ⇒ implied `sR` **+0.243**, against R4's
direct +0.233. One number, two axes. Observed mean `sR` **+0.2748**; the a0-line null at k 2 gives
**−0.075** (negative because the positivity cut boosts the high-gbar, small-radius end, §3). The
observed radial gradient is 0.35 dex/dex away from the null, and it has the opposite sign.

Per-galaxy slope by bin (mean ± se, n), observed vs the k 2 a0-line null:

| split | observed | null |
|---|---|---|
| gbar/a0 < 0.3 | **−0.141** (98) | +0.018 |
| 0.3–1 | −0.057 (35) | +0.014 |
| 1–3 | +0.014 (14) | +0.045 |
| > 3 | +0.097 (4) | +0.205 |
| log Mb < 8.0 | **−0.403** (5) | +0.053 |
| 8.0–8.8 | −0.209 (18) | +0.034 |
| 8.8–9.6 | −0.134 (45) | +0.013 |
| > 9.6 | −0.042 (83) | +0.029 |
| T ≤ 3 / 4–6 | −0.019 / −0.007 | +0.052 / +0.012 |
| T 7–8 / 9–10 | **−0.160 / −0.202** | +0.037 / +0.020 |
| Inc < 45 / 45–60 | −0.029 / −0.035 | +0.058 / +0.018 |
| Inc 60–75 / > 75 | **−0.174 / −0.129** | +0.031 / +0.010 |
| D < 5 Mpc | −0.313 (25) | — |

The null reproduces **none** of the pattern (it is flat and slightly positive everywhere). The data are
monotone in mass (corr with log Mb **+0.291**, p 3e-4), in T (−0.220, p 0.007) and in distance (+0.184),
and marginally in inclination (−0.135, p 0.098). Multiple regression on (log gbar/a0, log Mb, fg, Inc):
log Mb **+0.185 ± 0.044** is the only >2σ term; fg +0.33 ± 0.16 and Inc −0.0034 ± 0.0018 are ~2σ; r² 0.14.
The trend is strongest exactly where the mass model is weakest — low-mass, gas-rich, high-inclination,
small radial lever arm (`rmax < 0.3 Reff`: −0.378, n 14).

## 8. It is a stellar-M/L lever, and the null is not (`r7_ml.py`, `r7_estimator.py`)

| Υ_d, Υ_b | real unweighted | real pooled FE | a0-line null, noiseless | a0-line null, k 2 |
|---|---|---|---|---|
| 0.3, 0.5 | **−0.0118** | +0.0741 | −0.0183 | +0.0243 |
| 0.5, 0.7 (fiducial) | −0.1011 | −0.0082 | −0.0213 | +0.0230 |
| 0.7, 0.7 | −0.1741 | −0.0340 | −0.0229 | +0.0229 |
| 0.9, 0.7 | −0.2274 | −0.0592 | −0.0239 | +0.0242 |
| 0.5, 1.0 | −0.1281 | −0.0197 | −0.0212 | +0.0245 |

`d(slope)/dΥ_d ≈ −0.36`; the observed slope **crosses zero at Υ_d ≈ 0.27** and reaches the null value
there. The a0-line null is flat in Υ_d to 0.006. **The M/L lever moves the data, not the null** — so the
−0.10 cannot be rescued as "the algebraic bias amplified by a higher M/L", and equally it is not
M/L-robust (the REDTEAM conclusion for the SBeff slope applies here too).

Footing: the null is also flat in a0 — noiseless −0.0213 / −0.0217 / −0.0220 / −0.0221 and k 2 +0.024 /
+0.015 / +0.006 / −0.003 for a0 = 1.0 / 1.2085 (alt) / 1.5 / 1.8 × canonical. **The null conclusion does
not depend on the footing.** (For the record, the data's median log10(a0_eff/a0) is **+0.073**, i.e.
1.18 a0_can = 1.10e-10, within 3 % of the alt value — a level question for the a0 lane, not this one.)

## 9. Reading — what this does and does not establish

**Established.** Under a constant a0 with the real SPARC mass models and the real errors, the record's
estimator, cuts and weighting zoo produce an unweighted within-galaxy SB slope of −0.014 ± 0.015 at eV
noise and **+0.02 to +0.05 when the noise is matched to the data** — never −0.10, in 500+ simulations,
and with the wrong sign once the noise is honest. The sign fraction and (at eV noise) the pooled FE are
reproduced; the unweighted mean is not, and no cut or selection choice supplies it. **D1b's −0.10 is not
a statistical artefact of the estimator, and the effect is not a local density response — the sign is
opposite.**

**Not established.** Three things keep this from being a physical result:

1. **It is R4's radial gradient wearing an SB label** (corr 0.953). D1b and R4 are one fact, and the
   radial gradient is itself unexplained (null −0.075 vs observed +0.275).
2. **It rides the stellar M/L** (−0.012 at Υ_d 0.3, −0.227 at Υ_d 0.9, zero at Υ_d ≈ 0.27). No
   per-galaxy mass model fixed from stellar populations exists here, so this is a convention, not a
   measurement (REDTEAM §4).
3. **It is carried by the galaxies where the mass model is least constrained** — low mass, gas-rich,
   high inclination, small lever arm. The monotone mass dependence (+0.185 ± 0.044 in the joint fit)
   is exactly what a gbar mismatch would produce.

**For the ledger.** D1b's wording should not become "a statistically significant SB trend", and it
should not be closed as an artefact either. The defensible statement is:

> *The within-galaxy SB slope is estimator- and M/L-dependent (−0.01 to −0.23), is not reproduced by a
> constant-a0 null (−0.014 ± 0.015 at eV noise; +0.02 to +0.05 at matched noise), and is numerically the
> same quantity as the radial gradient. Its sign is opposite to a density response. It is a property of
> the SPARC a0_eff field at these mass models, not a measurement of a local density coupling and not a
> statistical artefact.*

What would settle it: a per-galaxy mass model from stellar-population synthesis (no fitted M/L), on the
subset with the largest radial lever arm, inverting with the a0-line itself rather than form-B.

## Files

| file | what |
|---|---|
| `r7_common.py` | loader, three inversions, per-galaxy slope with the CL3A cuts, weighting zoo, pipeline |
| `r7_zoo.py` / `.json` / `.out` | reproduction of the 13 background numbers, cut ablation, analytic geometry |
| `r7_null.py` / `.json` / `.out` | the two nulls (a0-line, simple-μ; noisy and noiseless), SB permutations, null-vs-real cut ablation |
| `r7_scan.py` / `.json` | σ_V/eV scan 1 → 4 for both laws (point loss, SD, Q, FE) |
| `r7_estimator.py` / `.json` / `.out` | 3×3 estimator/law matrix, the three estimators on the real data, footing scan |
| `r7_family.py` / `.json` / `.out` | the a0-line ↔ simple-μ interpolation family, λ 0 → 1 |
| `r7_boot.py` / `.json` / `.out` | 4000-draw galaxy bootstrap for the bootstrap SEs quoted above |
| `r7_structure.py` / `.json` / `.out` | `sSB = sR/sSBR`, per-galaxy slope vs mass/gas/T/inclination/distance, null bins |
| `r7_scatter.py` / `.json` / `.out` | log-symmetric scatter injected into a0_eff: SD grows, mean does not move |
| `r7_pointbias.py` / `.json` / `.out` | single-point MC of the a0_eff>0 cut vs gbar/a0 |
| `r7_ml.py` / `.json` / `.out` | (Υ_d, Υ_b) scan, real vs null |
