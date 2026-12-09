# G10C_DISP (2026-12-09): the velocity estimator cannot supply the 0.647 dex; the HUD falsification is final

**Lane word: NO-GO (canonical), NO-GO (alt).** The maximum justified W50 -> V_rot
correction for the 105 HUDs is **+0.101 dex (canonical) / +0.103 dex (alt)**, i.e.
**15.6 % / 15.0 %** of the 0.647 / 0.686 dex the row needs. The strictly measured
conversion (sigma 4-7.7 km/s, R_t = 0.5 R50) supplies **~0.00 dex**. The
pressure-support route to the target needs **sigma ~ V** (median sigma_need/V = 0.86;
above V for 34 % of the 105), against measured dispersions of 4-7.7 km/s
(sigma/V <= 0.23). **G10c's word is untouched: FAILS / FAILS. No gate word changes
here. kappa = 1/2 and 5.41 remain FITTED. Footings canonical / alt, never pooled.**

TEST lane, not blind (HIW1, G10C_BIAS, G10C_KEY, UDP1, HRC1, MIR1's numbers were
known). Adopts nothing. No download; every input is a committed lane read-only.

Run: `python3 -B g10c_disp.py` (writes `g10c_disp.out`, `numbers.json`;
first run builds/caches five 60x60 forward-model tables, ~2-4 min) and
`python3 -B g10c_disp.py --mutate` (the target arithmetic, `g10c_disp_MUTATE.out`).
Derivation check: `python3 -B g10c_disp_derive.py` (9/9 PASS).

---

## 0. The answer in one table

| quantity | canonical | alt |
|---|---|---|
| 105 HUD baseline (HIW1 central, reproduced) | **-0.6466** | **-0.6862** |
| target: full deficit to zero | 0.647 dex (V x 2.106, g x 4.44) | 0.686 dex |
| needed to reach the -0.10 line | 0.547 | 0.586 |
| **maximum justified correction S_max** | **+0.1009** | **+0.1027** |
| S_max / full target | **15.6 %** | **15.0 %** |
| S_max / need-to-line | 18.4 % | 17.5 % |
| 105 median after S_max | -0.546 | -0.583 |
| SPARC faint quartile (n 17) baseline | -0.0685 | -0.1057 |
| after its own pressure-support correction (sigma 8) | -0.0610 | -0.0983 |
| record 95 % band | [-0.235, +0.032] | [-0.272, -0.005] (offset-carried) |
| still inside? | **yes** | **yes** |

The most favourable justified corner is sigma = 10 km/s (the record's bracket top),
R_t = 1.0 R50 (the still-rising curve end) and the ALFALFA beam at 3.3':
+0.0971 dex from the model and +0.0038 from the beam. Nothing in the measured
profile, the measured dispersions, the beam or the channel adds more. Even granting
the brief's factor-2 asymmetric-drift form lifts it only to **+0.153 / +0.155 dex,
23.6 % / 22.5 % of the target** (section 4b).

---

## 1. What was read, and the conversion chain on record

Read before computing: `WAVE3_BRIEF.md`, `WAVE2_VERDICT_2026_12_09.md`,
`G10C_BIAS/REPORT.md`, `G10C_KEY/REPORT.md`, HIW1's `hiw1.py` / `FROZEN_CRITERIA.md` /
`RESULT.md` / `hiw1_resolved.out`, the 105 rows of
`alfalfa_huds_leisman2017.tsv` (W50, e_W50, distance, M_HI, r_h, gMAG, A_g), the
Durbala `b/a`, the 12 FRIDA `Sigma_HI(R)` profiles, and the SPARC master table +
`*_rotmod.dat` through G10C_KEY's UDP1 loader.

The record's data-side chain (HIW1 central) is:

* V_c solved per galaxy from `W50 = V_f T(cos i, sigma/V_f)`, T from the median
  FRIDA Sigma_HI profile, `V_c(x) = V_f (1 - exp(-x/R_t))`, Gaussian sigma = 8 km/s,
  asymmetric drift ON, q0 = 0.35, H0 = 70, M/L_r 0.77, 1.33 M_HI;
* V_c evaluated at R = 3 r_h, and g_obs = V_c^2 / R compared with the point-mass
  form-B prediction at the same R.

This script reproduces the committed HUD median to 3e-5 dex: **-0.6466 / -0.6862**
against the record -0.647 / -0.686 (check C1). The raw UDP1 conversion
(V = W50/(2 x 0.866), no forward model) gives **-0.6982** (check C1 context), so
the record already banks **+0.0516 dex** of conversion correction. The whole
question of this lane is whether any *further* correction can be justified.

---

## 2. Pressure support / asymmetric drift: the derivation, the sign, gas vs stellar

Steady-state, axisymmetric, thin-disc radial Jeans equation:

```
(1/Sigma) d(Sigma sigma_R^2)/dR + (sigma_R^2 - sigma_phi^2)/R = V_phi^2/R - V_c^2/R
```

Solving for `V_c^2`:

```
V_c^2 = V_phi^2 - sigma_R^2 [ dlnSigma/dlnR + dlnsigma_R^2/dlnR + 1 - sigma_phi^2/sigma_R^2 ]
```

* **Gas, isotropic in the plane** (`sigma_R = sigma_phi = sigma`): the anisotropy
  term `1 - sigma_phi^2/sigma_R^2` vanishes, so

  ```
  V_c^2 = V_phi^2 - sigma^2 [ dlnSigma/dlnR + dlnsigma^2/dlnR ]
  ```

  and for **constant sigma**: `V_c^2 = V_phi^2 - sigma^2 dlnSigma/dlnR`.
* **The brief's line** `V_c^2 = V_rot^2 - 2 sigma^2 dlnSigma/dlnR` is the
  **sigma^2 proportional to Sigma** case (`dlnsigma^2/dlnR = dlnSigma/dlnR`), not
  the general constant-sigma gas form. The coefficient is 1 for constant sigma and
  2 only under that extra assumption. The sign is the same in both.
* **Stellar**: the same equation with `sigma_R`, plus the anisotropy term. For an
  exponential disc and the epicyclic ratio `sigma_phi^2/sigma_R^2 = 1/2`, the
  classical stellar form is `V_c^2 = V_rot^2 + sigma_R^2 (R/h_R - 1/2)`, which is
  larger than the gas term at the same slope and sigma because of the extra `1/2`.
  The 105's tracer is HI and SPARC's is Halpha; the **gas** version is the relevant
  one. (The stellar version matters only if one corrects a stellar rotation curve,
  which is not what either sample measures.)

**Sign, checked:** `d(V_c^2 - V_phi^2)/d(dlnSigma/dlnR) = -sigma^2 < 0`. A declining
profile (`dlnSigma/dlnR < 0`) gives `V_c > V_phi`: pressure support makes the gas
rotate **slower** than circular, so the correction to the circular speed is
**upward**. The brief's sign is right. Representative sizes at V_phi = 30, sigma = 8:

| dlnSigma/dlnR | V_c (km/s) | 2 log10(V_c/V_phi) |
|---|---|---|
| -1 | 31.05 | +0.030 |
| -2 | 32.06 | +0.058 |
| -4 | 34.00 | +0.109 |

`g10c_disp_derive.py` reproduces the algebra in sympy: the Jeans rearrangement, the
isotropic-gas reduction, the constant-sigma coefficient 1, the sigma^2 ~ Sigma
coefficient 2, the sign, the stellar-vs-gas comparison; 9/9 checks PASS.

---

## 3. Pressure support at the outer HI radius, with the record's sigma and slopes

The record's profile and radii:

* median FRIDA Sigma_HI profile: last measured point **x_last = 2.32 R50**,
  `R50/R_HI = 0.665` (HIW1); the outer HI radius is `R_HI = 1.50 R50`;
* the record evaluates V_c at `R = 3 r_h`, whose x distribution is
  0.90 / 1.26 / **1.56** / 2.11 / 2.78 R50 (5/25/50/75/95 pct) -- the median
  `3 r_h = 1.56 R50` is essentially `R_HI`;
* the surface-density slope `X = -dlnSigma/dlnR` at 3 r_h:
  0.70 / 2.90 / **4.64** / 6.35 / 25.41 (5/25/50/75/95 pct). The 25.4 upper tail is
  the profile's steep last measured point / truncation, not a mass-weighted slope;
  the median 4.64 is the value used per galaxy.

There is **no per-galaxy sigma measurement for the 105 on record**. The record's
sigma is the HIW1 central **8 km/s**, bracket **6 / 10**; the measured UDG
dispersions on record are **~4 km/s (MP2019)** and **4.5-7.7 km/s (AGC 242019)**
(HIW1 RESULT). The pressure-support correction that the record's ADC-on chain
already embeds, `V_c -> V_rot = sqrt(V_c^2 - sigma^2 X)`:

| sigma (km/s) | median correction (dex) | 16-84 | saturating fraction |
|---|---|---|---|
| 4 | +0.032 | [+0.007, +0.104] | 0.038 |
| 6 | +0.058 | [+0.012, +0.208] | 0.133 |
| 8 | **+0.086** | [+0.021, +0.416] | 0.181 |
| 10 | +0.098 | [+0.029, +0.428] | 0.305 |

("Saturating" = `sigma^2 X > V_c^2`, where the model floors `V_rot` at zero; the
correction printed is over the non-saturating rows, so it is a lower bound there.)

**This correction is already in the record.** Turning ADC off moves the 105 median
from **-0.6466 to -0.7073** (net **+0.0606** dex), which is the model's actual
embedded pressure-support correction. It **cannot be added again**: the same
turbulence that supports the gas also broadens W50. HIW1's forward model carries
both terms jointly. The proof is the fixed-inclination variant: at i = 60 deg the
full forward model returns **-0.6982**, identical to the raw UDP1 conversion
-0.698. Turbulence broadening and asymmetric drift cancel at the median; the
"turbulent floor" is the **control**, not a correction to add.

The only way pressure support could supply the 0.647 dex is if the gas were much
hotter. Solving `V_c^2/V_rot^2 = 10^0.647 = 4.436` with the measured X:

```
sigma_need / V = sqrt((10^0.647 - 1) / X)
median 0.860; 16-84 [0.37, 1.50]; above V for 34 % of the 105.
```

The measured sigma/V at the median V (33.2 km/s) is **0.12-0.23**. The required
sigma is 3.7-7 times the measured dispersion and of order V itself: a
pressure-supported, near-isothermal gas disc, not the cold rotating HI discs the
W50 measures. **This is the brief's `sigma > V` clause**: true for a third of the
sample, and `sigma ~ V` at the median.

---

## 4. The turbulent floor: HIW1's model as the control

The record chain at sigma 6 / 8 / 10 (R_t = 0.5):

| sigma | 105 median canonical | shift vs central |
|---|---|---|
| 6 | -0.6436 | +0.0030 |
| 8 (central) | -0.6466 | 0.0000 |
| 10 | -0.6311 | +0.0155 |

The sigma bracket buys at most +0.016 dex. The resolved-curve control (HIW1's
committed `hiw1_resolved.out`, n = 8) gives **width-based V / resolved V = 1.19**:
the W50 conversion **overstates** rotation by ~19 %, the wrong sign for a deficit
that needs V raised. Lowering sigma to the measured 4 km/s changes the inferred V
by about -1 % (HIW1), i.e. also the wrong sign. The turbulent floor is not a source
of upward correction.

---

## 5. Beam smearing and channel resolution

The model line profile is HIW1's (thin disc, `V_c(x) = V_f(1-exp(-x/R_t))`, the
median FRIDA Sigma_HI profile, Gaussian sigma, ADC on), with a Gaussian single-dish
beam weight inside the (x, phi) sum:

```
b(x,phi) = exp(-R^2 [cos^2 phi + sin^2 phi cos^2 i] / (2 sigma_b^2)),
R = x R50,HI,  sigma_b = FWHM/2.355 at the galaxy distance,
```

so the beam is circular on the sky and the disc is inclined. The inclination for
this per-galaxy step is the Durbala `b/a` inversion (q0 = 0.35, i clipped at 20 deg)
-- that is the "inclination inversion" the brief asks for. The bias is the ratio of
the intrinsic and beam-weighted W50 at the same V, `2 log10(W50_int/W50_beam)`.

ALFALFA's 21 cm beam is **3.3' x 3.8' FWHM** (survey literature constant; it is not
written on the on-disk record, so the sensitivity is shown). The 105's HI radii from
the Wang+2016 size-mass relation x FRIDA's R50/R_HI give `R_HI/sigma_beam` median
**0.27**, max **0.45**: the discs are unresolved-to-marginal, and the beam
attenuation of the outer gas is a few per cent.

| R_t | beam | median (dex) | 16-84 | max |
|---|---|---|---|---|
| 0.5 | 2.0' | +0.0050 | [+0.0014, +0.0066] | +0.0166 |
| 0.5 | 3.3' | +0.0018 | [+0.0005, +0.0024] | +0.0062 |
| 0.5 | 3.8' | +0.0014 | [+0.0004, +0.0018] | +0.0046 |
| 1.0 | 3.3' | +0.0038 | [+0.0015, +0.0057] | +0.0105 |
| 1.0 | 3.8' | +0.0029 | [+0.0011, +0.0043] | +0.0079 |
| 0.5, R_HI x2 | 3.3' | +0.0068 | -- | +0.0249 |
| 0.5, R_HI x3 | 3.3' | +0.0158 | -- | +0.0517 |
| 0.5, R_HI x3, extreme | 2.0' | +0.0447 | -- | +0.1368 |

Even in the extreme corner (a 2' beam and HI radii three times the size-mass
relation) the beam correction's **median** is 0.045 dex; at the actual ALFALFA beam
and the size-mass radii it is <= 0.004 dex. Adding the extreme median to S_max would
give 0.142 dex (22 % of the target) -- still a no-go. The beam is real, positive and
far too small.

**Channel: zero.** The Leisman+2017 catalog column is "W50 ... corrected for
channel broadening"; HIW1's frozen criteria state the same. Even an uncorrected
10 km/s channel would broaden W50 and require a **downward** V correction (about
-0.15 dex at W50 = 52 km/s), the wrong sign. No positive channel correction exists.

---

## 6. The maximum justified correction for the 105

All model variants on the committed chain (form B; the alt column is the same
chain with a0 = 1.1312e-10):

| variant | canonical | alt | shift (can) |
|---|---|---|---|
| central (sigma 8, R_t 0.5) | -0.6466 | -0.6862 | 0.0000 |
| sigma 6 | -0.6436 | -0.6831 | +0.0030 |
| sigma 10 | -0.6311 | -0.6700 | +0.0155 |
| R_t 0.25 | -0.7013 | -0.7385 | -0.0546 |
| **R_t 1.0** | **-0.5557** | **-0.5927** | **+0.0910** |
| **sigma 10 + R_t 1.0** | **-0.5495** | **-0.5873** | **+0.0971** |
| ADC off | -0.7073 | -0.7468 | -0.0606 |
| Durbala per-galaxy i | -0.6299 | -0.6677 | +0.0167 |
| R_t 1.0, sigma 6 | -0.5634 | -0.6005 | +0.0833 |

R_t = 0.5 is the measured/central rotation-curve turnover; R_t = 1.0 is the
record's own "still rising at the HI edge" bracket end. The maximum justified
correction is built only from the record's own brackets. The Durbala per-galaxy
inversion (+0.0167) is the inclination channel that G10C_BIAS already bounds at
+0.030 dex; it is shown for continuity and is **not** added to S_max (that would
double-count a channel this lane does not own).

```
S_max(model)  = +0.0971 can / +0.0989 alt
S_max(+beam)  = +0.1009 can / +0.1027 alt
```

Fractions: **15.6 % / 15.0 %** of the full 0.647 / 0.686 target, or **18.4 % /
17.5 %** of the 0.547 / 0.586 needed to reach the -0.10 line. The projected 105
medians are **-0.546 / -0.583**, still more than 0.44 dex below the line.

Two independent ceilings bracket the result from above:

* **zero-turbulence ceiling** (diagnostic, unphysical): with sigma = 0 and the
  record's stat prior, `V_cold = W/(2 sin i_eff)` with 2 sin i_eff = 1.4478, a median
  shift of only **+0.0679 dex**. At the measured Durbala inclinations the same
  calculation is **-0.0365 dex**: the record's V already exceeds the cold-disc
  value at the real tilts. The record is not hiding a cold, turbulence-free
  conversion.
* **the brief's factor-2 form** (section 4b): rerunning the full forward model with
  `v^2 = v_c^2 - 2 sigma^2 X` gives -0.5807 (R_t 0.5) and -0.4974 (R_t 1.0), a
  maximum of **+0.1530 / +0.1547 dex = 23.6 % / 22.5 %** of the target. This is a
  generous reading, not the correct constant-sigma gas form; it still misses by
  a factor 4.

---

## 7. SPARC's faint quartile (i >= 60, n = 17): the binding check

SPARC's V is a resolved rotation curve, so there is no W50 conversion, no beam
smearing term at the outer radius and no channel term. The only estimator
correction is the gas pressure support on the measured curve. The gas surface
density slope is taken from the same `rotmod` file via
`Sigma_gas ~ (1/R) d(Vgas^2 R)/dR` at the outermost tabulated radius; sigma_gas is
not measured on record, so the same 4 / 8 / 10 km/s bracket is used (16 of 17 rows
have a usable Vgas slope; UGCA444 gets zero, the conservative choice).

| sigma_gas | per-row median | 84th | max | faint median canonical | alt |
|---|---|---|---|---|---|
| 4 | +0.0020 | +0.0212 | +0.0587 | -0.0666 | -0.1039 |
| **8** | **+0.0081** | +0.0790 | +0.1984 | **-0.0610** | **-0.0983** |
| 10 | +0.0125 | +0.1178 | +0.2799 | -0.0568 | -0.0941 |

The record CI is [-0.235, +0.032] canonical, and the alt band carried by the
baseline offset (-0.0373) is [-0.272, -0.005]. Both corrected values sit **inside**
their bands at every sigma (checks in section 9). The one large per-row correction
is CamB (V ~ 20 km/s, X ~ 3.7: +0.198 dex); it does not move the 17-row median.

Controls: the i >= 60 sample (n 87) has a median pressure-support shift of +0.0034;
the full Q<3, i >= 30 sample (n 153) +0.0043. The SPARC side is essentially inert,
as it must be: resolved curves do not have a W50 estimator.

**The differential.** The baseline 105 - faint gap is 0.5782 dex. The 105's
S_max (0.1009) minus the faint quartile's shift (0.0075) is **+0.0934 dex**, so the
gap becomes **0.4847 dex** -- 4.8 times the 0.10-dex line. A correction that helps
the 105 by 0.10 dex and SPARC by 0.008 dex cannot reconcile them.

---

## 8. Why this is a no-go, in the brief's own terms

The brief's two clauses are: the maximum is < 0.1 dex, **or** the target needs
sigma > V. The measured numbers:

1. **The maximum justified correction is +0.101 / +0.103 dex** (15.6 % / 15.0 %
   of the target). It reaches 0.1 dex only by taking **both** bracket ends at once
   (sigma = 10 km/s, above every measured UDG dispersion, and R_t = 1.0 R50, the
   still-rising curve) and adding the beam. The strictly measured conversion
   (sigma 4-7.7, R_t 0.5) supplies **~0.00 dex**; the record's own ADC-on chain
   already contains the pressure-support term (+0.0606 dex net) and is not hiding
   more.
2. **The pressure-support route to 0.647 dex needs sigma ~ V**: sigma_need/V =
   0.86 median, 1.50 at the 84th percentile, **> V for 34 % of the 105**, against
   measured 4-7.7 km/s (sigma/V <= 0.23). The required gas is dynamically hot
   (sigma comparable to the rotation speed), not the cold HI disc that produces a
   W50.
3. **The empirical control points the other way**: where resolved curves exist,
   the W50-based V overstates the resolved speed by a median factor 1.19 (HIW1,
   n = 8). Correcting the 105 toward reality would make the deficit larger, not
   smaller.
4. **The target arithmetic** (mutant run): a uniform V x 2.106 moves the 105
   median from -0.6466 to +0.0004; a uniform V x 1.877 reaches -0.0996. The
   maximum justified correction is 1.88x short of even the line-reaching boost.

**Under the brief's rule this is the no-go: the maximum is at the 0.1-dex floor only
by taking both bracket ends, the target needs sigma ~ V, and the empirical control
has the wrong sign. The falsification is final and the universal law is dead on
this sample.** G10c remains FAILS / FAILS as the record has it; this lane adds no
gate word (a TEST lane changes none). The next step, if any, is the structural one
the wave-3 brief names: a new law or ontology, not another correction.

---

## 9. Checks (13/13 PASS)

| check | measured | threshold | word |
|---|---|---|---|
| C1 committed chain | -0.6466 / -0.6862 | -0.647 / -0.686 | PASS |
| C2 SPARC faint | -0.0685 / -0.1057 | -0.0685 / -0.1057 | PASS |
| C3 cold flat limit `W50/(2 V sin i)` | 1.0038 | 1 +- 0.02 | PASS |
| C4 pressure-support sign | V_c(30,8,-2) = 32.06 | > 30 | PASS |
| C5 brief's factor-2 line | sigma^2 ~ Sigma case | algebra | PASS |
| C6 beam no-op limit | 0.00e+00 | < 1e-9 | PASS |
| C7 beam correction < 0.02 dex | 0.0050 | < 0.02 | PASS |
| C8 zero-turbulence ceiling < 0.1 dex | +0.0679 | < 0.10 | PASS |
| C9 S_max < 0.647 | 0.1009 | < 0.647 | PASS |
| C10 S_max / target < 0.25 | 0.156 | < 0.25 | PASS |
| C11 pressure-support route needs sigma ~ V | 0.86 median; 34 % > V | > 0.8 | PASS |
| C12 resolved control widths overstate V | 1.19 | > 1 | PASS |
| C13 both footings carried | alt-canonical -0.0396 | -0.0396 +- 1e-3 | PASS |

The `--mutate` run verifies the demand arithmetic: V x 2.106 -> +0.0004, V x 1.877
-> -0.0996; S_max is 1.88x short of the full target.

---

## 10. What is assumed, and what is not covered

**Assumed (all stated in the script):**

* HIW1's central chain: sigma = 8 km/s, R_t = 0.5 R50,HI, q0 = 0.35, ADC on,
  H0 = 70, HI x 1, He 1.33, M/L_r 0.77. Brackets are the record's: sigma 6/10,
  R_t 0.25/1.0.
* The 105 have **no individual sigma measurement**. The record's 8 km/s is used;
  the measured UDG dispersions (MP2019 ~4 km/s, AGC 242019 4.5-7.7 km/s) are a
  check, not per-galaxy values.
* The 12 FRIDA `Sigma_HI(R)` profiles are the only profile data; the median profile
  is used for every HUD (HIW1's central choice). The `X` at 3 r_h is the median
  profile's slope; the 25.4 upper tail is the edge/truncation, not a physical
  slope for the mass-weighted line.
* `R_HI = R50/0.665` from the Wang+2016 size-mass relation x FRIDA's R50/R_HI, so
  `R_HI = 1.50 R50`; the median 3 r_h = 1.56 R50 is essentially R_HI.
* ALFALFA beam 3.3' x 3.8' FWHM is an external survey constant (not written on the
  on-disk record); the sensitivity 2.0'-3.8' and R_HI x1-x3 is shown.
* The Leisman W50 is already corrected for channel broadening (catalog column and
  HIW1 frozen criteria), so the channel term is zero.
* The Durbala b/a inversion with q0 = 0.35 and i >= 20 deg for the beam step; the
  record's statistical inclination prior is left unchanged for the baseline.
* SPARC: gas Sigma slope from `d(Vgas^2 R)/dR` in the same rotmod file; sigma_gas
  4/8/10 km/s (not measured); the outermost tabulated radius; no beam or channel
  term on a resolved curve. UGCA444 has no usable gas slope and gets zero.
* Footings canonical 9.360324825027975e-11 and alt 1.1312035414413022e-10, never
  pooled. The estimator corrections are V ratios and carry no a0 dependence; the
  *fractions of the target* differ because the target differs (0.647 / 0.686).

**Not covered:**

* The 105's V is a width-derived speed and a statistical-inclination solve, not a
  resolved curve. This lane tests the profile/turbulence/beam conversion; the
  inclination-bias channel is G10C_BIAS's (+0.030 dex at most) and is not re-graded.
* The `R_t = 1.0` bracket is a systematic end, not a measurement of the 105's
  rotation curves; no HUD has a resolved curve. The strictly measured conversion
  therefore supplies ~0.00 dex, and the +0.10 dex headline is the *most favourable
  justified* value, not a measurement.
* The 105's HI radii rely on the Wang+2016 relation, which is calibrated on normal
  galaxies; the HUDs are diffuse and could be larger. The R_HI x2/x3 rows bound
  the consequence at <= 0.05 dex.
* The lane is not blind. No network, no new data.

kappa = 1/2 and 5.41 FITTED. Adopts nothing. Changes no gate word. Footings never
pooled.
