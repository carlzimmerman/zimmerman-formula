# HISTKEY (2026-12-09): no history proxy on the register's data separates the 105 HUDs from SPARC's faint quartile — the A4 door closes on the record

**Lane word: NO-GO (canonical), NO-GO (alt).** Of the formation/history proxies the brief names,
**one** is carried for both samples by the committed data: the 2M++ local density. Its
folded AUC against SPARC's faint quartile (n = 17) is **0.677** (0.715 even with both unmeasured
rows placed at the extreme), its median contrast is **-0.225 dex**, and the ceiling of the whole
<= 2-parameter monotone family on it is **0.048 dex canonical / 0.052 dex alt = 7.4 % / 7.6 % of
the 0.647 / 0.686 target**. The rest are absent for one or both samples: sSFR,
t_dep = M_gas/SFR, HI asymmetry/concentration and companion indicators have no column anywhere on
the record; stellar colour exists for the 105 only (g-r) and not for SPARC in the same band; HI
extent exists for SPARC only (RHI, RHI/Reff) and not for the 105. **No cross-sample AUC, contrast
or key ceiling can be computed for them without new measurement.** This is not a null result about
nature; it is an empty column in the register.

G10c's word is untouched: it remains **FAILS / FAILS**. No gate word changes here. Adopts nothing.
Kappa = 1/2 and 5.41 remain FITTED. Footings canonical / alt, never pooled. No network; every input
is a committed file read read-only.

Run: `python3 -B histkey.py` (4 s) and `python3 -B histkey.py --mutate`; probe `python3 -B hist_probe.py`.
Outputs: `histkey.out`, `histkey_MUTATE.out`, `hist_probe.out`, `numbers.json`, `numbers_MUTATE.json`.
Files: `histkey.py` (the lane), `histdata.py` (G10C_KEY's loaders copied row for row, plus the
2M++ interpolator copied from `prep_2026/a0_line/cosmicweb_match.py`), `hist_probe.py` (the
coverage/baseline probe).

---

## 0. The answer in one table

| proxy (brief) | on the register | AUC vs faint q. | median contrast | max dex a monotone key can supply | meets AUC >= 0.8 and >= 0.5 dex? |
|---|---|---|---|---|---|
| specific SFR | **absent both** | — | — | — | **no-go (no data)** |
| stellar age / colour | **105 only** (g-r); SPARC has no same-band colour | — | — | — | **no-go (no common axis)** |
| t_dep = M_gas/SFR | **absent both** | — | — | — | **no-go (no data)** |
| HI asymmetry / concentration | **absent both** | — | — | — | **no-go (no data)** |
| HI extent | **SPARC only** (RHI, RHI/Reff) | — | — | — | **no-go (one side)** |
| environment / local density | **both** (2M++ 1+delta) | **0.677** | **-0.225 dex** | **0.048 / 0.052 dex** (7.4 % / 7.6 %; W2-only 0.266 / 0.255 dex) | **no-go** |
| companion / merger indicator | **absent both** | — | — | — | **no-go (no data)** |
| gas fraction at accretion | **absent both** | — | — | — | **no-go (no data)** |

Two independent reasons the environment row is a no-go: its AUC is below the brief's 0.8 bar, and
its ceiling is an order of magnitude below the 0.5-dex bar. The distance-matched control lowers
the AUC further (0.602), and the sign is the opposite of the theory's own EFE (section 4d).

---

## 1. The samples, and the baselines reproduced before any proxy is touched

Exactly G10C_KEY's chain. The 105 HUDs are HIW1's committed per-row `D_B_can_central` /
`D_N_central` (the row's own boost `nu = 10^(D_N-D_B)`), not a re-derivation: a re-derivation from
`W50/(2 sin 60)` gives the raw forward-model value -0.6982, which is not the record's median.
SPARC is Q < 3, i >= 30 deg, mean `log10(g_obs/g_law)` over the outer three tabulated radii; the
faint quartile is `i >= 60` **and** `SBd <= P25(SBd)` over the 153 rows (115.0 L_sun/pc2), n = 17.

| chain | canonical | alt | record |
|---|---|---|---|
| 105 HUDs | **-0.6466** | **-0.6862** | -0.647 / -0.686 |
| SPARC all (n 153) | -0.0031 | -0.0404 | -0.003 |
| SPARC i >= 60 (n 87) | +0.0171 | -0.0183 | +0.017 |
| SPARC i >= 60 & faint quartile (n 17) | **-0.0685** | **-0.1057** | -0.068 |
| SPARC i >= 60 & gas-rich (n 31) | +0.0171 | -0.0192 | +0.017 |

The 105 need **0.547 / 0.586 dex** to reach the -0.10 line; the record low is 0.647 / 0.686. The
G10a-quadrature bound used throughout is W3: injected rms over SPARC <= **0.0344 dex** =
sqrt(0.0660^2 - 0.0563^2). All are reproduced to the fourth decimal before any key is fitted.

---

## 2. What the brief's proxy list looks like on the register

* **specific SFR.** No SFR column exists in the committed Leisman+2017 Table 1 (27 columns:
  AGC, positions, cz, W50, e_W50, SdV, e_SdV, Dist, logMHI, e_logMHI, mug0, e_mug0, rh, e_rh,
  gMAG, e_gMAG, g-r, e_g-r, Ag, Ar, Set, links), in SPARC Lelli+2016 Table 1 (19 columns), or in
  any committed ALFALFA/SPARC table. RDU1's limits already state: *"NUV-r was not fetched."*
* **stellar age / colour.** The 105 carry dereddened g-r (Leisman g-r, Ag, Ar; 105/105):
  5/16/50/84/95 = -0.07 / 0.09 / **0.31** / 0.44 / 0.59. SPARC Table 1 has no optical colour; the
  RC3 (de Vaucouleurs+1991) B-VT table matches 87/153 SPARC rows and **7/17** faint rows, but B-V
  is not g-r. There is no common colour axis on the record, and a colour-colour conversion would
  be an assumption, not a committed measurement. (Inside the 105, g-r does not track the residual:
  RDU1 P6 partial rho +0.01, p > 0.49.)
* **t_dep = M_gas/SFR.** Needs SFR; absent for both samples.
* **HI asymmetry / concentration.** No resolved-HI morphology table exists. RDU1's limits: *"HI
  line asymmetry is not public for a100."* HRC1's 15 resolved HUD curves carry R_out and V, not
  morphology.
* **HI extent.** SPARC carries RHI and Reff (RHI/Reff 5/25/50/75/95 = 2.09 / 2.91 / **3.93** /
  5.82 / 11.01 all; 0.80 / 2.62 / **3.33** / 4.18 / 9.61 faint). The 105 have no HI radius:
  Leisman Table 1 has W50, SdV, rh (g-band half-light) and logMHI only; Haynes+2018 A100 also has
  no R_HI. One-sided, so no AUC.
* **environment / local density.** Both: the Carrick+2015 2M++ real-space cube at the galaxy
  position, and the committed `sparc_cosmicweb_match.csv` built with the same interpolator.
* **companion / merger indicator.** No close-pair, tidal-feature or HI-asymmetry catalogue on
  record for either sample.
* **gas fraction at accretion.** No measured proxy on the record; it would require an
  accretion-history model, not a column.

So the brief's list reduces, on the register, to **one testable proxy**. That is the lane's first
result, and it is a statement about the data inventory, not about the galaxies.

---

## 3. The one two-sample proxy: 2M++ environment

**Method.** The Carrick, Turnbull, Lavaux & Hudson (2015) 2M++ reconstructed density field:
257^3 cube, 4 Mpc/h Gaussian, Galactic-Cartesian Mpc/h, Local Group at cell [128,128,128], spacing
400/256 Mpc/h, h = 0.73; 1+delta at each galaxy's real-space position through the Galactic
coordinates. The interpolation is copied line for line from `prep_2026/a0_line/cosmicweb_match.py`.
The committed SPARC table is reproduced from the cube to **max |diff| = 5.0e-05** over the 148
SPARC rows that have both a position and a cube value.

**Coverage.** HUD **105/105** (Leisman RA/Dec and flow-model distance, 29-120 Mpc). SPARC
**148/153** all and **15/17** faint; the two faint rows with no committed environment are
**F571-8** and **F583-1**.

| sample | log10(1+delta) 5 / 25 / 50 / 75 / 95 pct | n |
|---|---|---|
| HUD 105 | -0.42 -0.16 **+0.11** +0.36 +0.64 | 105 |
| SPARC all | -0.20 +0.09 **+0.35** +0.60 +0.77 | 148 |
| SPARC faint q. | -0.04 +0.15 **+0.34** +0.42 +0.83 | 15 |

**Separation.** AUC of "is a 105" from log10(1+delta): **0.323** oriented (the 105 sit at *lower*
density), **0.677** folded. Against all SPARC: 0.330 / 0.670. KS p (105 vs faint) = **0.107**;
Mann-Whitney p = **0.027** — the rank difference is real, the discrimination is weak.
Median contrast: **-0.225 dex** = ratio **0.60** in 1+delta (HUD 1.30 against faint 2.18).
The missing-row bound — putting both unmeasured faint rows at the extreme — is **AUC 0.715**,
still below 0.8.

**The distance confound, stated plainly.** The 2M++ field is flux-limited and the samples are not
at the same distance: HUD median **80 Mpc** (29-120), SPARC faint median **7.5 Mpc** (1.0-53.3);
only **3/17** faint rows lie beyond 28 Mpc. A key on distance alone separates the samples at
**AUC 0.989**. Any proxy correlated with distance inherits a spurious AUC, and the distance-matched
control (SPARC rows with D >= 28 Mpc, n = 30) lowers the environment AUC to **0.602**. Distance is
not a formation variable — it is a selection coordinate, and the lookback gap 7 -> 80 Mpc is about
0.24 Gyr — and RDU1 already showed the raw HUD residual-distance correlation is +0.005 (the
partial -0.32 is a suppressor artefact). The environment contrast is therefore at best a
distant-vs-near comparison, not a formation-history measurement.

---

## 4. The key ceiling on the 2M++ key

**Form.** The G10C_KEY family, unchanged: `g_obs = g_bar [1 + S(u)(nu - 1)]`,
`S(u) = 1/(1+exp(+-p(u-u0)))`, `u = log10(1+delta)`, p >= 0, two parameters. `p -> infinity` is a
hard step, so the family contains every step a two-parameter key could draw. Both orientations are
searched; rows without a proxy keep S = 1 (the key gets the benefit of the doubt).

### 4a. Necessary condition, no functional form assumed

For monotone S the set {S <= 0.10} is a tail of the key, and the 105 median must rise 0.547 dex, so
at least 53/105 must lie in it. Exhaustive over both tails of the environment key:

| suppressed | minimum faint rows caught | minimum gas-rich rows caught |
|---|---|---|
| >= 53/105 | **4/17** | 7/31 |
| >= 84/105 | 11/17 | 21/31 |
| all 105/105 | 13/17 | 28/31 |

That is a property of the samples, not of S: a key that fixes the 105 must also move the faint
quartile.

**The frontier is transform-independent.** Any monotone key that suppresses 53 of the 105 catches
at least 4 of the 17 faint rows. At the faint quartile's median log10 nu = 0.75 a full suppression
moves a row by 0.75 dex; four such rows contribute 4 x 0.5625 = 2.25 dex^2 to the displaced
variance. The entire W3 budget is 153 x 0.0344^2 = **0.181 dex^2**. Even four rows at a *half*
suppression (~0.23 dex each) give 0.21 dex^2, over budget. The one nearly-Newtonian faint row
(NGC5005, log10 nu = 0.17) is the only cheap exception, and it is a single row. This is why the
W2+W3 ceiling is 0.048 dex, and it does not depend on the logistic form: the ordering of the two
samples sets the collateral.

### 4b. The ceiling of the family

| criterion | footing | max supply | fraction of target | at | SPARC faint | SPARC all | rms injected |
|---|---|---|---|---|---|---|---|
| W2 + W3 | canonical | **+0.048 dex** | **7.4 %** of 0.647 | p = 3, width 1.46 dex, u0 = -0.63 | -0.068 | +0.020 | 0.034 |
| W2 only | canonical | +0.266 dex | 41.2 % | p = 384, width **0.011 dex**, u0 = +0.05 | -0.068 | +0.030 | **0.285** |
| W2 + W3 | alt | **+0.052 dex** | **7.6 %** of 0.686 | p = 3, width 1.46 dex, u0 = -0.64 | -0.106 | -0.016 | 0.034 |
| W2 only | alt | +0.255 dex | 37.2 % | p = 384, width **0.011 dex**, u0 = +0.02 | -0.106 | -0.007 | **0.273** |

W2 = the four graded SPARC medians stay inside their record CIs; W3 = injected rms <= 0.0344 dex.
The W2-only optimum is a **step drawn through the sample**, 0.011 dex wide — 3 % of the 2M++
smoothing scale and far below any measurement error — and it injects 0.27-0.29 dex of rms into
SPARC, eight times the W3 line. The W2+W3 optimum is a broad, smooth transition that supplies
0.048 dex, one-tenth of the bar. **Neither reaches 0.5 dex.**

### 4c. What the number means

The environment key is not merely a weak classifier; it is a *broad* one (width 1.46 dex in the
only W2+W3 solution) applied to two samples whose medians differ by 0.225 dex. A transition wider
than the separation cannot suppress one sample and spare the other. The sharp solution that does
buy 0.27 dex is the same kind of object G10C_KEY found for `f_gas/Sigma_b`: a threshold tuned to
the residual, not a measurement of the key. And its rms of 0.285 dex is 4.3 times the G10a line.

### 4d. The sign is wrong for the theory's own EFE

The 105 need suppression and sit in **lower**-density regions (median 1+delta = 1.30 against 2.18).
An environment key would therefore have to suppress the boost in **voids** and leave it on in
denser regions. If environment entered through the framework's own EFE, the sign would be the
opposite: a stronger external field suppresses the internal boost, so the residual should be more
negative in denser environments.
This is not a gate; it is a physical objection to reading the only measured proxy as a formation
screen at all. An anti-EFE key would be a new environment dependence, not the one the theory
already carries.

---

## 5. The one-sided proxies

**Stellar colour.** The 105: dereddened g-r 5/16/50/84/95 = -0.07 / 0.09 / 0.31 / 0.44 / 0.59
(n = 105). SPARC faint: RC3 B-VT exists for 7/17 — IC2574 0.44, NGC5005 0.80, UGC00891 0.61,
UGC05764 0.53, UGC07559 0.34, UGC07577 0.50, UGC08837 0.43 (median 0.50) — but B-V is not g-r.
No common axis, so no AUC. There is not even a calibration bridge: the HUDs carry AGC numbers only
and RC3 has no AGC names, so no object on the register has both colours. Even if a conversion were
adopted, RDU1's within-HUD null (g-r partial rho +0.01) says the colour would have to do all its
work *between* the samples.

**HI extent.** SPARC RHI/Reff: all 2.09 / 2.91 / 3.93 / 5.82 / 11.01; faint 0.80 / 2.62 / 3.33 /
4.18 / 9.61. The 105 have no HI radius of any kind on the register. One-sided, no AUC. This is
the morphology proxy with the cleanest physical reading (unevolved, extended gas discs), and its
absence on the 105 side is the deciding gap (section 7).

---

## 6. What any future history key must deliver

A monotone key is a latent score. Model the two samples as equal-variance Gaussians with separation
`d = sqrt(2) Phi^-1(AUC)`; assign the within-sample latent ranks in the order most favourable to the
key (largest Newton-residual gain suppressed first, largest faint displacement spared); apply a
hard step (the p -> infinity limit of the lane's family) and maximise the 105 median subject to the
same W2 + W3. This is an **upper bound**: no two-parameter monotone key with that AUC can do better
on these samples.

| AUC | max supply canonical | fraction of 0.647 | max supply alt | fraction of 0.686 |
|---|---|---|---|---|
| 0.60 | +0.000 | 0 % | +0.000 | 0 % |
| 0.70 | +0.012 | 2.3 % | +0.014 | 2.4 % |
| 0.75 | +0.012 | 2.3 % | +0.014 | 2.4 % |
| **0.80** | **+0.026** | **4.7 %** | **+0.028** | **4.7 %** |
| 0.85 | +0.837 | >= 100 % | +0.876 | >= 100 % |
| 0.90 | +0.837 | >= 100 % | +0.876 | >= 100 % |
| 0.99 | +0.837 | >= 100 % | +0.876 | >= 100 % |

**Minimum AUC for 0.5 dex with W2 + W3: 0.8304** on both footings (the same value with the one
nearly-Newtonian faint row, NGC5005 at log10 nu = 0.17, blocked from being caught). The curve is a
step, not a slope, because the faint sample has only 17 rows: between AUC 0.80 and 0.83 the best
threshold still leaves the 105 median below the line, and at 0.83 the threshold first clears the
faint quartile while catching 53+ of the 105. The brief's AUC >= 0.8 bar is therefore **necessary
but not sufficient**: at AUC 0.80 the best possible key supplies 0.026 dex — 4.7 % of the target —
because the threshold that would catch 53 of the 105 also catches a second faint row, and a single
0.63-dex row already breaks W3. At AUC 0.80 only 46 of the 105 can be suppressed, and the median
does not flip.

The reason is the granularity of the faint quartile. A single faint row at full suppression moves
by log10(nu) (median 0.75 dex), which alone injects 0.75/sqrt(153) = **0.061 dex** of rms — 1.8
times W3. A single row may move at most 0.42 dex before W3 is broken. The faint quartile's only
nearly-Newtonian row (log10 nu = 0.17) is the one exception. **A measured key must therefore leave
essentially the entire faint quartile untouched while suppressing half the 105 — an AUC of order
0.83 in the best case, and higher once the key's within-sample ordering is not free and its
transition cannot be a 0.01-dex step.** The brief's 0.8 line is a floor, not a target.

---

## 7. Verdict, and what new data or re-measurement decides it

**No proxy passes.** The only history proxy the register carries for both samples fails on the AUC
bar (0.677), on the contrast (0.225 dex), and on the ceiling (0.048 dex = 7.4 % of the target). The
rest are not measurable at all without new data. The A4 door — the assumption that the key is
a local, instantaneous function of the fields — therefore **closes on the register's data**. It does
not close in nature; the record simply has no formation-history column on both sides.

The next deliverable is a new ontology or an independent re-measurement of the 105, not another
key. The measurements that would decide it, in order of cost:

1. **Same-band optical colour for the SPARC faint quartile.** SDSS g-r (or NUV-r) for the 17 rows;
   the 105 already have g-r. This is a query, not an observation. With both sides on one axis the
   colour AUC becomes computable; RDU1's within-HUD null says it must separate the samples, not
   the HUD residual.
2. **SFR for both samples** (H-alpha or UV+IR), giving sSFR and t_dep = M_gas/SFR. No committed
   SFR table exists for either sample on this register; this needs a measurement or a new
   committed table, not a re-fit.
3. **Resolved HI imaging of the 105** (R_HI, asymmetry, concentration). ALFALFA is a 3.3' x 3.8'
   single-dish survey; the HUDs are unresolved. This needs VLA/WSRT/MeerKAT follow-up of a
   representative subset, which is the expensive item and the one that would carry the most
   physical information.
4. **Stellar ages** from integrated spectra (MPA-JHU or equivalent) for both samples.
5. **Companion/merger indicators** — SDSS close-pair counts and tidal-feature flags for both.

**Decision rule for any of them.** Compute the AUC of "is a 105" against the 17-row faint quartile.
The class survives only if the AUC is at least ~0.83 in the best case (section 6), the key supplies
>= 0.5 dex with <= 2 parameters, the four SPARC medians stay inside their CIs, and the injected rms
stays at or below 0.0344 dex. Anything less is a no-go on the same terms as this lane.

### 7b. If a proxy had passed

For completeness: the action home a passing proxy would have had is NOGO2's formation-field class,
`tau_r dsigma/dt = -(sigma - sigma_eq(rho, Phi))`, `S = S(sigma)`, with `tau_r` between the
matter-stable limit (`tau_r -> 0`, already excluded by Thm 3) and the frozen-label limit
(`tau_r -> infinity`, the TVS1 open item). The key's two parameters would be the logistic `(u0, p)`
in a measured history variable. The first calculation that would kill it is NOGO2's contrast
requirement, in NOGO2's convention (`w` = 1/p, the e-folding scale): a key that must reach
S = 0.98/0.02 needs `Delta = 7.784 w` dex between the two classes; at w = 0.2 dex that is 1.56 dex,
and at w = 0.4 dex it is 3.1 dex. The second kill is the measurement floor: a transition narrower
than the key's own error is not a measurement (G10C_KEY section 5), and a broad transition cannot
separate samples whose medians differ by 0.2-0.3 dex.

**What would not help.** Another local key (G10C_KEY closed the <= 2-parameter family); the
inclination channel (G10C_BIAS, at most +0.030 dex); the velocity estimator (G10C_DISP, at most
+0.101 dex, biased the wrong way); a distance key, which has AUC 0.989 but is a selection
coordinate, not a formation variable — it would make the law depend on where the observer sits,
not on the galaxy.

---

## 8. Checks

| check | result |
|---|---|
| K1 | S = 1 is the identity: 105 median -0.6466 (baseline -0.6466), SPARC all -0.0031 (baseline -0.0031), rms 0.0e+00 |
| K2 | S = 0 on the 105 gives +0.1902, the committed Newton median |
| K3 | planted `S_need` on the 105 gives 0.0000 exactly |
| K4 | the same ceiling code on `f_gas` reproduces G10C_KEY's ceiling **-0.189 canonical / -0.216 alt** (independent implementation check) |
| K5 | the committed SPARC 2M++ table is reproduced from the cube to 5.0e-05 (probe P4) |
| M1 | `--mutate` (key forced to S = 1) collapses the ceiling to 0.000 dex and makes K3 fail as required (`histkey_MUTATE.out`, `numbers_MUTATE.json`) |
| M2 | the monotone frontier is an exhaustive search over both tails, not a sample |
| M3 | the ceiling search is over 21 values of p and 401 values of u0, two orientations, both footings |

---

## 9. Limits

* **The environment test is distance-confounded.** The HUDs sit at 29-120 Mpc (median 80), the
  faint quartile at 1-53 Mpc (median 7.5), and only 3/17 faint rows are beyond 28 Mpc. The 2M++
  field is flux-limited and 4 Mpc/h smoothed, and the HUD distances are flow-model, not primary.
  The matched-distance control (D >= 28 Mpc, n = 30) reads 0.602, weaker than the full-sample
  0.677. Read the environment number as an upper bound on any real formation contrast, not as a
  measurement of one.
* **The colour proxy is not on a common axis.** RC3 B-VT covers 7/17 faint rows and is a different
  band; no colour-colour conversion is on the register, and none is adopted here.
* **The binormal AUC requirement is a bound, not a measurement.** It assumes equal-variance
  Gaussians and free within-sample ordering of the key; a real measured key with 0.2-0.4 dex errors
  cannot draw the 0.01-dex step the bound uses, so the practical bar is higher than 0.83.
* **The samples' ν leverage is shared** (G10C_KEY: HUD median 6.73 against faint 5.60, transmission
  ratio 0.92), so any key that moves the 105 also moves the faint quartile by nearly as much unless
  it separates them almost perfectly. That structural fact is unchanged here.
* **Not blind.** G10C_KEY, G10C_BIAS, G10C_DISP, RDU1 and NOGO2's numbers were known. The choice
  of proxies and criteria is the brief's, fixed before the environment ceiling was computed.
* **Footings never pooled.** The alt SPARC CIs are not on record; the canonical bands are carried to
  the alt footing by the baseline offset, as in G10C_KEY.

G10c remains **FAILS / FAILS**. kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
