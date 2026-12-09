# G10C_FIRST (2026-12-09): the self-gravity band-pass on the record's 105 HUDs and SPARC

**Lane word: NO-GO AT THE RECORD'S RADIUS; the band-pass is convention-limited, not killed.
G10c stays FAILS.** At the committed radius (`R_out = 3 rh`, the g-band half-light radius, which
the brief calls "3 R_HI") no `(q1,q2,n)` gives the 105 ~0 and SPARC ~1 with the record's errors:
**0 of 53,361 grid points**, and the best 105 median the record's errors allow is **-0.566**
against the **-0.10** line. At the radius the brief's own q values imply (`3 R_HI` with
`R_HI ≈ 3.4-6 rh`, i.e. `R_out ≈ 10-18 rh`) the band-pass **passes**: AUC 0.998-1.000,
36-64 % of q-error draws satisfy all four words. The record carries no R_HI for the 105, so the
**radius convention, not the data, sets the verdict**; that is the first kill, and it cuts both
ways. The band-pass is a **phenomenological diagnostic**, not a derivation: `q1, q2, n` are not
derivable from the modulus mass, the 5.41 share and the action's scales, and `n` is not even
among the brief's four allowed constants.

TEST lane, not blind. Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED; not
theory closed. Footings canonical / alt, never pooled. No network. Every input is a committed
on-disk file read read-only.

Run: `python3 -B g10c_first.py` (~42 s; writes `numbers.json`, `g10c_first.out`, `q_table.csv`),
`python3 -B g10c_first.py --mutate` (plants the brief's `q_105 ~ 0.1`; the word must flip; exit 1),
`python3 -B g10c_first_derive.py` (~3 s; `derive.out`, `derive.json`), and
`cd fable_independent_2026/lean_2026 && lake env lean ../../deepseek_push/AGENTS_2026_12_09_WAVE7/G10C_FIRST/G10C_FIRST.lean`
(exit 0, 13 theorems, axioms clean). The mutant Lean file must exit 1.

---

## 0. The answer in one table

| quantity | record's radius (3 rh) | brief's radius (3 R_HI, R_HI ≈ 3.4-6 rh) |
|---|---|---|
| `q_105 = g_self/g_ext` | median **1.73** [0.71, 4.85], full range 0.33-6.55 | median 0.11-0.16 (k = 10-12) |
| `q_faint` (SPARC, n 17) | median **2.59** [1.14, 22.96] | same |
| AUC "is a 105" from q vs faint | **0.714** (0.652 [0.590, 0.710] with the row errors) | 0.998-1.000 |
| feasible `(q1,q2,n)` | **0** / 53,361 | 2,651-5,346 (k = 8-12) |
| best 105 median under W3 + SPARC CIs | **-0.566** (need ≥ -0.10) | 0.000 by construction |
| robustness to the q errors | — | 36 % (k=8), 57 % (k=10), 64 % (k=12) |
| word | **no-go** | central pass, 36-64 % robust |

The brief's trial values `(q1,q2,n) = (0.16, 4, 8)` evaluated at the record's own medians give
**S(1.73) = 0.9988** and **S(2.59) = 0.9702**: both samples get essentially the full boost. The
brief's illustrative numbers do not separate the two samples at the record's radius; they were
computed for a larger radius (section 5b).

G10c stays **FAILS / FAILS**. Nothing here changes a gate word.

---

## 1. Conventions, exactly as used

* **105.** `R_out = 3 * rh`, where `rh` is the Leisman+2017 g-band **half-light** radius (kpc):
  the committed chain's own number (UDP1 -> HIW1 -> G10C_KEY, `keydata.py` line 68,
  `Rout = 3 * rh`). The brief calls this "`3 R_HI`", but **the 105 carry no measured R_HI**
  (HISTKEY section 2: "The 105 have no HI radius"). `M_b = M_star + M_gas` (MLR 0.77,
  `1.33 x 10^logMHI`), point mass. `g_self = G M_b / R_out^2`; the median is
  **0.0259 a0 = 2.42e-12 m/s^2**, i.e. the record's own `y` (median `nu = 6.73`).
* **SPARC.** The outer three tabulated radii of the committed chain (UDP1/G10C_KEY), with
  `g_self = mean[(Vg|Vg| + 0.5 Vd^2 + 0.7 Vb^2)/R]` (the baryonic acceleration at those radii).
  The R_disk variant (the tabulated radius nearest `Rdisk`) is carried as a radius check.
* **g_ext = f_ext a0, f_ext = 0.015, bracket 0.010-0.020.** This is the record's field-galaxy
  value (EFR1 via EXTFIELD: "field galaxies are assigned 0.01-0.02 a0"; IC 1613's actual field
  0.013 / 0.012 a0). Both samples are field galaxies on the record. A common f_ext shift cannot
  change a rank AUC (K7), but it does move q relative to a fixed `q1`.
* **Covariant companion `q_T`.** `q_T = |d g_self/dR| / |d g_ext/dR|`, with the point-mass
  self-tidal `2 g_self/R` and the external curvature `g_ext/L_ext`, `L_ext = 4 Mpc/h =
  5479 kpc` -- the Gaussian smoothing length of the only external-field map on the record
  (Carrick+2015 2M++, the same 4 Mpc/h used by HISTKEY). Boundary conditions: spherical
  self-gravity, external field uniform across the galaxy with coherence `L_ext`. No absolute
  potential enters either q. The external tidal tensor from the 2M++ cube could replace the
  `g_ext/L_ext` model, but that would require adopting `(Omega_m, H0, bias)`, which this lane
  does not adopt.
* **The record's error budget.** Per-row errors `s` (0.27-0.30 dex), and W3 =
  `sqrt(0.0660^2 - 0.0563^2) = 0.0344 dex`, the G10a-quadrature line used by G10C_KEY, G10C_DISP
  and HISTKEY. The four words are: 105 median ≥ -0.10 (the FRZ1 row 47 line), and SPARC all /
  faint / gas-rich medians inside their record CIs, with the injected rms over SPARC ≤ W3.

## 2. q row by row

`q_table.csv` carries every row: `sample, name, R_kpc, M_b (or g_bar), g_self, g_ext/a0, q_E,
q_T, env_2mpp, env_class, D, nu, S_need, sigma_log10_q`. 105 HUD rows + 153 SPARC rows.

| sample | n | q 5 % | median | 95 % | min | max |
|---|---|---|---|---|---|---|
| HUD 105 | 105 | 0.71 | **1.73** | 4.85 | 0.33 | 6.55 |
| SPARC all | 153 | 1.59 | **4.70** | 36.34 | 0.68 | 114.3 |
| SPARC faint quartile | 17 | 1.14 | **2.59** | 22.96 | 0.77 | 95.5 |
| SPARC gas-rich (i≥60) | 31 | 1.00 | 2.65 | 5.36 | 0.68 | 7.27 |
| SPARC gas-rich faint | 23 | 0.82 | 2.45 | 5.49 | 0.68 | 7.27 |

Representative rows (full table in the CSV):

| sample | name | R [kpc] | g_self [m/s²] | q_E | q_T | env_2mpp | env_class | D [dex] |
|---|---|---|---|---|---|---|---|---|
| HUD | AGC 322019 | 11.70 | 1.0966e-12 | 0.781 | 732 | wall | isolated_field | -0.869 |
| HUD | AGC 113790 | 8.70 | 1.1522e-12 | 0.820 | 1034 | cluster | host_cluster | -0.795 |
| HUD | AGC 113949 | 10.20 | 2.2156e-12 | 1.578 | 1695 | void | isolated_field | -0.795 |
| HUD | AGC 249428 | 8.70 | 1.5534e-12 | 1.107 | 1394 | void | isolated_field | -0.696 |
| SPARC | CamB | 1.49 | 4.039e-12 | 2.877 | 21113 | wall | isolated_field | -0.522 |
| SPARC | D564-8 | 2.56 | 1.080e-12 | 0.769 | 3297 | wall | isolated_field | -0.167 |
| SPARC | DDO170 | 10.83 | 2.5415e-12 | 1.810 | 1831 | cluster | host_cluster | -0.179 |
| SPARC | UGCA444 | 2.55 | 2.774e-12 | 1.976 | 8491 | wall | satellite_LG | +0.000 |

**The number that matters.** The brief's table says the 105 outer gas has `q ~ 0.05-0.15`. At the
record's radius the computed median is **1.73**, and the brief's `q1 = 0.16` sits below it: at
the committed radius the 105 are **inside** the hypothesised window, not below it. The brief's q
values are recovered only at `k ≈ 10-18 rh` (`R_HI ≈ 3.4-6 rh`; SPARC's own RHI/Reff is 2.1-11,
median 3.9). This is not a small discrepancy; it is the whole answer, and section 5b maps it.

## 3. The band-pass: trial values, fit, residuals

**The trial values.** `q1 = 0.16, q2 = 4, n = 8` at the measured medians:
`S(1.73) = 0.99878`, `S(2.59) = 0.9702`; predicted medians **105 -0.613, faint -0.010**. Both
samples get the full boost. The trial band-pass separates nothing at the record's radius.

**The fit (phenomenological diagnostic).** Grid: `q1` 0.02-300 (80 points), `q2` 0.6-3000 (80),
`n in {1,2,3,4,6,8,12,16,24,32,48}`; after the `q2 > 1.05 q1` condition, 53,361 points.
Conditions: 105 median ≥ -0.10, the three SPARC medians inside their CIs, rms over SPARC ≤ W3.

* **Feasible points: 0.**
* **Best loss** (sum of squared sample medians): `q1 = 2.041, q2 = 311.8, n = 32` →
  105 **+0.011**, faint **-0.013**, gas-rich **+0.097** (outside its +0.084 CI), all **+0.017**,
  rms **0.281 dex** (8.2x W3). It hits the two headline medians and fails the record's errors.
* **Best 105 median with W3 and the three CIs held: -0.566** at `q1 = 0.291, q2 = 1266, n = 1`
  (faint -0.030, gas +0.064, all +0.025, rms 0.0344). Short of the line by **0.47 dex**.

Fit residuals at the best-loss point (per-row `D_pred = D + log10[nu/(1+S(nu-1))]`):

| sample | median | rms | n |
|---|---|---|---|
| HUD 105 | +0.011 | 0.499 | 105 |
| SPARC all | +0.017 | 0.312 | 153 |
| SPARC faint quartile | -0.013 | 0.415 | 17 |
| SPARC gas-rich | +0.097 | 0.464 | 31 |

**Three parameters, two words (`g10c_first_derive.py` D4).** Fix `q2` above the largest q (there
it is unconstrained: any `q2 > max q` gives identical rows) and solve `q1` to put the 105 median
exactly on zero. Every n has a solution:

| n | q1 | 105 | faint | gas-rich | all | rms | faint in CI |
|---|---|---|---|---|---|---|---|
| 1 | 13.47 | 0.000 | +0.420 | +0.514 | +0.356 | 0.403 | no |
| 4 | 3.257 | 0.000 | +0.316 | +0.363 | +0.121 | 0.314 | no |
| 8 | 2.381 | 0.000 | +0.073 | +0.151 | +0.036 | 0.273 | no |
| 12 | 2.176 | 0.000 | +0.035 | +0.101 | +0.023 | 0.267 | no |
| 16 | 2.115 | 0.000 | -0.004 | +0.098 | +0.018 | 0.270 | yes |
| 32 | 2.035 | 0.000 | -0.013 | +0.097 | +0.017 | 0.280 | yes |

Only `n ≥ 16` meets the faint word, and there the gas-rich CI (+0.084) and W3 (0.0344) fail. The
three-parameter fit to the two headline words is a **one-parameter family** (and q2 is not even
identified); it is not a measurement. This is the addendum's point, quantified.

## 4. The AUC and the parameter-free frontier

AUC of "this object is a 105" from q, oriented as the band-pass needs it
(`P(q_105 < q_SPARC)`; G10C_KEY's pair-count estimator, checked against scipy's Mann-Whitney
in K3):

| against | oriented AUC | folded |
|---|---|---|
| SPARC all | 0.858 | 0.858 |
| SPARC faint quartile (the binding sample) | **0.714** | 0.714 |
| SPARC gas-rich | 0.701 | 0.701 |
| q_T vs faint | 0.784 | — |

With the row q errors (105: 0.234 dex median; SPARC: 0.335 dex) the faint AUC is
**0.652 [0.590, 0.710] (16-84)**. HISTKEY's binormal bound requires **AUC ≥ 0.83** for a 0.5-dex
move at W3; 0.714 is below it, and 0.652 is far below.

The parameter-free necessary condition (the `n -> infinity` limit of any band-pass, exhaustive
over windows):

| window condition | max 105 suppressed | need |
|---|---|---|
| all 17 faint inside | **11/105** | 53/105 |
| 16/17 faint inside | **37/105** | 53/105 |
| 15/17 faint inside | 54/105 | 53/105 |
| q_T, all 17 faint inside | **37/105** | 53/105 |

The 15/17 row crosses 53 only by moving **two** faint rows; two full suppressions at the faint
median `log10 nu = 0.75` inject `sqrt(2 x 0.75^2 / 153) = 0.086 dex` rms, **2.5x W3**. So even the
parameter-free frontier forbids the flip at the record's radius.

## 5. The first kill: the q errors and the R_out convention

### 5a. The q errors

`sigma(log10 q)`: 105 median **0.234 dex** (5-95: 0.205-0.327), from MLR 0.30, the photometric
`0.4 e_gMAG`, `e_rh` (q ∝ R^-2), `e_logMHI`, and the g_ext bracket 0.15; SPARC **0.335 dex**
(M/L 0.30 + g_ext 0.15). The 105-vs-faint median separation in q is 0.18 dex; the errors are
larger than the separation, and the AUC collapses from 0.714 to 0.652.

### 5b. The R_out convention: the decisive kill

`q ∝ R_out^-2`. Re-running the whole scan at `R_out = k rh` (the base is k=3):

| k | q_105 median | AUC | feasible | canonical q1 | faint | rms | MC pass |
|---|---|---|---|---|---|---|---|
| 1 | 15.56 | 0.070 | 0 | 18.32 | +0.654 | 0.631 | 0.00 |
| 2 | 3.89 | 0.360 | 0 | 4.579 | +0.654 | 0.516 | 0.00 |
| **3 (record)** | **1.73** | **0.714** | **0** | 2.035 | -0.013 | 0.280 | **0.00** |
| 5 | 0.622 | 0.965 | 38 | 0.733 | -0.068 | 0.059 | 0.00 |
| 6 | 0.432 | 0.987 | 925 | 0.509 | -0.068 | 0.000 | **0.05** |
| 8 | 0.243 | 0.998 | 2,651 | 0.286 | -0.068 | 0.000 | **0.36** |
| 10 | 0.156 | 1.000 | 4,155 | 0.183 | -0.068 | 0.000 | **0.57** |
| 12 | 0.108 | 1.000 | 5,346 | 0.127 | -0.068 | 0.000 | **0.64** |

(The canonical fit puts `q2 = 10^6`, no upper edge, and bisects `q1` to zero the 105 median; the
MC pass is the fraction of 800 q-error draws satisfying all four words.)

**The verdict is set by k.** At k=1-3 no fit exists and the best 105 median is -0.56 or below.
From k=5 feasible points appear; the AUC passes 0.83 and the central fit is clean. The
robustness grows with k: 5 % at k=6, 36 % at k=8, 57 % at k=10, 64 % at k=12.

**Which k does the brief mean?** The brief's `q_105 = 0.05-0.15` is the `k ≈ 10-18` value.
"3 R_HI" with `R_HI ≈ 3.4-6 rh` gives k = 10-18; SPARC's own `RHI/Reff` is 2.1-11 (median 3.9),
so an HI radius 3-4 times the optical half-light radius is the normal case. The committed chain's
number is `3 rh`, not `3 R_HI`, and the 105 have no measured R_HI on the record. **The band-pass
is therefore not killed by the data and not confirmed by them: the decisive number is a radius
the record does not have.** G10c cannot be moved by this lane either way.

### 5c. The SPARC radius variant

`g_bar` at the tabulated radius nearest Rdisk: AUC **0.820** (vs 0.714 at the outer radii),
feasible 0, best 105 median -0.349. The SPARC radius choice is a modest lever (0.1 in AUC); the
105's R_out is the decisive one.

### 5d. The alt footing

Alt a0 = 1.1312035e-10 m/s^2, CIs shifted by each sample's alt-minus-canonical baseline
(G10C_KEY's `band()` convention, since the record prints no alt CIs): **feasible 0**, best 105
median **-0.609**, best-loss point `q1 = 2.041, q2 = 21.05, n = 32` → 105 -0.003, faint -0.050,
gas +0.061, all -0.002, rms 0.306. The alt footing reads the same no-go at the record's radius;
no footing is pooled.

## 6. The covariant companion q_T

`q_T = |d g_self/dR| / |d g_ext/dR|` (section 1). 105 median **2215** [515, 7383]; SPARC all 3987
[776, 44150]; faint **4908** [1768, 36534]; gas-rich 4798 [1273, 17589]. AUC vs faint **0.784**;
vs all 0.710. The parameter-free window with all 17 faint inside suppresses at most **37/105**
(need 53). So the tidal/curvature definition improves the separation (0.714 -> 0.784) but does
not reach the 0.83 bar, and its window count fails the same necessity. It does not rescue the
band-pass at the record's radius.

## 7. The free-parameter audit: is the band-pass derived?

**No.** `g10c_first_derive.py` D5. The committed action scales are the modulus mass
`m = 1e-22 eV` (SYNTH2's xi = 25 pc, c_s = 30-100 km/s; CMB cold-sector premise `m >= 1.06e-24 eV`,
forest rung 3.34e-23 eV), the charge share 5.41, and `a0`. The dimensionless combinations they can
form:

| m [eV] | lambda_m [m] | a0 lambda/c² | 5.41 a0 lambda/c² | sqrt(a0 lambda)/c |
|---|---|---|---|---|
| 1e-22 | 1.97e15 | 2.06e-12 | 1.11e-11 | 1.43e-6 |
| 1.06e-24 | 1.86e17 | 1.94e-10 | 1.05e-9 | 1.39e-5 |
| 3.34e-23 | 5.91e15 | 6.15e-12 | 3.33e-11 | 2.48e-6 |
| 1e-21 | 1.97e14 | 2.06e-13 | 1.11e-12 | 4.53e-7 |

These are **1e-12 to 1e-6**, three to eleven orders below `q1 ~ 0.16` and `q2 ~ 4`. Reaching 0.16
or 4 needs a coefficient of 1e9-1e11 multiplying the natural ratio -- a new coupling, not the
modulus mass. A single mass scale gives **one** edge; a band-pass needs two, and q2 would have to
come from the charge share or the nonlinear self-stress, for which no committed map exists. `n` has
no committed origin at all. Under the brief's own allowance `(5.41, the modulus mass, q1, q2)`,
**n is not even among the four**. The band-pass is a **3-parameter phenomenological diagnostic**,
not a derivation and not a resolution. This lane's no-go is a no-go on the diagnostic.

`g10c_first_derive.py` D1-D3 proves the arithmetic exactly (sympy): the difference identity, the
monotonicity, the equal-height edges `S(q1) = S(q2) = (1/2) q2^n/(q1^n+q2^n)`, the peak at
`q = sqrt(q1 q2)` with `S_max = (1+sqrt(q1/q2)^{n})^{-2}`, the suppression bounds
(`9u < a => S < 1/10`, `9b < u => S < 1/10`), and the exact brief-trial values
`S(173/100) = 0.998777`, `S(259/100) = 0.970029`.

## 8. Environment class per row, for EFE_MATCH

Every row carries `env_2mpp` (the committed 2M++ class: void `1+delta < 1`, wall
`1 <= 1+delta < 4`, cluster `>= 4`; the same thresholds as `prep_2026/a0_line/cosmicweb_match.py`)
and a mapped `env_class`:

* `isolated_field` = 2M++ void or wall, and no Local-Group membership;
* `host_cluster` = 2M++ `1+delta >= 4` (a density node -- **not** a bound-membership flag);
* `satellite_LG` = `D < 1.5 Mpc` (NGC 3109 at 1.33 Mpc, UGCA 444 at 0.98 Mpc);
* `unclassified` = no committed position/density.

| sample | isolated_field | host_cluster | satellite_LG | unclassified |
|---|---|---|---|---|
| 105 HUDs | 97 | 8 | 0 | 0 |
| SPARC all (153) | 109 | 37 | 2 | 5 |
| SPARC faint quartile (17) | 11 | 3 | 1 | 2 |

Caveats stated for the EFE_MATCH lane: the 2M++ field is a **luminosity-weighted galaxy contrast**
smoothed on 4 Mpc/h and flux-limited; the HUDs sit at 29-120 Mpc, where the tag is a coarse
density class. The 8 HUD "cluster" tags are density nodes, not satellites. The record has no group
catalogue, so `host_cluster` cannot be read as bound membership. Within the faint quartile the
environment is not separating: 11 of 17 are `isolated_field`, like the 105.

## 9. Checks and the Lean certificate

| check | result |
|---|---|
| K0 | baselines reproduced: 105 -0.6466 (the committed HIW1 table is 4-decimal, so 3e-5 from the quoted -0.6466312), SPARC all -0.0030977, faint -0.0684583 to 1e-12 |
| K1 | `S(q1) = S(q2) = 0.500000`, `S(sqrt(q1 q2)) = 0.999994880` -- the closed forms |
| K2 | the difference identity `T(v)-T(u) = b(v-u)(ab-uv)/denom`, residual 6.9e-17 |
| K3 | AUC: pair-count 0.7137 vs scipy Mann-Whitney 0.7137 |
| K4 | vectorized grid vs direct evaluation at the best point, 1e-12 |
| K5 | the brief's trial gives S(105)=0.99878, S(faint)=0.9702 |
| K6 | the sharp (n -> infinity) limit reproduces the window count 11 |
| K7 | AUC at g_ext = 0.010 and 0.020 identical (0.7137): a common shift cannot change a rank |
| MUTATE | q_105 multiplied by 0.05 -> 6,140 feasible points, best 105 +0.190, exit 1 (the word flips) |

**Lean** (`G10C_FIRST.lean`, compiled with `lake env lean` in `fable_independent_2026/lean_2026`,
Lean 4.34/Mathlib, exit 0): 13 theorems, zero proof-term sorry, axioms
`{propext, Classical.choice, Quot.sound}`. It proves `0 < T < 1`; the exact difference identity;
strict monotonicity below `sqrt(ab)` and strict anti-monotonicity above it; the equal-height edges
`T(a) = T(b) = b/(2(a+b))`; the low- and high-tail suppression bounds; and the concrete refutation
of the brief's trial values at the record's medians (`T(0.16^8, 4^8, 1.73^8) > 99/100`,
`T(..., 2.59^8) > 9/10`). `G10C_FIRST_MUTATE.lean` moves q1 to 2 (above the 105 median) and the
same claim fails (`unsolved goals ⊢ False`, exit 1). The Lean file certifies the **arithmetic**;
the q values are copied inputs, not proved.

## 10. What is proven, assumed, and not covered

**Proven on committed inputs (by the run):** the per-row q and q_T; the AUC and its error
degradation; the zero feasible points at the record's radius and the best 105 median -0.566; the
window frontier (11 / 37 / 54); the k table and its 36-64 % robustness at k=8-12; the exact-fit
family; the q error budget; the environment table.

**Assumed:**
* `R_out = 3 rh` for the 105 is the committed chain's convention; the brief's "3 R_HI" is not a
  measured radius. This is the lane's first kill and it is stated, not hidden.
* `g_ext = 0.015 a0` (0.010-0.020) for every field row; no per-row external-field measurement
  exists on the record.
* M_b = M_star + M_gas with MLR 0.77 and the 1.33 helium factor; point-mass self-gravity at
  `R_out` (no enclosed-mass profile).
* The SPARC g_bar is the committed decomposition `Vg|Vg| + 0.5 Vd^2 + 0.7 Vb^2`, with its
  M/L systematic carried as 0.30 dex in the q error.
* `L_ext = 4 Mpc/h` for q_T: the 2M++ smoothing, the record's only external-field map.

**Not covered:**
* No new data and no network. The decisive measurement is an **R_HI (or resolved HI extent) for
  the 105**: it would fix `R_out` and with it the band-pass verdict. Until then the lane cannot
  pass or kill the hypothesis at the brief's own convention.
* No derivation of q1, q2, n from the action; that is why the band-pass is labelled a diagnostic.
* The 2M++ tidal tensor as an alternative external curvature (would need `(Omega_m, H0, bias)`).
* No re-grade of G10c; no gate word changes. kappa = 1/2 and 5.41 remain FITTED. Footings never
  pooled.

## 11. Files

`g10c_first.py`, `g10c_first.out`, `run_main.log`, `numbers.json`, `q_table.csv`;
`g10c_first_MUTATE.out`, `run_mutate.log`, `numbers_MUTATE.json`, `q_table_MUTATE.csv`;
`g10c_first_derive.py`, `derive.out`, `run_derive.log`, `derive.json`;
`G10C_FIRST.lean`, `G10C_FIRST_lean.out`, `G10C_FIRST_MUTATE.lean`,
`G10C_FIRST_MUTATE_lean.out`; this `REPORT.md`.

G10c remains **FAILS / FAILS**. The band-pass is **not killed and not resolved**: at the record's
radius it is a no-go, at the brief's radius it passes, and the record does not measure the radius.
Adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
