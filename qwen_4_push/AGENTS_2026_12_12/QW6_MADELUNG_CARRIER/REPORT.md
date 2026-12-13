# QW6_MADELUNG_CARRIER · REPORT

**Lane QW6_MADELUNG_CARRIER (neon #1), qwen_4_push wave 2026-12-12.** Frozen criteria `FROZEN_CRITERIA.md`, commit
**`912110c16f`**, committed alone before any script, number, result JSON or capture existed in this folder. Runs:
`python3 -B scripts/n1_mapping.py` (T1), `python3 -B scripts/n1_bbn.py` (T2), `python3 -B scripts/mw2d_n1.py` (T3,
394.2 s), `python3 -B scripts/sparc_hud_n1.py` (T4); controls `python3 -B twins/controls/check_n1.py`; twins
`python3 -B twins/run_twins.py`. Branch main; pathspec-only commits; `_scratch` untracked. Read-only refs, no network.
Footings never pooled. `kappa = 1/2`, the share `5.41` and `L*` are FITTED. Adopts nothing; changes no gate word.

## 1 · Verdict

**NO-GO.** The amplitude-weighted Madelung stiffness `mu_eff^2 = mu0^2 (rho_c/rho_*)` is BBN-safe (T2 passes with 15.7
orders of margin) but it does **not** restore Milky Way admissibility, does **not** keep `K_z`, and does **not** lift the
HUDs. The frozen kill fired: **`q_rho` = 0.0932 (canonical) / 0.0895 (alt)** against the kill `< 0.70` — worse than the
constant-`mu` baseline it was meant to rescue (0.6682 / 0.6640). The four tests:

| test | numbers (both footings, never pooled) | word |
|---|---|---|
| **T1** mapping + OSP2 | Madelung identity literal 0; `mu_eff^2 = 4 rho_c/ell^2`; `p = 3/2` exact; **the record's 1D `F[C,Q]` degenerates under the weighting** (kinetic term `= rho_t C_x/2 eta0^2`, a total derivative; EL `= -W'(p)` => `p = 0`, `rho_c = rho_b`); OSP2 overlap on `rho_c` NOT CLOSED (4.645 dex gap) but the well bounds violated by **5.41 / 4.56 decades** | PASS (gates) / **REFUTED as a deformation of the record's F[C,Q]** |
| **T2** BBN | `R(3e8) = 2.480615e-18` (N-a) / `1.056874e-12` (N-b) against `R_max = 0.01342425192100937`; all three anchors pass; `Delta N_eff = R` | **PASS** |
| **T3** MW 2D | `q_rho` **0.0932 / 0.0895** (kill); `V_c(R0)` 214.4 / 219.4 km/s (in band); `K_z(R0,1.1)` **90.96 / 95.32** Msun/pc^2 (**11.16 / 13.14 errors**); `\|p\|max` 12.667 at `mu_eff = mu0` (kill K1, N-b), and `\|p\| < 1` needs `mu_eff >= 30 mu0` while `q_rho >= 0.70` needs `<= 0.75 mu0` | **NO-GO** (K1 N-b, K3 both) |
| **T4** SPARC + HUD | SPARC shift **-1.197e-3 / -3.108e-3** dex against the law's margin 0.0097 / 0.0100 (PASS: N1 is invisible in SPARC); HUD upper-endpoint shift **+0.0000** (N-a) / **+0.5169 / +0.5460** (N-b only, where the MW dies) | **PARTIAL** (SPARC PASS, HUD FAIL on the primary reading) |

**The one-sentence reason.** `mu_eff^2 ∝ rho_c` gives a stiffness ~1160x `mu0` at the solar-circle carrier density, so the
2D carrier stops smoothing and returns the exact flattened phantom (`q_rho → 0.09`, `K_z → 91`); at the calibration where
the carrier really smooths (`N-b`) the positive feedback `rho_c ↑ => mu_eff ↑ => rho_c ↑` has no converging Picard fixed
point, and the MW's own four demands (`|p|<1`, `V_c`, `q_rho`, `K_z`) span a factor **40** in `mu_eff` at one density —
which no function of `rho_c` alone can deliver.

## 2 · T1 · the mapping, exact (capture `N1_T1_MAPPING.out`)

### 2.1 The identity and the map (T1a, T1a')

    psi = sqrt(rho_c) e^{i theta}  =>  |grad psi|^2 - [ (grad rho)^2/(4 rho) + rho (grad theta)^2 ] = 0   (literal sympy zero)

Matching the amplitude term to the record's kinetic coefficient `1/(2 mu^2)`:
`1/(2 mu_eff^2) = ell_Q^2/(8 rho_c)` => **`mu_eff^2 = 4 rho_c/ell_Q^2`** (sympy: `mu = 2 sqrt(rho_*)/ell`). With the
K-normalised clock stiffness `f(q) = mu^2 (q-1)^2/(2K)` the map is `mu_eff^2 = 4 rho_c/(K ell_Q^2)`; the identification
`ell_Q^2 := 4 rho_*/(K mu0^2)` is one normalisation convention (ONE new scale `rho_*`, `K` already FITTED) and gives
`mu_eff^2 = mu0^2 (rho_c/rho_*)`.

`p = 3/2` is **derived**, not fitted: `rho_c(a) = rho_c0 a^-3` exactly (the dark charge is dust) and
`mu_eff^2/mu0^2 = rho_c/rho_c0 = a^-3` => `mu_eff = mu0 a^(-3/2)` => **`p = 3/2`**; the Epoch stiff-term exponent becomes
`n = -6 + 2p = -3` (dust, not stiff). `W(p)` and `a0` carry no `rho_c` and are untouched by construction.

### 2.2 The record's own functional does not admit the weight (T1b) — the decisive algebra

The record's frozen 1D functional is
`F = int [ C_x^2/(2 eta^2 x^2) + x^2 W(p) ] dx`, `p = (Q-C)/x^2`, with the (N3) density `rho_c = C_x M/(4 pi x^2 r_M^3)`.
Under `eta^2 -> eta_eff^2 = eta0^2 (rho_c/rho_*) = eta0^2 C_x/(x^2 rho_t)` the kinetic term collapses:

    C_x^2/(2 eta_eff^2 x^2) = rho_t C_x/(2 eta0^2)      (linear in C_x: a total derivative)

and the Euler-Lagrange residual becomes **exactly `-W'(p)`** (sympy: `EL = -Subs(W', p)`). Stationarity therefore forces
`W'(p) = 0`, i.e. **`p = 0`, `C = Q`, and by (N3) `rho_c = rho_b`** — no dark mass at all. The 3D N1 functional does not
degenerate (`|grad rho|^2/rho` is not a total derivative in 3D), but the record defines `F[C,Q]` only in 1D spherical
symmetry, so **the substitution has no arena inside the record**. Word: the claim "N1 is the record's `F[C,Q]` with
`mu -> mu_eff`" is **REFUTED**; N1 is a new 3D theory the record does not contain. Its 2D low-pass reading is graded as
a reading only (T3), exactly as N3's M1 was.

### 2.3 OSP2 non-overlap applied to `rho_c` (T1c)

OSP2 closes stiffness keys that are functions of `rho_b` and `(rho_b, n)`. N1 keys on `rho_c`, so the same interval test
was re-run on that variable (sites as OSP2 lists them; the well values from the record's law phantom at 1 kpc):

| site | bound (per Mpc) | `rho_c` [kg/m^3] | `rho_c/rho_c0` | `mu_eff`(N1) [per Mpc] | vs bound |
|---|---|---|---|---|---|
| forest z=2 | >= 17.02 | 6.1336e-26 | 2.70e1 | 1.0288e3 | PASS |
| forest z=3 | >= 17.02 | 1.4539e-25 | 6.40e1 | 1.5840e3 | PASS |
| z 3400 | >= 198.25 | 8.9366e-17 | 3.93e10 | 3.9271e7 | PASS |
| BBN 0.1 MeV | >= 8.89e6 | 1.7562e-1 | 7.73e25 | 1.7409e15 | PASS |
| KiDS well 1e10, r=1 kpc | <= 1.00 | 6.4224e-21 | 2.83e6 | 3.3292e5 | **FAIL** |
| KiDS well 1e11 | <= 1.00 | 7.1384e-21 | 3.14e6 | 3.5099e5 | **FAIL** |
| KiDS well 1e12 | <= 1.00 | 7.2239e-21 | 3.18e6 | 3.5308e5 | **FAIL** |
| SPARC well 1e9 | <= 7.08 | 3.7680e-21 | 1.66e6 | 2.5500e5 | **FAIL** |
| SPARC well 1e10 | <= 7.08 | 6.4224e-21 | 2.83e6 | 3.3292e5 | **FAIL** |
| SPARC well 1e11 | <= 7.08 | 7.1384e-21 | 3.14e6 | 3.5099e5 | **FAIL** |

The forest `rho_c` interval `[6.1336e-26, 1.4539e-25]` and the KiDS-well interval `[6.4224e-21, 7.2239e-21]` are
**4.645 dex apart**: the key's values at the two site classes do not overlap, so **N1 is OUTSIDE OSP2's overlap closure**
(kill K5 does not fire). But the same table read as bounds shows N1 is not *outside the physics*: at the well sites the
key demands `3.3e5 – 3.5e5` per Mpc against OSP2's `<= 1.00 / <= 7.08`, a **5.41 / 4.56 decade** violation. The record's
constant `mu0 = 198/Mpc` already violates the KiDS bound by 2.30 decades; N1 makes the well-side violation **3.11
decades worse**. N1 escapes OSP2's class and inherits (worsens) the one-stiffness problem: it is the same statement as
T1b, in numbers — at galactic carrier densities the amplitude weighting switches the carrier off.

### 2.4 The core exponent (T1d)

`mu_eff ∝ rho_c^(p/3)`, `R_core = pi/mu_eff ∝ rho_c^(-p/3)`, `P_eff = K rho^2/(2 mu_eff^2) ∝ rho^(2-2p/3)` (isothermal for
`p = 3/2`), `lambda_J ∝ rho_c^(-p/3)`. So **`p = 3/2` gives `rho_c^(-1/2)`** for both `R_core` and `lambda_J`. The lane
brief's `rho_c^(-1/4)` requires `p = 3/4` (`mu_eff^2 ∝ rho_c^(1/2)`, a `|psi|` weight, not `|psi|^2`); that branch
**passes BBN** (`R(3e8) = 1.288965e-5`, T2) but it is not the canonical Madelung weight and is not adopted (DEPARTURES D1).

## 3 · T2 · BBN with `mu_eff(a) = mu0 a^(-3/2)` (capture `N1_T2_BBN.out`)

The Epoch stiff term is `2K rho_stiff = (K D/(c mu))^2 a^-6` (audited, `PROVED MODULO` the c-restoration). With
`mu -> mu_eff(a)` the coefficient becomes `(K D/(c mu0))^2 (rho_*/rho_c0) a^-3`: the `a^-6` becomes the dust `a^-3` and
`R(z) = R_0 (1+z)^(2-2p) = R_0 (rho_*/rho_c0) (1+z)^-1`. Control C3: the identity holds to < 1e-30 relative on
`z in [0, 3e8]`.

The p-ladder at the three frozen anchors (`R_max`: 0.01342425192100937 / 0.01627906976744186 / 0.01627906976744186):

| `p` | `n = -6+2p` | `R(3e8)` | `R(1MeV)` | `R(D)` | word |
|---|---|---|---|---|---|
| 0 (constant `mu`) | -6 | 6.697661e7 | 1.347550e10 | 6.591770e7 | **FAIL (K6)** |
| 3/4 (the `-1/4` core) | -4.5 | 1.288965e-5 | 4.854524e-5 | 1.283840e-5 | PASS |
| 1 | -4 | 7.441845e-10 | 7.441845e-10 | 7.441845e-10 | PASS |
| **3/2 (N1)** | **-3** | **2.480615e-18** | **1.748834e-19** | **2.500460e-18** | **PASS** |

The two frozen readings of `rho_*`, printed separately and never pooled:

| reading | `rho_*/rho_c0` | `R(3e8)` | `R(1MeV)` | word |
|---|---|---|---|---|
| N-a `rho_* = rho_c0` (primary, no new scale) | 1 | **2.480615e-18** | 1.748834e-19 | **PASS** |
| N-b `rho_* = rho_c(R_sun)` (diagnostic) | 4.2605e5 | 1.056874e-12 | 7.450965e-14 | PASS |

Epoch table at `p = 3/2`: `z_eq` 2.172699e-13, `z_rec` 6.825250e-13, 1 MeV 1.748834e-19, D bottleneck 2.500460e-18,
`z = 3e8` 2.480615e-18 — every row below 0.1. **Both footings give bit-identical columns** (the stiff term carries no
`a0`): an identity, printed in both, never averaged.

Two honest consequences. (i) The `a^-3` scaling makes `R` **decrease** with `z`, so **every** `rho_*` normalization is
BBN-safe: the binding constraint is the `z = 0` row (`R(0) = R_0 rho_*/rho_c0 <= R_max`), `rho_*/rho_c0 <= 1.8e7`
(the `z = 3e8` row alone would allow 5.4117e15), and BBN does **not** pin the one constant. (ii) N1's contribution
to BBN is therefore the *derivation* of `p = 3/2`, not a rescue: the Epoch lane already showed any `p >= 0.6189` passes,
and the constant-`mu` blow-up `6.697661e7` (`4.99e9x` the floor) is untouched by anything N1 does to the galaxies.

## 4 · T3 · the Milky Way 2D re-test (capture `N1_T3_MW.out`, 525.7 s)

### 4.1 The constant-mu baseline COMPILES (control C0c)

The lane's M1 pipeline reproduces the committed `QW6_G16_AXI2D` numbers **bit-identically** (deviation 0.00e+00 on every
entry): `q_rho` 0.6682 / 0.6640, `K_z(R0,1.1)` 68.68 / 69.63 Msun/pc^2, `V_c(R0)` 196.5 / 199.1 km/s. The strict 1D
control reproduces `|p| >= 1` inside **2.267 kpc**, `|p|max = 12.667` (control C0b).

### 4.2 The two readings, both footings

| reading | `mu_eff/mu0` at `(R_sun,0)` | `lambda_eff` [kpc] | `q_rho` | `V_c(R0)` [km/s] | `K_z(R0,1.1)` | errors | `M(<80)` | `A*` |
|---|---|---|---|---|---|---|---|---|
| **N-a** canonical | 1161.3 | 0.0043 | **0.0932** | 214.4 | **90.96** | **11.16** | 5.720e11 (-1.27σ) | 1.1345 |
| **N-a** alt | 1254.4 | 0.0040 | **0.0895** | 219.4 | **95.32** | **13.14** | 6.252e11 (-0.21σ) | 1.0449 |
| **N-b** canonical (snapshot) | 1.000 (by construction) | 5.05 | **0.3141** | 216.2 | **82.08** | **7.13** | — | — |
| **N-b** alt (snapshot) | 1.000 | 5.05 | **0.2789** | 221.9 | **86.84** | **9.29** | — | — |
| constant `mu0` (baseline) | 1.000 | 5.05 | 0.6682 / 0.6640 | 196.5 / 199.1 | 68.68 / 69.63 | 1.04 / 1.47 | 5.668 / 6.195 | 1.1904 / 1.0974 |

At `N-a` the stiffness is ~1160x `mu0` and `lambda_eff` is 4 pc — **9x below the vertical grid cell** (dz = 0.0373 kpc):
the carrier is a pointwise map `rho_c = rho_ph`, i.e. it returns the **exact flattened phantom**. That is why `q_rho`
falls back to 0.093 (the exact field reads 0.0762) and `K_z` rises to 91 (the exact field reads 90.0 / 92.39). The 2D
Picard iteration does not reach the frozen 1e-6 tolerance here (final relative change 2.92e-2 / 2.98e-2 after 40
iterations; DEPARTURES D4); the 1D spherical scheme does converge, and the bracket `rho_c = rho_ph` is what it
returns. **K7 is not claimed.**

At `N-b` the law is calibrated at the solar circle (`rho_* = 1.4297e7 / 1.7695e7 Msun/kpc^3 = 4.261e5 / 5.273e5 rho_c0`)
and delivers an inner boost of only **1.98 / 2.01x** at 2.3 kpc. **The `N-b` outer self-consistency does not converge**:
the map `rho_* -> rho_c(R_sun; rho_*)` oscillates (the independent verification's damped run jumps `5.62e7 -> 1.95e4 ->
3.48e7 -> 2.61e5`, and this lane's own loop exits after its 6-step cap without meeting the 1e-4 criterion), so the
`N-b` numbers in the table are a **6-step snapshot of an oscillating map** — a diagnostic, no word rests on them
(DEPARTURES D5, D16). `q_rho` 0.314 / 0.279 (still below the kill), `K_z`
82.1 / 86.8 (7.1 / 9.3 errors) — the carrier is too smooth at the solar circle to keep `K_z` and too stiff inside to keep
`q_rho`. **And the `N-b` Picard iteration diverges** (positive feedback, DEPARTURES D5).

### 4.3 The decisive number: one density, four demands, a factor 40

The constant-`mu_eff` ladder (canonical), each row a full 2D solve + `K_z` table + DESI grade:

| `mu_eff/mu0` | 0.3 | 0.5 | 0.7 | 1.0 | 1.4 | 2 | 3 | 5 | 10 | 30 |
|---|---|---|---|---|---|---|---|---|---|---|
| `q_rho` | 0.8627 | 0.8030 | 0.7463 | 0.6682 | 0.5797 | 0.4793 | 0.3751 | 0.2752 | 0.1814 | 0.1042 |
| `V_c(R0)` | 183.1 | 187.7 | 191.7 | 196.5 | 201.0 | 205.3 | 208.9 | 211.7 | 213.3 | 214.1 |
| `K_z(1.1)` | 63.60 | 65.11 | 66.61 | 68.68 | 71.07 | 74.00 | 77.64 | 82.29 | 87.47 | 90.43 |
| `K_z` errors | 1.27 | 0.58 | 0.09 | 1.04 | 2.12 | 3.46 | 5.11 | 7.22 | 9.58 | 10.92 |

The MW's own demands on **one** `mu_eff` at the solar circle:

- `q_rho >= 0.70`: `mu_eff/mu0 <= ~0.75`
- `K_z` within 2.0 errors: `mu_eff/mu0 <= ~1.35`
- `V_c(R0)` in the LFL1 form-B band +-5 km/s: `mu_eff/mu0 >= ~7` (5.0 gives 211.7, 0.9 km/s short of 212.6)
- `|p| < 1` (the strict reading-B ladder): `mu_eff/mu0 >= ~30` (30 gives `|p|max 0.960`; 10 gives 2.045; 5 gives 5.151;
  2 gives 10.063; 1 gives 12.667)

**`|p| < 1` and `q_rho >= 0.70` need `mu_eff` values 40x apart at one carrier density.** The `q_rho` two points differ by
only ~1.5 in `rho_c`, i.e. a factor 1.22 in `mu_eff`, and the inner 2.3 kpc differs from `R_sun` by 1.98x in `N-b`. So no
function of `rho_c` — N1's key or any other — can meet the MW's four demands at the solar circle. The record's constant
`mu0` (1.0) is in fact the **near-optimal compromise**: it is inside the `K_z` window, 0.03 below the `q_rho` line, and
0.9 km/s short of the `V_c` allowance. N1 does not improve it; it moves away from it in both directions at once.

### 4.4 The degenerate branch

If the literal N1 EL is used (`p = 0`, `rho_c = rho_b`, T1b), the carrier's dark mass vanishes and the baryons alone give
`V_c(R0) = 177.2 km/s` — **40.4 km/s below the LFL1 canonical band floor** (20/30/40/50/60 kpc: 123.7 / 100.8 / 86.7 /
76.9 / 69.9). The two readings of the same proposal therefore bracket the failure: one returns the exact flattened
phantom (`q_rho 0.09`, `K_z 91`), the other returns no dark mass at all (`V_c 177`). Neither is the record's galaxy.

## 5 · T4 · SPARC control + HUDs/AGC 114905 (capture `N1_T4_SPARC_HUD.out`)

### 5.1 SPARC (175 rotmod files)

The grader is the lane's own (frozen): `Upsilon_disk` fitted per galaxy in `[0.20, 1.20]` step 0.02, `Upsilon_bulge =
0.70`, every row with `Vobs > 0`, `rms log10(g_obs/g_law)`. The law's own median per-galaxy rms through this grader is
**0.0713 / 0.0723**; the differential pipeline's base (the same `rho_ph` reconstruction) reads 0.1160 / 0.1183. Both are
different statistics from the record's QX8 `0.0563 / 0.0558` (DEPARTURES D6). The N1 field is computed per galaxy by the
1D spherical M1-N1 fixed point, and the shift is taken **differentially** through the same `rho_ph` reconstruction so the
grader's own bias cancels:

| footing | law median (this grader) | differential base -> N1 | shift | max `|M_c,N1/M_c,base - 1|` | vs the law's margin | word |
|---|---|---|---|---|---|---|
| canonical | 0.0713 | 0.1160 -> 0.1148 | **-1.197e-3** | 0.193 | 0.0097 | **PASS** |
| alt | 0.0723 | 0.1183 -> 0.1152 | **-3.108e-3** | 0.181 | 0.0100 | **PASS** |

SPARC does **not** discriminate N1: at SPARC densities the law gives `mu_eff ~ 540 / 581 mu0`, the carrier tracks `rho_ph`
and the prediction is the record's law. PASS by non-regression, not by confirmation. The `N-b` SPARC row is **not
evaluable** (no converging fixed point, DEPARTURES D5).

### 5.2 HUDs (105 rows, the record's own residuals) and AGC 114905

Control C5 reproduces the record exactly: median **-0.4221 / -0.4590**, 95 % CI **[-0.501681, -0.284864] /
[-0.540073, -0.322896]** — rebuilt independently from the Leisman HI widths by object name.

| reading | shift median / p95 / max [dex] | median | upper endpoint | `Delta` upper | target +0.15 |
|---|---|---|---|---|---|
| **N-a** canonical | 0.0000 / 0.0000 / 0.0000 | -0.4221 -> -0.4221 | -0.2849 -> -0.2849 | **+0.0000** | **FAIL** |
| **N-a** alt | 0.0000 / 0.0000 / 0.0000 | -0.4590 -> -0.4590 | -0.3229 -> -0.3229 | **-0.0000** | **FAIL** |
| **N-b** canonical | 0.5205 / 0.7387 / 1.1649 | -0.4221 -> 0.1297 | -0.2849 -> 0.2321 | **+0.5169** | PASS |
| **N-b** alt | 0.5512 / 0.7721 / 1.2007 | -0.4590 -> 0.1207 | -0.3229 -> 0.2231 | **+0.5460** | PASS |

At the primary `N-a` reading the HUD shift is **exactly zero**: `mu_eff/mu0 = 328 / 352` at the HUD densities
(`rho_c ~ 3e-22`), `R_core = 0.048 / 0.045 kpc`, `r_t/R_core = 155 / 166`, `f_ret = 1.0000`. There is no Jeans core: the
low-density HUDs get the same pointwise carrier as everything else. To reach the `+0.15` dex target the one constant must
be `rho_* = 1.7143e-23 kg/m^3 = 7.546e3 rho_c0`, which gives `mu_eff/mu0 = 4.85` at the MW, `q_rho 0.2801`,
`K_z(R0,1.1) = 82.03` (**7.10 errors**), `V_c(R0) = 211.5` (0.1 km/s short of the allowance) — i.e. the HUD target and the
MW `K_z` target pull the one constant in opposite directions by a factor ~1e4 in `rho_*`.

`AGC 114905` carries **no graded HUD residual** in the record (FRD1 ten-object table, `graded = False`, excluded from
the 105-row join). The lane does **not** quote a retention shift for it: the FRD1 row's `Vflat_law = 76.93 / 80.39 km/s`
is the *law's predicted flat velocity*, not a measured circular speed, and converting it into `g_b` (as an earlier draft
of the T4 capture did) is a mis-parameterisation. The correct statement is the record's: AGC 114905 is ungraded here
(DEPARTURES D16).

## 6 · The four tests, the kills, and the frozen verdict

| test | frozen gate | result |
|---|---|---|
| T1 | identity zero, EL derived, OSP2 NOT CLOSED, exponent printed | **PASS** — but the content word is **REFUTED**: the record's 1D `F[C,Q]` degenerates (T1b) |
| T2 | `R <= R_max` at all three anchors | **PASS** (2.480615e-18 vs 0.013424) |
| T3 | `|p| < 1`, `V_c` in band, `q_rho >= 0.70`, `K_z <= 2` errors | **NO-GO**: K3 (`q_rho` 0.0932 / 0.0895 < 0.70) and, on N-b, K1 (`|p|max 12.667`); `K_z` 11.16 / 13.14 errors (N-a), 7.13 / 9.29 (N-b); `V_c` PASSES (214.4 / 219.4, 216.2 / 221.9) |
| T4 | SPARC `<= 0.0660` / `0.0658`; HUD shift `>= +0.15` | **PARTIAL**: SPARC PASS (shift -1.197e-3 / -3.108e-3, margin 0.0097 / 0.0100); HUD FAIL (0.0000) on the primary reading, PASS (+0.5169 / +0.5460) only on the reading that kills the MW |

**Overall: NO-GO**, kill **K3** named (and **K1** on the `N-b` calibration). K5 (OSP2 overlap) does **not** fire; K6
(BBN) does not fire; K8 (ghost) does not fire — the amplitude-mode kinetic coefficient is positive, `c_s^2 = +c^2`, and
the neon text's minus sign (`L = -ell^2/2 |grad psi|^2`, which would flip `c_s^2` negative) was not adopted (the record's
own kinetic term is positive). K7 is not claimed (DEPARTURES D4).

## 7 · Controls and twins

Controls (`twins/controls/check_n1.py`, exit 0, **21/21 checks PASS**): **C0a** constant-`mu` BBN baseline `R_0 = 7.441845064433e-10`,
`R(3e8) = 6.697661e7` reproduced to < 1e-6 (the blow-up COMPILES); **C0b** the strict 1D `|p| >= 1` outermost 2.267 kpc,
`|p|max 12.667` reproduced by an independent `solve_bvp`; **C0c** the 2D constant-`mu` baseline bit-identical to the
committed lane (0.6682 / 68.68 / 196.5); **C1** the constant-`eta` EL is a stationary point of the record's functional
(`|dF/deps|/F <= 1e-5` at the trapz quadrature floor, finite-difference variation); **C2** the Madelung identity literal zero + the `mu_eff` map; **C3** the dust
identity `rho_c/rho_c0 = a^-3` and `R(z;3/2) = R_0 (1+z)^-1` to < 1e-30; **C4** the SPARC law median reproduced by a second
independent run over all 175 galaxies (< 2e-3); **C5** the HUD baseline median and CI reproduced exactly; **C6** `rho_c0` by two routes and
against the lane's own constant.

Twins (`twins/run_twins.py`, each must exit nonzero; `twins/T*/case.json` + `run.out`):

| twin | mutation | measured | check it fails |
|---|---|---|---|
| T-1 constant `mu` | `mu_eff = mu0` | `R(3e8) = 6.697661e7` (`4.9892e9x` the bound) | T2 (`R_max` 0.013424) |
| T-2 wrong exponent `p = 1` | `mu_eff^2 ∝ rho_c^(2/3)` | `d ln mu^2/d ln rho_c = 0.666667` vs 1; `R_core` exponent -0.3333 vs -0.5 | T1's exponent identity (it passes BBN — printed, and that is not enough) |
| T-3 half-weighted | operator `mu0`, source `mu_eff[rho_c]` | `V_c(R0) = 196.5` (0.9 km/s outside the +-5 allowance) | the MW `V_c` band (which the base N1 passes at 214.4) |
| T-4 per-sector `rho_*` | separate `rho_*` for MW and HUD | HUD `rho_* = 1.7143e-23 > MW upper bound 4.0403e-24` (by 4.24x) | the one-constant check (disjoint intervals) |

## 8 · What this lane does not claim

It does not derive the N1 background beyond the frozen substitution (charge normalization OPEN, as in the Epoch lane). It
does not claim the 2D `M1-N1` is the record's `F[C,Q]` — T1b proves it is not, and T3 grades a reading. It does not claim
K7. It does not claim a SPARC pass of the record's absolute line on its own grader (only the shift). It does not claim the
HUD retention model is the record's. It does not pool footings, adopt N1, regrade G10c/G12/G16, or move any gate word. It
does not compute a full BBN network, a thermal `e+-` history, or the DPS1 catalogue (absent from the repo).

## 9 · Open steps, named for the next wave

1. **A 3D functional for N1.** The amplitude weight only makes sense in 3D (`|grad rho|^2/rho` is not a total derivative
   there). The record has no 3D `F[C,Q]`; until it does, N1 cannot be tested against the record's own EL.
2. **A Newton solve of `(-lap + mu0^2 rho/rho_*) rho = mu0^2 (rho/rho_*) rho_ph`** and a finer grid at `N-a`, to replace
   the Picard bracket with a resolved fixed point (the physics is settled — `rho_c -> rho_ph` — but the number deserves
   the resolved solve).
3. **The one-constant question restated.** A stiffness keyed on `rho_c` cannot meet the MW's four demands at one density
   (factor 40, T3.3). The next candidate must key on a variable that varies *within* the solar circle, or accept a second
   constant — and that is exactly what OSP2's list and the record's one-stiffness problem say.
4. **A HUD Jeans model from the record**, not from this lane: the `+0.15` dex target is reachable (`rho_* = 1.7143e-23`)
   but at a `K_z` cost of 7.1 errors; a model in which the *core* and the *stiffness* are separate knobs would break the
   degeneracy N1 cannot.

## 10 · Files

`FROZEN_CRITERIA.md` (`912110c16f`); `scripts/n1_mapping.py` -> `N1_T1_MAPPING.out`; `scripts/n1_bbn.py` ->
`N1_T2_BBN.out`; `scripts/mw2d_n1.py` -> `N1_T3_MW.out` (394.2 s); `scripts/sparc_hud_n1.py` -> `N1_T4_SPARC_HUD.out`;
`QW6_MADELUNG_CARRIER_results.json` (T1-T4, both footings); `twins/controls/check_n1.py` -> `twins/controls/controls.out`;
`twins/run_twins.py` -> `twins/twins.out`, `twins/T*/case.json` + `run.out`; `DEPARTURES.md`; `SOURCES.md`; this report.
`_scratch/` and `_scratch_*.log` are not committed. Run order: criteria commit, T1, T2, T3, T4, controls, twins.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
