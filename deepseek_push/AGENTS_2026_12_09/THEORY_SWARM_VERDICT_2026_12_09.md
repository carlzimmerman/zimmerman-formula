# Theory swarm verdict, batch 2 (2026-12-09): every recorded non-synthesis door is closed

Six lanes finished and are verified here by re-running their own main scripts (all exit 0):
KAPPA_ACTION, QFLOOR, MEMKEY, R6CONV, EXTFIELD, DATAAUDIT. This note adopts nothing and
changes no gate word. Kappa = 1/2 and 5.41 remain FITTED. Footings never pooled.

## 1. Kappa: no non-channel structure gives 1/2

Re-ran `KAPPA_ACTION/kappa_action_structures.py` (22/22, MUTATE exit 1).

- Master formula (exact): `eps_vac = D a0^2/(16 pi G)` => `kappa^2 = 16 pi / D`;
  `kappa = 1/2` is exactly `D = 64 pi` (201.062), i.e. `Lambda l0^2 = 32 pi`.
- The only coefficient-free structure is the GHY / de Sitter-horizon reading:
  `kappa = sqrt(8 pi/3)/(2 pi) = sqrt(2/(3 pi)) = 0.460659`, `D = 24 pi^2`. GHY is a total
  derivative on FLRW (residual 0), so it does not fix the primitive's zero.
- Exactly 1/2 with no chosen constant is reached only by `a0 = 1/(2 R*)`, `R* = sqrt(8 pi/Lambda)`:
  `A_Lambda = 32 pi^2 = 315.8`, but `R* = 2.894 L_dS` lies outside the de Sitter horizon and every
  SdS horizon has `A_Lambda <= 12 pi = 37.7` (k05 H1, committed).
- Sequestering fixes the zero but gives `D = 1.1e-3..3.7e-3`, `kappa_pred 117..219` (five orders
  short in rho). Theta terms vanish by degree. Four-form needs `Z/beta^2 = 7.964` (chosen; with
  canonical Z = 1, `beta^2 = 1/8`) and has a non-elliptic shell for 2.39 < g_N/a0 < 155. The
  opposite-sign scalar needs `lambda = 223` (a ghost at 223x the healthy kinetic term). The mass
  term is 7.96e24 too small; `J*R` only moves `G_eff`. The Y-only sign theorem gives `kappa^2 < 0`
  for every kernel, K_B and footing.

**Kappa stays FITTED.** Together with KAPPA_SLIP and KAPPA_DHOST (batch 1), the channel count and
every non-channel structure on the list are closed. The only coefficient-free number on record is
0.4607, 8.5 % from 1/2 and degenerate with H0 at 0.2 %.

## 2. G2: the charge floor loses the law, not G2

Re-ran `QFLOOR/qfloor_derive.py` (Lean QFLOOR exit 0, MUTATE exit 1).

- In SEF2's static two-Poisson carrier the charge is not independent: the Phi equation fixes
  `chi = phi_N/(1-u)` and the chi equation gives the law residual exactly `-(G(Pi)-Pi)/rho`.
  Exactness for every m, F^2, direction and source holds iff `G = identity`.
- Of the family `G = (1+a)Pi + b|Pi| + c` exactly one member is exact, `(0,0,0)`, and **0 exact
  members floor**.
- Sign-adaptive clipping removes the boost in 57.7 % of the shell; the constant-offset horn needs
  `c >= 4.2e7 rho_crit` (283 a0 at 8 kpc). A local f(Q) buys stiffness and uniform source with the
  same `f'(1)`; only a nonlocal, non-analytic pencil-level coefficient is law-exact, and no local
  C5 term carries it.
- The exact carrier gives the template (gamma4 1.1625/1.2181, gamma16 1.1628/1.1983, chi2 8.19/9.12
  vs 14.07) and the clipped lobe changes it by <= 3e-4 g_e: the floor loses the law, not G2.
  G1: carrier 0.2624/0.3072 Park (B-G), clipped <= 0.161/0.189; bare QUMOND 6.05/6.59 Park.

**G2 stays FAILS.**

## 3. G2: no memory screen in the record's data

Re-ran `MEMKEY/memkey_models.py`.

- The template's gamma4 is 1.1625 against the 1.1614 floor, so the wide-binary key may rise by at
  most 1.34 %; even e = 0.1 exceeds it on canonical, and the eccentricity mean (2.3-2.6x key)
  breaks both footings.
- A linear/normalised kernel returns T for the static classes (degenerate to TVS1); clock-flow
  advection is trivial in a stationary system; the Plummer ceiling `max_r T = 2GM/a^3` equals Pal 4's
  band T; no power law in (M,r) separates the classes (LP max margin 0).
- The one live key is a formation-compactness record: it produces the Pal 4 notch with a broad
  >=3.4-dex transition but the SS/WB caps pinch it to a single point `n* = 0.9029`, just outside
  G2's scanned cap n <= 0.9; it needs 2 parameters and assumes the WB formed at its present
  separation.
- The three realisations are ghost-free (relaxation, light mediator, ratchet), but the compulsory
  S-prime term at the Sun is RGT1's 0.772/0.857 Park unchanged, so G1 still fails at 1.43-1.66 Park.

**Not evaluable without a measured Pal 4 birth compactness and a wide-binary formation-separation
distribution; G2 stays FAILS.**

## 4. G0b: the caustic conversion member cannot deliver

Re-ran `R6CONV/r6conv_budget.py`.

- The member `S = eps Int(d_u theta) K^u` with `K^u = (1/2) rho_b (v^2/c^2) u_b^u exp(-Theta^2/Theta_*^2)`
  has `grad_u J^u = eps d_u K^u`, i.e. `Delta Q = eps E_conv/c^2`. The cold charge is w = 0 dust
  paid at c^2 per unit charge, and the third-caustic depth is `Phi_3/c^2 = 1.6e-8..9.2e-7`, so the
  delivered fraction is **3.4e-8..8.2e-6** (median 1.5e-6), 5.1-7.5 orders short; the best of 36
  cells is 3.1e-4, still 3.5 orders short.
- `f = 1` needs a relativistic crossing (v = 0.476-1.018 c) or `eps = 1.2e5..2.9e7`. Transport
  (TFD3 16.5/15.1 %, capacity 33.5/30.7 %) is 3-6.6x short.
- Creation needs 6.7-28 units of charge per baryon at z = 0, **above the 5.41 CMB allowance in 9 of
  9 cells** on both footings; at z = 4.4 the demand 0.35-1.15 is inside the budget but the energy
  bound still bites at 3.5 orders.

**G0b stays FAILS.**

## 5. G0b: the external field does not move delivery

Re-ran `EXTFIELD/extfield.py` (8 controls pass, MUTATE bites).

- SWE1's route C2 at the third caustic, HRE1's six k=3 cells per footing, PAL1's r_J and the
  record's R_3: at the Milky Way's field F = 0.99952-0.99999, delivered **0.90-6.80 %** (unchanged);
  at Pal 4's field F = 0.534-0.979, delivered 0.92-12.74 %; no cell reaches 100 %.
- 100 % needs a field of **0.697-1.913 a0** (for 6.8 %) or 4.77-13.24 a0 (for 0.9 %), above every
  field on record for these systems (field galaxies 0.01-0.02; hosted max 0.2078). The only
  on-record fields that large are the MW disc at 8 kpc and Pal 14's pericentre.
- Structural reason: `x_ta/x_3 = 13.4-13.5` in every cell, so the EFE radius sits 4.6-12.6x
  outside R_3.

**G0b stays FAILS.**

## 6. Data audit: no gate word moves

Re-ran `DATAAUDIT/rows_audit.py` (and `g10c_inclination.py`).

- **G10c:** distances +0.074 dex, inclinations +0.144 alone / +0.225 joint; the 105-HUD median
  stays **-0.422 [-0.502,-0.285]**, 0.185 dex above the -0.10 line. The one-sided 15->31 bias is
  real (sin15/sin31 = 0.5025, -0.598 dex) but touches only the b/a > 0.7 third (36/105); injecting
  it there also gives -0.422. AGC 114905's 15-degree rescue is 5.7-9.8 sigma away and AGC is not in
  the 105. An edge-on i >= 60, gas-rich, high-j_b SPARC sample (n = 16) reads **+0.025
  [-0.026,+0.112] canonical / -0.012 [-0.062,+0.075] alt**: no generic inclination offset.
  **G10c FAILS / FAILS.**
- **G11a:** the two-halo term moves the wrong way (+0.009 dex); photo-z isolation lowers the group
  to +0.070..+0.076 (1.5-1.7 sigma) but fails the inner group or chi2; KiDS-Legacy gives +0.085
  (2.41 sigma). Only the **F1 additive estimator** reads PASSES (1.82/1.74 sigma, chi2 49.87/47.18,
  p 0.40/0.51). **The word moves only on the estimator form, not on a systematic.**
- **G13a:** miscentering 0.032 Z (RTG13) / -0.0115 (CSC1); hydrostatic bias 0.000 Z for form B at
  every (1-b) 0.85-0.95. The row reaches the line only at CSC1's 3.16-sigma joint corner
  (+1.673/+1.660 at f* = 0.0615, p 7.8e-4; CSC1's own word NOT EVALUABLE). **No word change.**
- **G15:** alt is 0.25 sigma from the SCREENED_EXCLUDED edge; companions move gamma down 0.05-0.10
  (away); the R_chance rung moves it over the edge but fails 0/51 stability; the estimator gap is
  0.1512 (2.4/2.6 sigma). **CANNOT BE DECIDED, unresolved.**
- **G16:** the braking calibration is B1913+16's -53.5 term; dropping the two >5-sigma pulsars gives
  D = -37.2..-16.5 (canonical) / -45.4..-20.4 (alt); capping all pulls gives -15.6..-5.3 /
  -19.0..-7.7, still below -4. **NOT DECIDED; the exact-field reading still FAILS.**

## What is left

The six lanes close every recorded non-synthesis route to the two theory rows and to kappa:

- **Kappa:** channel count closed (batch 1), non-channel structures closed (KAPPA_ACTION). The only
  coefficient-free number is 0.4607, not 1/2. Kappa stays FITTED.
- **G2:** charge floor closed (QFLOOR), memory key closed (MEMKEY); the static-exact carrier is
  law-exact only as the identity, and the template survives only without a floor.
- **G0b:** conversion (R6CONV) and external-field supply (EXTFIELD) both fail by 3.5-7.5 orders; the
  5.41 budget is exceeded in 9/9 cells at z = 0.

The data rows do not move: G10c, G11a and G13a stay FAILS on the committed readings (G11a only on
the additive estimator form), G15 stays undecided, G16 stays NOT DECIDED with the exact-field
reading failing.

The table remains **form B 10/5/2**. The only lane still open is SYNTH2, the one-structural-change
synthesis; SEF3, BANDPASS, NOGO2, KAPPA_CLOSURE, KAPPA_HORIZON, HALI2, KAPPA_TWOFLUID and
G10C_BIAS are still running or reporting. No gate word changes; nothing adopted.
