# QW6_EARLY_UNIVERSE — REPORT

**Does the join's falling a0(z) suppress linear early structure, or is the time dependence
cosmetic?** Lane QW6_EARLY_UNIVERSE (glm_suggestions/03_EARLY_UNIVERSE_FRONT.md section 2, lane E1),
qwen_4_push wave 2026-12-12.

Criteria `FROZEN_CRITERIA.md` committed **alone** as **e79c94cc61** before this lane held a script,
number or capture; one control clause amended by `FROZEN_CRITERIA_AMENDMENT_1.md` (C8, a mis-scope of
the criteria's own section 2, written before the amended run and committed with the results).
Runs: `python3 -B qw6_eu_growth.py` (exit 0, capture `qw6_eu_growth.out`); independent checker
`python3 -B controls/check_growth.py` (exit 0, `controls/controls.out`, 7/7 PASS); twins
`MUTATE=frozen_a0|drop_join_rho|swap_arms` (each exit 1, `twins/twin_*.out`). No network. No fabricated
number: every figure below is printed by a committed script and its capture. Footings are reported
separately and never pooled. kappa = 1/2, the share 5.41 and L* are FITTED. This lane adopts nothing,
changes no gate word.

## 1. Verdict

**COSMETIC — PROVED MODULO prescription B.** In six verdicts out of six (3 arms x 2 footings), the
framework's growth sits **inside 1 sigma of constant-a0 MOND**: the largest separation over the 30
frozen probe readings is **0.1423 %**, i.e. **S_M = 0.142 sigma_bar** against the frozen 1 % f sigma8
bar. The falling a0(z) does suppress the *absolute* growth factor relative to constant-a0 MOND — by
**0.014 % (canonical) / 0.027 % (alt) in D(3)** — and it moves the *observable* ratios by at most
0.14 %, with a probe-dependent sign. It is not a rescue: it is 7x to 15x below the tightest RSD
precision the record itself names, and it is bounded above by an algebraic ceiling (§7) that is
itself < 0.4 %.

| arm | footing | S_M (sigma_bar) | S_L (sigma_bar) | word |
|---|---|---|---|---|
| canonical | canonical | 0.0954 | 1.0066 | **COSMETIC** |
| canonical | alt | 0.1423 | 1.4001 | **COSMETIC** |
| CMB | canonical | 0.0665 | 0.9774 | **COSMETIC** |
| CMB | alt | 0.0925 | 1.3601 | **COSMETIC** |
| paper 68 % box | canonical | 0.0690 | 1.0697 | **COSMETIC** |
| paper 68 % box | alt | 0.0819 | 1.4836 | **COSMETIC** |

Lane word **COSMETIC** (6/6; LIVE requires separation from **both** controls and no arm separates from
constant-a0 MOND). The framework does separate from LCDM on 5 of 6 arms/footings (S_L up to 1.48), but
**that separation is the constant-a0 MOND coupling's, not the time dependence's**: at the three D probes
F-vs-M is 0.005-0.142 % against F-vs-L 0.81-1.36 % (a factor 9-170, probe-dependent), at f sigma8(0.5)
0.010-0.082 % against 0.85-1.48 % (a factor 10-150), and only at f sigma8(1) are the two comparable in
size (0.066-0.134 % against 0.025-0.143 %) because the derivative is enhanced while the amplitude ratio
is suppressed. The narrow
claim that the falling a0(z) can rescue MOND's early-structure
overproduction **at linear order** is `REFUTED (scope: prescription B, linear sub-horizon, z <= 5)`; the
non-linear sector, where the record places the actual MOND early-structure effect (L97), is
`NOT EVALUATED` here.

## 2. What was computed, and the one thing that is not derived

**The growth equation** (FROZEN_CRITERIA section 1), on each arm's own background:

```
D'' + (2 + dlnH/dN) D' - (3/2) Omega_m(N) mu(N) D = 0 ,    ' = d/dN ,  N = ln a
Omega_m(N) = Omega_m0 e^{-3N}/h(N)^2 ,     mu = G_eff/G
IC at z = 1000:  D = a , D' = a
```

`dlnH/dN` is taken from the arm's own `H(z)` — the w != -1 QCD-DE background does not satisfy the
`-1.5 Omega_m` identity that L180/L93 use for matter+Lambda, so the general term is required. Control
C1 reproduces the textbook LambdaCDM growing-mode integral to **9.1e-10** (bar 1e-4).

**The coupling mapping** (FROZEN_CRITERIA section 2, the record's own prescription B):

```
mu(z) = nu(x) ,  nu(x) = 1/(1 - exp(-sqrt x)) ,  x(z) = c H(z) / a0(z)
a0(z) = a0(0) sqrt(rho_DE(z)/rho_DE(0))
```

Source: `fable_independent_2026/L180_hubble_kernel_growth_prediction.py` lines 2-4 and 14
(`G_eff(z)/G = nu(cH(z)/a0)`, the "Hubble-flow prescription for the cosmological kernel argument"),
carried in `L181_desi_dr1_fsigma8_check.py` lines 5-6, 15. L180 holds a0 constant; this lane
substitutes the join's a0(z) — the framework's own DESI-evolving reading
(`FINAL_CLOSURE_2026_12_12` section 5, `A0ZB5_CRITERIA.md` section 0, `QW5_QCD_DE_JOIN` section 4).

**Status: POSTULATE — prescription (B) — NOT DERIVED, and the record's derived statement says the
opposite.** L93/A93 (`fable_independent_2026/L93_LINEAR_GROWTH_SIGMA8.md`) proves that for the F(Q)Theta
Noether dust the MOND operator is cubic in the perturbation, c_s^2 = 0 exactly, and `G_eff = G`; a0 then
appears in **no** linear-cosmology equation. Under that derived statement all three cases of this lane
are the same curve — checked numerically as **control C7: F-M and F-L collapse with a worst difference
of exactly 0.0**, and reported in R4. Every word below is therefore conditional on prescription (B),
which this lane does not derive and does not adopt.

**The three cases** share the background, Omega_m0 and the IC; only mu differs:

| case | mu(z) |
|---|---|
| **F** framework a0(z) | `nu(cH(z) / [a0(0) R_arm(z)])` |
| **M** constant-a0 MOND | `nu(cH(z) / a0(0))` |
| **L** LCDM on the same background | `1` |

**The three arms** (the join's own): canonical `(z_q,dz_q) = (0.68,0.82)`, Omega_m = 0.306,
R(3) = 0.5974105694; CMB `(0.68,0.82)`, Omega_m = 0.373, R(3) = 0.6273343457; paper 68 % box
`(0.68,0.95)`, Omega_m = 0.306, R(3) = 0.729699 (the join's section-7 corner). Control C2 reproduces
the join's printed R(z) at z = 0.5/1/2/3 to **0.0e+00** (A1/A2) and the box corner to **1.6e-8**.
Eighteen curves: 3 arms x 2 footings x 3 cases.

## 3. a0(z) and mu(z), per arm and footing

Canonical arm (`R` and `h` from the join's Eqs. 16-19; x = cH/a0):

| z | R_arm | h | x_F (can) | mu_F (can) | mu_M (can) | x_F (alt) | mu_F (alt) | mu_M (alt) |
|---|---|---|---|---|---|---|---|---|
| 0.0 | 1.000000 | 1.000000 | 7.0311 | 1.07589 | 1.07589 | 5.8180 | 1.09846 | 1.09846 |
| 0.5 | 1.029293 | 1.329800 | 9.0839 | 1.05163 | 1.04931 | 7.5166 | 1.06891 | 1.06604 |
| 1.0 | 1.015645 | 1.779114 | 12.3165 | 1.03083 | 1.02998 | 10.1915 | 1.04283 | 1.04174 |
| 2.0 | 0.841661 | 2.959887 | 24.7265 | 1.00697 | 1.01055 | 20.4604 | 1.01097 | 1.01602 |
| 3.0 | 0.597411 | 4.455890 | 52.4430 | 1.00072 | 1.00372 | 43.3948 | 1.00138 | 1.00619 |

CMB arm at z = 3: R = 0.627334, mu_F = 1.00060, mu_M = 1.00281 (canonical footing). Box arm at z = 3:
R = 0.729699, mu_F = 1.00141, mu_M = 1.00369. The two structural facts the table shows: by z = 3 the
constant-a0 response is within 0.4 % of G (3.0 % at z = 1, 1.06 % at z = 2, 0.37 % at z = 3; x = cH/a0
is large), and the framework's smaller a0
pushes x higher still, closer to G. The join's a0 **bump** at z ~ 0.5 (R = 1.029) reverses the ordering
there — mu_F > mu_M — which is why the frozen C8 clause needed its amendment.

## 4. The D(z) table (the deliverable)

`D(z)/D(0)`; sigma8(0) = 0.811 common to all three cases (control C9: every ratio is sigma8-independent
to 4.4e-16).

| arm | footing | case | D(1)/D(0) | D(2)/D(0) | D(3)/D(0) |
|---|---|---|---|---|---|
| canonical | canonical | F | 0.607369 | 0.416452 | 0.313816 |
| canonical | canonical | M | 0.607340 | 0.416209 | 0.313534 |
| canonical | canonical | L | 0.612355 | 0.420455 | 0.316869 |
| canonical | alt | F | 0.605545 | 0.414907 | 0.312623 |
| canonical | alt | M | 0.605472 | 0.414528 | 0.312179 |
| canonical | alt | L | 0.612355 | 0.420455 | 0.316869 |
| CMB | canonical | F | 0.589352 | 0.402064 | 0.302714 |
| CMB | canonical | M | 0.589610 | 0.402114 | 0.302683 |
| CMB | canonical | L | 0.594344 | 0.405991 | 0.305702 |
| CMB | alt | F | 0.587513 | 0.400541 | 0.301544 |
| CMB | alt | M | 0.587812 | 0.400552 | 0.301439 |
| CMB | alt | L | 0.594344 | 0.405991 | 0.305702 |
| box | canonical | F | 0.609158 | 0.419060 | 0.316236 |
| box | canonical | M | 0.609417 | 0.419150 | 0.316230 |
| box | canonical | L | 0.614349 | 0.423333 | 0.319521 |
| box | alt | F | 0.607267 | 0.417416 | 0.314952 |
| box | alt | M | 0.607573 | 0.417487 | 0.314888 |
| box | alt | L | 0.614349 | 0.423333 | 0.319521 |

f sigma8 at z = 0.5 and z = 1 (same 18 curves):

| arm | footing | fs8(0.5) F | fs8(0.5) M | fs8(0.5) L | fs8(1) F | fs8(1) M | fs8(1) L |
|---|---|---|---|---|---|---|---|
| canonical | canonical | 0.471820 | 0.471868 | 0.467118 | 0.431838 | 0.432251 | 0.432101 |
| canonical | alt | 0.473658 | 0.473761 | 0.467118 | 0.431993 | 0.432572 | 0.432101 |
| CMB | canonical | 0.486482 | 0.486196 | 0.482125 | 0.429465 | 0.429751 | 0.430081 |
| CMB | alt | 0.488225 | 0.487891 | 0.482125 | 0.429488 | 0.429885 | 0.430081 |
| box | canonical | 0.469167 | 0.468844 | 0.464201 | 0.429093 | 0.429245 | 0.429101 |
| box | alt | 0.471088 | 0.470703 | 0.464201 | 0.429344 | 0.429562 | 0.429101 |

The LCDM-on-the-same-background column brackets the absolute numbers: D(1)/D(0) = 0.6124 (canonical
footing; identical on both footings by construction, C7), close to the record's L93 value 0.60675 for
Omega_m = 0.315 on a pure LambdaCDM background — the difference is the QCD-DE expansion history, not a
solver difference (C1).

## 5. The decision: separations, direction, size

`R_X = X_F/X_X - 1` (negative = the framework is lower). Five frozen probes: D at z = 1, 2, 3 and
f sigma8 at z = 0.5, 1. Canonical arm, canonical footing, every probe:

| probe | F | M | L | R_M | R_L |
|---|---|---|---|---|---|
| D(1) | 0.607369 | 0.607340 | 0.612355 | **+0.005 %** | -0.814 % |
| D(2) | 0.416452 | 0.416209 | 0.420455 | **+0.058 %** | -0.952 % |
| D(3) | 0.313816 | 0.313534 | 0.316869 | **+0.090 %** | -0.964 % |
| fs8(0.5) | 0.471820 | 0.471868 | 0.467118 | **-0.010 %** | +1.007 % |
| fs8(1) | 0.431838 | 0.432251 | 0.432101 | **-0.095 %** | -0.061 % |

Three things are true of this table, and they are the answer:

1. **Against its own control the time dependence does nothing measurable.** |R_M| <= 0.142 % on every
   arm, every footing, every probe; S_M <= 0.142 sigma_bar. COSMETIC, by 7x.
2. **The direction is probe-dependent, not a suppression.** In the normalised D(z)/D(0) the framework
   sits slightly *above* constant-a0 MOND (R_M = +0.005 to +0.142 %), because the falling a0 weakens
   today's amplitude more than z = 3's; in f sigma8 at z = 1 it sits slightly *below*
   (R_M = -0.066 to -0.134 %). The absolute (unnormalised) growth factor is the only place with a clean
   sign: **D(3)_F/D(3)_M = 0.99986 (canonical) / 0.99973 (alt)**, i.e. the falling a0 suppresses
   absolute growth at z = 3 by 0.014 % / 0.027 %. There is no coherent "early-structure suppression"
   signal to point at.
3. **Against LCDM the framework is not degenerate, but the difference is not the a0(z)'s.** S_L is
   1.01-1.48 sigma_bar on five arms/footings (0.98 on the sixth). It comes from the constant-a0 MOND
   coupling, mu_M - 1 = 3.0 % at z = 1 and 0.37 % at z = 3: larger than the F-vs-M separation by a
   factor 9-170 at the D probes and 10-150 at f sigma8(0.5), and only comparable in size at
   f sigma8(1), where the enhanced f and the suppressed amplitude ratio nearly cancel.

## 6. The z = 3 join miss, carried

Canonical arm, join a0(z) vs the record's CPL a0(z) (w0 = -0.752, wa = -0.86), both footings:

| footing | z | R join / CPL | a0 join / CPL [m/s^2] | D join / CPL | dD | d fs8 | in sigma_bar |
|---|---|---|---|---|---|---|---|
| canonical | 1.0 | 1.0156450488 / 1.0087287637 | 9.506742e-11 / 9.442004e-11 | 0.607369 / 0.607257 | +1.13e-04 (+0.0185 %) | +9.37e-05 | 0.022 |
| canonical | 2.0 | 0.8416612409 / 0.8619775256 | 7.878202e-11 / 8.068368e-11 | 0.416452 / 0.416351 | +1.01e-04 (+0.0243 %) | -1.86e-05 | 0.006 |
| canonical | 3.0 | **0.5974105694 / 0.7370362342** | **5.591942e-11 / 6.898880e-11** | 0.313816 / 0.313717 | +9.81e-05 (+0.0313 %) | +4.13e-05 | 0.016 |
| alt | 1.0 | 1.0156450488 / 1.0087287637 | 1.148898e-10 / 1.141074e-10 | 0.605545 / 0.605402 | +1.43e-04 (+0.0237 %) | +1.04e-04 | 0.024 |
| alt | 2.0 | 0.8416612409 / 0.8619775256 | 9.520872e-11 / 9.750690e-11 | 0.414907 / 0.414768 | +1.39e-04 (+0.0335 %) | -4.90e-05 | 0.015 |
| alt | 3.0 | 0.5974105694 / 0.7370362342 | 6.757908e-11 / 8.337354e-11 | 0.312623 / 0.312481 | +1.42e-04 (+0.0454 %) | +4.43e-05 | 0.018 |

The miss is `-0.0912 dex` in a0(3) (18.94 % low), exactly the join's number, and its **maximal growth
cost over both footings and all three z is 0.024 sigma_bar** — 40x below the 1 % bar. Carried, visible,
and immaterial: no growth observable constructed here can see the join's z = 3 defect.

## 7. The analytic ceiling

`nu` is strictly decreasing in x, and `R_arm(z) <= 1` for z >= z_cross — the join's R(z) is above 1 on
`0 <= z < z_cross` and returns to 1 at **z_cross = 1.154754 (canonical) / 1.445349 (CMB) / 1.638305
(box)** — so above z_cross `x_F = x_M / R >= x_M` and

```
1 <= mu_F(z) <= mu_M(z)      (z >= z_cross)          [control C8, exact, excursion 0.0e+00]
|mu_F(z) - mu_M(z)| <= 0.01 for every z            [control C8b, derived bound 0.0068, measured 0.0042]
```

Because `a0(z) -> 0` sends `mu_F -> 1` exactly, the **LCDM case is the maximal-suppression endpoint** of
the whole family: no falling a0(z) can suppress the growth factor below the LCDM case. The ceiling of
the entire front is therefore the constant-a0 MOND enhancement itself, which the same run measures:

| z | mu_M - 1 (canonical arm) | mu_F - 1 (canonical arm) |
|---|---|---|
| 1 | 0.02998 | 0.03083 |
| 2 | 0.01055 | 0.00697 |
| 3 | 0.00372 | 0.00072 |
| 5 | **0.000518** | 2.3e-07 |
| 10 | **6.6e-06** | 0.0 |

At the redshifts where the front claims a rescue (z > 5) the linear coupling is already Newton to
0.05 % (z = 5) and to 0.0007 % (z = 10). **The linear sector has nothing to suppress** — which is
exactly what the record's L97 says in different words: the MOND early-structure effect is non-linear
(collapse-regime), not linear. The front's rescue cannot live in E1's equation; E1 closes it.

## 8. Controls (all pass; the first run's kill is in DEPARTURES D2)

`C1` LambdaCDM integral 9.1e-10 (bar 1e-4) · `C2` join R(z) 0.0e+00 / box 1.6e-8 · `C3` Friedmann
residual 3.7e-16 · `C4` IC z = 1000 vs 3000, 6.9e-8 · `C5` rtol 1e-10 vs 1e-12, 2.3e-11 · `C6` L180's
own G_eff/G today reproduced to 1.8e-5 (1.076518 vs 1.0765; 1.098808 vs 1.0988) · `C7` the L93/A93
derived null collapses, 0.0 · `C8` bracket where R <= 1, excursion 0.0 · `C8b` bump bound 0.0042 <=
0.01 · `C9` sigma8-independence 4.4e-16 · `C10` f(0) = 0.5180, gamma(0) = 0.5554.

Independent checker (`controls/check_growth.py`, separate algebra: fixed-step RK4, rho_DE via
3 Hbar H beta/(8 pi G) in SI, e-form nu, Simpson quadrature): **7/7 PASS**, reproducing all 90 D-table
entries to **1.05e-11**, its own LambdaCDM integral to 9.3e-10, the join's R(z) to 2.2e-16, and a
non-vacuity probe (a 5 % a0(0) shift moves D(1)/D(0) by 7.1e-04).

## 9. Twins (each fails on content; each exit 1)

| twin | what it asserts | the frozen clause it breaks | measured |
|---|---|---|---|
| **T1 frozen_a0** | hold a0 constant | W1: `|D_F(3)/D_M(3)-1| > 1e-5` **and** `R(3) = 0.5974105694` | separation **0.000e+00** — F is M bit-for-bit, the clause fails |
| **T2 drop_join_rho** | drop the join's rho_DE(z), use the record CPL | W2: `R_canonical(3) = 0.5974105694` and `R_CMB(3) = 0.6273343457` | **0.7370362342** in both arms — the join's rho_DE(z) is load-bearing at 0.14 in R |
| **T3 swap_arms** | swap canonical and CMB | W3: `R_canonical(3) = 0.5974105694` **and** `R_canonical(3) < R_box(3) - 0.10` | **0.6273343457** — the arm identities and their ordering fail |

Diagnosis (not a word): all three mutated models would still have been COSMETIC (S_M = 0.000 / 0.117 /
0.067). The twins show the criteria bite on content, and that even a wrong join leaves the growth
verdict unchanged.

## 10. Robustness (printed, not word-bearing)

- **R1** alternative coupling shape `nu = 1/K((cH/a0)^2)` (the record's other growth coupling,
  `prep_2026/mi_covariant_pt/solve_growth.py`): max S_M = 0.281, max S_L = 1.964 -> **COSMETIC**.
- **R2** the paper's 68 % box, all 9 corners (A1's Omega_m): R(3) in [0.364785, 0.807294], max
  S_M = 0.295 -> **COSMETIC**. No corner is live.
- **R4** the derived null (mu = 1, L93/A93): the three cases are the same curve, max |D_F - D_L| = 0.0.
- **R5** the L180 normalisation convention (info): with sigma8(0) rescaled by the growth ratio instead
  of held common, the framework-vs-LCDM f sigma8 ratio is **+1.99 / +1.90 / +2.12 %** at z = 0.5 and
  **+0.91 / +0.84 / +1.04 %** at z = 1 (canonical / CMB / box, canonical footing) — against L180's
  printed +2.7 / +1.9 / +1.1 % at z = 0.3 / 0.6 / 1.0 (canonical; 3.8 / 2.6 / 1.6 % alt), i.e. the same
  curve to ~0.1-0.2 percentage point at the shared redshifts. The F-vs-M
  verdict does not depend on the convention (F and M share mu(z = 0) and D(0) exactly).

## 11. Findings

- **F1 — COSMETIC, not a rescue.** The falling a0(z) moves f sigma8 by <= 0.14 % against constant-a0
  MOND, 7x below the record's own tightest 1 % RSD reach. S_M = 0.066-0.142 over 6 verdicts.
- **F2 — the ceiling is the control's own size.** 1 <= mu_F <= mu_M and a0 -> 0 gives the LCDM case, so
  no falling a0(z) can suppress growth more than the constant-a0 MOND enhancement: 0.37 % in G_eff at
  z = 3, 0.05 % at z = 5, 0.0007 % at z = 10. The front is bounded, not merely measured.
- **F3 — at z >= 1 the framework's linear growth is essentially LCDM's.** mu_F - 1 = 3.1 % at z = 1,
  0.70 % at z = 2, 0.072 % at z = 3 (canonical). The MOND response is a z < 1 effect at linear order.
- **F4 — the direction is not a suppression in any observable.** R_M is +0.005..+0.142 % in normalised
  D(z)/D(0) and -0.010..-0.134 % in f sigma8 at z = 1. The only clean sign is the absolute growth:
  D(3)_F/D(3)_M = 0.99986 / 0.99973.
- **F5 — the z = 3 join miss is invisible to growth.** -0.0912 dex in a0(3) costs <= 0.024 sigma_bar
  (40x below the bar); the join's central z = 3 defect cannot be probed by linear growth.
- **F6 — the framework separates from LCDM at 1 sigma but only through constant a0.** S_L = 0.98-1.48;
  the entire separation is the a0 = a0(0) coupling (mu_M - 1 = 3 % at z = 1).
- **F7 — the derived linear-order statement kills the question at the root.** Under L93/A93 (G_eff = G)
  all three cases are identical to 0.0; the lane's word is PROVED MODULO prescription (B), and B is a
  postulate the record does not derive.
- **F8 — the pipeline is the record's own.** C6 reproduces L180 to 1.8e-5 and R5 reproduces L180/L181's
  published f sigma8 shifts to ~0.1-0.2 percentage point in L180's own convention; C1 reproduces the
  textbook integral to 9e-10; the join's R(z) to 0.0e+00.
- **F9 — the join's a0 bump is real and small.** R(0.5) = 1.0293 puts mu_F *above* mu_M at z ~ 0.5
  (by 0.23 %), which is why the frozen C8 clause needed its scoped amendment; the bump is inside C8b's
  derived 1 % bound.
- **F10 — the alt footing changes the size, not the word.** S_M rises from 0.095 to 0.142 (canonical
  arm), and S_L from 1.01 to 1.40; both footings stay COSMETIC, reported separately.

## 12. What this lane does not claim

- It does not claim prescription (B) is the framework's linear-order cosmological coupling. It reports
  the record's derived statement (G_eff = G, L93/A93) as the null, control C7.
- It does not claim any non-linear or formation result. E2's collapse machinery is not run here; the
  record's own L97 places the MOND early-structure effect in the non-linear regime, which is where a
  falling a0(z) could still matter — `NOT EVALUATED`.
- It does not re-fit the join, the paper, or any cosmological parameter; no network; no new data.
- It does not touch any gate word, does not adopt QCD-DE or a0(z), and moves no record number.

## 13. Open steps, named

1. **Is prescription (B) the framework's linear-order coupling?** Open. The derived action gives
   G_eff = G (L93/A93); a covariant perturbation theory of the a0(z) reading — not present in the
   record — is the missing step that would either promote or kill this lane's mapping.
2. **The non-linear sector (E2).** If any falling-a0 rescue exists, it lives in collapse, where
   sqrt(a0/g_N) enters directly: at fixed g_N, a0(3)/a0(0) = 0.597 lowers the boost by 22 %
   (0.597^0.5). E2's tau*(z) is the place to test it.
3. **A z ~ 3 a0 measurement** that separates 0.597 from 0.737 (0.0912 dex) remains the join's own open
   item; this lane shows linear growth cannot substitute for it (0.024 sigma_bar).
4. **The z > 5 linear response is Newton to 0.05 %** — any claim that the framework suppresses early
   *linear* structure is unsupported by this lane and by the record's L97 split.
5. **The box arm's 9-corner envelope and the CMB arm's corners** — this lane scanned A1's corners only
   (R2); the A2 envelope is a one-line extension, not run here.

## 14. Files

`FROZEN_CRITERIA.md` (e79c94cc61), `FROZEN_CRITERIA_AMENDMENT_1.md`, `qw6_eu_growth.py`,
`qw6_eu_growth.out`, `QW6_EARLY_UNIVERSE_results.json`, `twins/twin_frozen_a0.out`/`.json`,
`twins/twin_drop_join_rho.out`/`.json`, `twins/twin_swap_arms.out`/`.json`, `controls/check_growth.py`,
`controls/controls.out`, `DEPARTURES.md`, `SOURCES.md`, this report. No scratch files were needed; no
scratch is committed. Run order: criteria commit, then `qw6_eu_growth.py`, then the three `MUTATE=` runs, then the
checker.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
