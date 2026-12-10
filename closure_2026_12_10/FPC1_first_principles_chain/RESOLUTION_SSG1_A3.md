# FPC1 A3 — SSG1's star hedgehog vs SKY1 / A2's: resolution

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. Footings never pooled. Criteria: `FROZEN_CRITERIA_A3.md` (b4cd156755, committed alone first).

**WORD: SAME QUANTITY, DIFFERENT VARIABLES.** Same regime (linear, about a host field x0 > 0), same kernel, same star;
SSG1 quotes the hedgehog of the auxiliary field grad psi, SKY1 / A2 quote the hedgehog of the phantom's own field Y
(the excess of the total field over the Newtonian). SSG1's "nu" is the kernel slope m, not the law's boost.

## The two statements

- SSG1 `closure_2026_11_30/SSG1_screened_star_superposition/FROZEN_CRITERIA.md` line 43: "hedgehog |grad psi| <=
  G M / (nu L_*^2)"; `RESULT.md` line 27: "a star's hedgehog is G M / (nu L*^2), only 7e-6 to 3e-5 of x0".
- SKY1 `closure_2026_12_10/SKY1_screen_from_the_action/RESULT.md` line 58: large-q limit 2/q^2 = "the isotropic
  hedgehog G M/L*^2"; FPC1 `FPC1_A2.lean` `gx_inner_limit`, `gx_le_inner`, `chi0_over_two_lam_sq` (G M/L*^2). Also
  QX17C RESULT line 54 (lone Sun, Y excess = G M/L*^2 to 7e-6) and C6P README line 20.

## The algebra (SSG1's own operator, `ssg1_patch.py` lines 52-62 and 96-108)

psi = x0 z + phi; Y = Y(grad psi) linearised is Y = M grad phi, M = diag(m_perp, m_perp, m_par),
m_par = Y'(x0) = 1/(1+x0)^2, m_perp = Y(x0)/x0 = 1/(1+x0); chi = div Y = -m k^2 phi. SSG1's equation
lap psi - chi - (1/2) lap F'(chi) = rho linearises to L0 phi = rho with L0 = -(k^2 (1 - m) + (1/2) k^4 m) (its `L0`).
With q = k L*:
- phantom response    chi/rho        = m/(1 - m + q^2 m/2)  -> 2/q^2      (m-independent)
- auxiliary response  -k^2 phi/rho   = 1/(1 - m + q^2 m/2)  -> (2/m)/q^2
- and exactly chi/rho = m x (-k^2 phi/rho) at every q, because Y = m grad phi. A large-q source kernel c/q^2 is a 1/k^4 Green's function (-r/(8 pi) in space), whose gradient is a constant-magnitude
hedgehog G M c/(2 L*^2). So:

    phantom field Y (SKY1, A2, QX17C, C6P):      G M / L*^2
    auxiliary field grad psi (SSG1):             G M / (m L*^2)
    map:                                         hedgehog_Y = m x hedgehog_psi

SSG1's "nu" is m: its own `SSG1.lean` `yukawa_total` writes lam^2 = L^2 nu/(2 mu), which is A2's L*^2 m/(2(1 - m))
with nu = m, mu = 1 - m (`ssg1_nu_is_m`). Its printed number takes the smallest slope, m_par (the bound over
directions): `hedgehog_over_x0 = ystar (1 + x0)^2 / x0`, ystar = G M/(L*^2 a0) (`ssg1_patch.py` lines 226, 233). So the
factor between the two lanes is 1/m_par = (1 + x0)^2 along the field ((1 + x0) across it), not 1/nu_boost. The reading
"nu = the boost (1 + x0)/x0" gives G M mu(x0)/L*^2, which is below both numbers and matches neither.

## Numerical check (SSG1's committed json, 0.5 Msun, L* = 21.7 / 22.9 pc, a0 = 9.3603e-11 / 1.1312e-10)

Printed hedgehog_over_x0 against three candidates (arithmetic on the json; no solver):

| footing | row | x0 | printed | G M/(m_par L*^2)/x0 | G M/L*^2/x0 | G M/(nu_boost L*^2)/x0 |
|---|---|---|---|---|---|---|
| canonical | S 1 kpc | 19.57 | 3.419e-5 | 3.419e-5 | 8.08e-8 | 7.69e-8 |
| canonical | S 10 kpc | 1.150 | 6.357e-6 | 6.357e-6 | 1.38e-6 | 7.35e-7 |
| canonical | D 30 kpc | 0.332 | 8.453e-6 | 8.453e-6 | 4.77e-6 | 1.19e-6 |
| alt | S 1 kpc | 16.35 | 2.163e-5 | 2.163e-5 | 7.19e-8 | 6.77e-8 |
| alt | D 10 kpc | 1.028 | 4.701e-6 | 4.701e-6 | 1.14e-6 | 5.80e-7 |

All 16 rows (8 per footing) match G M/(m_par L*^2)/x0 to the printed digits; ystar per Msun is 3.16e-6 (canonical),
SSG1's prior "~3e-6 a0 per Msun" is G M/L*^2, i.e. the phantom value.

## Which applies to which question

- The observable extra field of a star (Cassini / planets, wide binaries, any force law test): G M/L*^2 (the Y
  hedgehog). It is independent of m, so it holds both for a star in a host field (linear) and for the lone star
  (QX17C's nonlinear solve).
- The size of a star's fluctuation in the argument of Y = x/(1+x) (SSG1's second-order PT2 correction, which expands
  Y about x0): G M/(m L*^2), as SSG1 used it. grad psi carries an extra (1/2) grad F' piece that cancels in the total
  field G = grad psi - (1/2) grad F'; that is why it is larger by 1/m.

## Graded numbers on the record

None found using the wrong one. Looked at: SSG1 `FROZEN_CRITERIA.md` verdict words (graded on R, not on the
hedgehog; `hedgehog_over_x0` sits under "Scales", reported only), SSG1 json / RESULT / `SSG1.lean` `hedgehog_bound`;
SKY1 RESULT G1 row (Mars 0.173 at L* >= 9.98 pc uses G M/L*^2 for the Sun's excess: right variable); C6P README
(G M/L*^2, Route F agreement); QX17C G2 (y/g* with g* = G M/L*^2); FPC1 A2 Y4 / Y5 (`vs_step` compares the
phantom excess: right variable). No erratum candidate. A wording note only, for any future SSG1 reading: "nu" in SSG1
line 27 means the kernel slope m (m_par for the bound), and the field is grad psi, not the phantom's.

## Lean (`FPC1_A3.lean`, standalone, 17 theorems, exit 0; axioms propext / Classical.choice / Quot.sound, 0 sorryAx)

`chi_eq_m_psi`, `chi_q0`, `psi_q0`, `chi_large_q` (q^2 chi/rho -> 2), `psi_large_q` (-> 2/m), `quartic_green_radial`,
`hedgehogY_of`, `hedgehogPsi_of`, `map_Y_eq_m_psi` (THE MAP), `A2_inner_is_Y`, `A2_inner_psi`, `ssg1_nu_is_m`,
`ssg1_printed_is_psi_par`, `psi_perp_le_par`, `ratio_is_inv_mpar` ((1 + x0)^2), `boost_reading_lt_Y`,
`boost_reading_lt_printed`. Not certified: the 1/k^4 <-> -r/(8 pi) Fourier step (only its radial check). MUTATE
`mutate/FPC1_A3_MUTATE_M1.lean` (map with m^2): FAILS, exit 1, residual goal G M = G M m (`fpc1_a3_mutate.out`).
Build: from fable_independent_2026/lean_2026, `LEAN_NUM_THREADS=2 lake env lean <lane>/FPC1_A3.lean`.
