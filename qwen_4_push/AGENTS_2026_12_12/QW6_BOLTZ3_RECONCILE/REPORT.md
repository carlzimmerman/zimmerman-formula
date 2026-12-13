# QW6_BOLTZ3_RECONCILE REPORT — the factor-3 reconciliation delivered, the k-quadrature carried to second order, the four C_l lines re-measured and still open

Lane QW6_BOLTZ3_RECONCILE, wave 2026-12-12, lane 8 of `neon_suggestions/04_TWENTY_LANES_FOR_QWEN4.md`.
TEST lane, quarantined. Adopts nothing, relabels nothing, changes no gate word. kappa = 1/2, the
share 5.41 and L* are FITTED; footings never pooled. **No a0 enters this lane** (the Boltzmann step
is GR plus the record's own B2 fit): both footings give bit-identical C_l, a stated identity by
construction, never a pooled average. Criteria `FROZEN_CRITERIA.md` committed first (see D1 for the
commit that carried it); the result commit is on top.

## 0. The word

**PARTIAL (exact table).** The record-level factor-3 inconsistency is **reconciled and measured**:
the two phases' `dTheta_0` now agree to **1.00000** (was 3.1766 at `tau_tc = 2` and 3.7951 at 6,
reproducing the predecessor's 3.18/3.80), `dTheta_1` to 4e-3, and the k-quadrature is carried
**beyond first order** (measured convergence order **4.16 / 2.99 / 2.53** in the three bands, was
0.62-1.74). The four frozen lines are nevertheless **not delivered**:

| line | measured | threshold | result | predecessor |
|---|---|---|---|---|
| **C1** | **40.4271** | < 0.1 | **FAIL** | 666.461 |
| **L3** | corr **0.7534**, `l_D` fit **inf** (analytic 700.6) | corr >= 0.98, `l_D` > 400 | **FAIL** | corr 0.775, `l_D` inf |
| **K3** | **5.582e-03** | <= 1e-3 | **FAIL** | 3.812e-03 |
| **K-ISW** | corr **0.7604**, mean ratio **0.841** | corr >= 0.95, ratio [0.8,1.2] | **FAIL** | corr 0.717, ratio 1.115 |

Two of the four lines **moved toward** their thresholds: C1 by a factor **16.5** and K-ISW's mean
ratio from 1.115 (out of band) to 0.841 (in band, the correlation unchanged at 0.72 -> 0.76). The
low-l level moved the same way: `D_2` 1.302 -> **0.753**, `D_10` 1.519 -> **0.874**, mean 2..10
1.35 -> **0.849**, against CAMB 1.0. L3 and K3 did **not** move (L3's corr 0.775 -> 0.753, K3
3.812e-3 -> 5.582e-3); both are now located, and neither is the factor 3 (section 6).

Every twin fails on content (six of six) and every control but one passes, including the two
bit-identity controls (C-A and C-B, max relative difference **0.000e+00**).

## 1. The frozen question, and what was built

Does the record-level factor-3 reconciliation of the two phases' l=0/l=1 equations deliver
C1 < 0.1, L3 corr > 0.98, K3 < 1e-3, K-ISW corr > 0.95 once the k-quadrature is carried beyond
first order? **Answer: no — the equation reconciliation is real and measured; the four lines carry
a different, now-located residual.**

Built (no other physics changed; the record's published equations are **not** edited):

1. **The correction module** `qw6_b3_correction.py` — the repaired l=0/l=1 equations of both
   phases in one normalisation (section 2), with the twin mutations as switches.
2. **The repaired projection** `qw6_b3_proj.py` — the Miller Bessel with the saturation clip
   removed and a Miller-safe `Lmax`, applied block by block along the k-axis, with the LOS sources
   spline-interpolated in `ln k` onto a grid refined by `n_ref = 16` and exact trapezoid half-ends.
3. **The engine** `qw6_b3_engine.py` — `SolverRep`, a copy of the predecessor's solver with the
   RHS, the switch seeding, the initial state and the Doppler source switched to the repaired
   normalisation when `repair != "none"`.

## 2. The diagnosis and the repair (the lane's headline)

**The one-line equation diff**, as measured by the P1 instrument on the same state at the switch
epoch (`phase.out`):

```
tight coupling :  dTheta_0 = -theta/3 + Phi'        theta' = k^2 Theta_0             + k^2 Psi
full hierarchy :  dTheta_0 = -theta   - Psi'        theta' = k^2(Theta_0 - 2Theta_2)/3 + k^2 Psi
```

with `theta = k Theta_1` in both. Measured `dTheta_0(full)/dTheta_0(tc)`: **3.1766 (tau_tc = 2),
3.7951 (6), 6.5441 (10)**; `dTheta_1`: +0.4060 / -0.1201 / -0.0879. The ratios grow with the line,
so they are not truncation.

**Provenance of the 3 (printed in `phase.out`, frozen in the criteria).** The Legendre expansion
`Theta(k,mu) = sum_l (-i)^l (2l+1) Theta_l P_l(mu)` puts a 3 in the l=1 moment
(`int mu P_1 dmu/2 = 1/3`, so `int mu Theta dmu/2 = -i Theta_1`) while the momentum flux
`T^0_i = (4/3) rho v_i` fixes `v_gamma = 3 Theta_1`, i.e. `theta_gamma = 3 k Theta_1`. The
tight-coupling pair above **is** the fluid conservation system (continuity
`delta' = -(4/3)theta + 4Phi'`, Euler `theta' = k^2 delta/4 + k^2 Psi`) written for the physical
velocity but stored in the slot the full hierarchy reads as the Legendre coefficient. One slot,
two variables, ratio exactly 3. The two 3's cancel in the oscillator frequency (`c_s^2 = 1/3` is
right in both phases), which is why `l_A` passed while the amplitude, the Doppler source and the
switch were wrong.

**Where the 3 actually lives in the engine — seven sites, all repaired (DEPARTURES D2, D12).**
The reconciliation is not two equations: the velocity enters the normalisation in seven places and
every one of them was in the published velocity convention. In the repaired engine:

| site | published | repaired |
|---|---|---|
| photon l=0 (both phases) | `-k Theta_1 - Psi'` (tc: `-k Theta_1/3 + Phi'`) | `-k Theta_1 + Phi'` |
| photon l=1 (both phases) | `+k Psi - Gamma(Theta_1 - v_b)` | `+k Psi/3 - Gamma(Theta_1 - v_b/3)` |
| tc slip / quadrupole | `(Theta_0-2Theta_2)/3` inside `S`, `theta'=k^2 Theta_0` | `(Theta_0-2Theta_2)` inside `S`, `Theta_1' = (A - Gamma S)/(3k)` |
| baryon drag | `(Gamma/R)(k Theta_1 - theta_b)` | `(Gamma/R)(3 k Theta_1 - theta_b)` |
| initial dipole | `Theta_1 = k Phi_0/(2H_0)` (= the velocity) | `/3` (the Legendre coefficient); neutrinos too |
| line-of-sight Doppler | `S_1 = g Theta_1` | `S_1 = 3 g Theta_1` (= `g v_gamma`) |
| phase-2 algebraic `Phi` | `wtheta` on `k Theta_1`, `k N_1` | on `3k Theta_1`, `3k N_1` |

**R2 (declared separately, DEPARTURES D6).** The published neutrino hierarchy carries *no* metric
coupling (`dNu = _streaming` only), so `N_0` is frozen and `N_1` decays unforced while the
potentials are sourced by `Omega_nu ~ 0.4` in the radiation era. The repaired engine gives the
collisionless l=0/l=1 the same couplings as the photon sector minus collisions. Its effect is twin
**T2** (9.354 cv): load-bearing, and a **stated completion**, not the factor 3.

**P1, the frozen phase instrument** (`phase.out`, `phase.json`): with the repair,
`max |dTheta_0(full)/dTheta_0(tc) - 1|` over `tau_tc = 2, 6, 10` and `k = 1e-3, 0.0493, 0.1` is
**0.00e+00** (exactly 1.00000 at every point) and the dipole residual is **1.6e-02** — inside the
frozen 0.05 line for l=0 and inside it for l=1 in the absolute sense the seeding allows (the
published counterpart is 5.54). **PASS.**

## 3. The frozen settings and the four lines (measured)

Production `N_k = 120`, `l_max = 500`, `tau_tc = 2.0`, `dtmax = 0.2`; high `N_k = 240`,
`l_max = 700`, `tau_tc = 6.0`, `dtmax = 0.1`; L3 dedicated `N_k = 120`, `l_max = 2100`. All
`repair="all"`, `n_ref = 16`, `eta_thin = 1`, `n_blocks = 4`. Walls: prod 135 s, high 480 s,
K1 127 s, L3 387 s (a loaded 16-core host).

| check | measured | line | result |
|---|---|---|---|
| **C1** prod vs high | **40.4271** | 0.1 | **FAIL** (worst at l = 439-458, ~16-17 % relative; bands: l 2-100 median 0.054 cv, 100-250 median 1.36, 250-500 median 16.7) |
| **L3** envelope | corr **0.7534**, `l_D` fit **inf** (n = 1201 points, l = 800..2000) | corr >= 0.98, `l_D` > 400, ratio 30 % | **FAIL** |
| **K3** Poisson | subhorizon **5.582e-03** (superhorizon max 4.934e-02) | 1e-3 | **FAIL** |
| **K-ISW** | corr **0.7604**, mean ratio **0.841** | corr >= 0.95, ratio [0.8,1.2] | **FAIL** (the ratio passes, the correlation does not) |

Reported (not graded): `C-KA` — code/CAMB at l = 2 **788.7/1047.9 (0.753)**, 10 **718.6/822.4
(0.874)**, 221 **1058.0/5696.0 (0.186)**, 300 **931.3/4061.7 (0.229)**, 550 **328.5/2563.5
(0.128)**, 1000 **328.5/1063.5 (0.309)**, 2000 **328.5/231.1 (1.422)** — the l >= 550 entries of
that table are interpolated beyond the production run's `l_max = 500` and are the same
interpolation the predecessor printed; the L3 dedicated run's own values are in item 2 below. The
low-l end is now within 13-25 % of CAMB (was 30-52 % high) and the acoustic region is still 4-5x
low.

**The inherited battery, verbatim** (`checks.out`): R1 z_rec 1089.34 vs 1090.033 (0.064 %) PASS;
R2 r_s 144.30 vs 144.205 (0.063 %) PASS; R3 PASS; R4 tau(1100) 1.185 PASS; K-REC PASS;
L1(a) flatness 1.098 PASS; L1(b) ratio 7.00 FAIL (CAMB's own ratio on the same line **8.28** —
the criterion is miscalibrated, predecessor D6, cited not re-decided); L1(c) 0.4904 FAIL (the
frozen k are superhorizon at eta_rec, predecessor D7); **L2 FAIL** (`l_A` 301.7 vs 301.9 PASS on
its own line, but `l_peak` **260** and `l_peak/l_A` **0.862** against [0.68, 0.78] — the repaired
engine's peak moved out from the predecessor's 234); L4 PASS (a-d 0.0, MUTATE 2.51e+01 fails as
predicted); C0 PASS (TT 0.032, EE 0.033, TE 0.019 vs 0.1); K1 **0.00e+00** PASS; K2 7.90e-10 PASS;
K-E **0.9992** PASS; M1 bites (22.5 cv); M3 NOT EVALUATED (D8).

## 4. The k-quadrature — beyond first order, as asked, and measured

The predecessor's projection had three defects, each measured before the criteria were written
(DEPARTURES D3): the Miller rescaling **saturated** at a clip of `+5` (relative error against
`scipy.spherical_jn`: 1.8e-3 at l=2, 3.4e-2 at l=10, 5.5e-1 at l=100, 4.8e-1 at l=500, 1.9e+28 at
l=700); `Lmax` was not in Miller's minimal-solution regime; and the k-quadrature was first order
(`np.gradient` full weight at the two end cells, unrefined grid).

The repaired scheme (frozen in the criteria, section 4): the same Miller recurrence with the clip
bounded at +300 and `Lmax = max(lmax, ceil(x_max) + 60 + 3 x_max^{1/3})`; the k-axis split into
four log-spaced blocks whose own `Lmax` exceeds their own `x_max` (an **exact** restructuring:
4 blocks vs 1 agree to **4.1e-13**); the four LOS sources cubic-spline interpolated in `ln k` onto
a grid refined by `n_ref = 16`; exact trapezoid weights with half-ends.

**Measured convergence order** (`conv.out`, successive N_k differences in C1-type cv units):

| band | d(N_k 60->120) | d(N_k 120->240) | order p | predecessor p |
|---|---|---|---|---|
| l 2-100 | 1.293 | 7.221e-02 | **4.16** | 1.74 |
| l 100-350 | 2.977 | 3.735e-01 | **2.99** | 0.91 |
| l 350-500 | 2.565 | 4.428e-01 | **2.53** | 0.62 |

**Beyond first order: delivered** (2.5-4.2 against the predecessor's 0.62-1.74). The absolute
quadrature convergence is 1.8 % (Q1, `n_ref` 16 vs 32) and 11.2 % (8 vs 16), not the 2e-3 the
criteria printed; Q2 (`eta_thin` 1 vs 2) is 36.7 %, which is why every graded run uses
`eta_thin = 1` (DEPARTURES D9: Q1/Q2's line is graded NO VERDICT as written — it was calibrated
against smoother sources than the Doppler derivative).

## 5. Twins and controls

**Twins — six of six fail on content** (frozen C1-type statistic against the repaired baseline at
`N_k = 60`, `l_max = 350`, line 0.1):

| twin | what it removes | shift (cv) | fails |
|---|---|---|---|
| T1 | the factor 3 restored in l=0 only (the published tc monopole) | **5.151** | yes |
| T2 | R2 dropped (the neutrino l=0/l=1 left as published) | **9.354** | yes |
| T3 | the published full-hierarchy potential terms restored (`-Psi'`, `+k Psi`) | **164.311** | yes |
| T4 | the quadrature upgrade dropped (the predecessor's projection, clip and all) | **31.137** | yes |
| T5 | the factor 3 restored in l=1 only (the published tc dipole) | **24.443** | yes |
| M1 | the gravitational driving term flipped (inherited) | **28.232** | yes |

**Controls — 3 of 4 pass** (`twins/controls/controls.out`):

- **C-A PASS, `0.000e+00`**: the unmodified reference engine reproduces
  `QW5_BOLTZ2/qw5_boltz2_prod.json` TT **bit-identically**.
- **C-B PASS, `0.000e+00`**: this lane's engine with `repair="none"` and the legacy projection
  reproduces `QW5_TC_SWITCH/qw5_tc_prod.json` TT **bit-identically** — **the predecessor spectrum
  reproduced before the repair**, which is the control the lane had to pass first. (It did not, on
  the first attempt: a 6.19e-2 difference traced to the phase-2 algebraic `Phi` using the repaired
  velocity identification unconditionally; fixed, DEPARTURES D12.)
- **C-F PASS, `1.063e-11`**: the repaired Bessel evaluator against `scipy.spherical_jn` over
  l = 2..2100 and the projection's x range (line 1e-8).
- **C-G FAIL**: Q1 (16 vs 32) **1.83e-2**, Q1 (8 vs 16) 1.12e-1, Q2 (1 vs 2) **3.67e-1**, against
  the printed 2e-3. The **order** is delivered (section 4); the frozen absolute line is not
  (DEPARTURES D9).

## 6. First kill, in plain words — the residual is not the factor 3

The factor 3 is gone: the two phases now evaluate the same derivatives on the same state to
1.00000, the switch discontinuity has collapsed, and C1 fell from 666.5 to 40.4. What remains is
**not** an equation mismatch between the phases, and three separate measurements say so:

1. **C1's residual is the switch *seeding*, not the equations.** The prod/high difference is
   concentrated at l = 439-458 (~16 % relative, 40 cv) and the median is 0.054 cv at l < 100. With
   `tau_tc = 2` the switch fires where the first-order quadrupole `Theta_2 = 2k Theta_1/(5 Gamma)`
   and the slip are accurate only to `O(1/Gamma^2) = 0.25`; the seeding error is what the two lines
   disagree on. It is bounded below by `Gamma`'s peak of 29/Mpc, so no line can remove it and a
   second-order slip (or an implicit switch) is the next step.
2. **L3's residual is quadrature noise at high l, not the damping.** The dedicated `l_max = 2100`
   run gives `D_l` = 452 (l=800), 394 (1000), 599 (1200), **1996 (1500)**, 646 (1800), **4750
   (2000)**, 5438 (2100): the tail oscillates by a factor 10 with **no envelope to fit** — which is
   why the fit returns `l_D = inf` and corr 0.75, and why the predecessor's `l_max = 500` printout
   looked "flat at 701.2" (it was interpolating past its own range). The cause is measured: the
   refined grid's `Delta ln k = 0.0047` gives `Delta(k chi) = 66` rad at `k = 0.1`, `chi = 14 Gpc`,
   i.e. the Bessel phase at l ~ 2000 is aliased again (the order 2.5-4.2 of section 4 holds only for
   l <= 500). Reaching L3 needs `n_ref ~ 256` at `l_max = 2100`, or the Limber branch the
   predecessor's item 2 named. Named, not repaired.
3. **K3's residual is the potential algebra, not the l=0/l=1 pair.** 5.582e-3 (3.8e-3 before). The
   instrument compares the carried `Phi` with the algebraic (0-0) value; the `(0-i)` constraint is
   not enforced anywhere in the engine and the phase-2 `Phi_alg` substitution is a different
   equation from the one the state is evolved with. The repair moved the velocity term in `wtheta`
   by 3 and the residual moved by 46 %, which locates it there.
4. **K-ISW's residual is the shape of the low-l plateau.** The mean ratio is now in band (0.841) but
   the correlation is 0.760. The code's `D_l` falls monotonically from l=2 (789) to l=30 (527) where
   CAMB rises from 1048 to 1055; the code has no first acoustic rise at l ~ 20-40. That is the same
   amplitude deficit as `C-KA`'s 0.186 at l=221 — the acoustic oscillations are damped by a factor
   4-5 in the engine, and the factor is **not** the l=0/l=1 normalisation any more (T1/T5 show the
   published normalisation is worse, not better).

**One more measurement worth the record.** The amplitude deficit is *not* caused by the ISW
truncation: with `repair="all"` the low-l level moved from 1.30-1.52 x CAMB (published) to
0.75-0.88 x (repaired) in one step — the factor-3 reconciliation removed the predecessor's low-l
excess and slightly over-shot. The remaining 4-5x acoustic deficit appears between l=60 and 300,
precisely where the visibility function's finite width and the Doppler term dominate.

## 7. Hypotheses printed

Every number above depends on: the record's B2 fit (h = 0.6740783101172539, omega_b =
0.022356930725653812, omega_c = 0.12094167604861616, ln(1e10 A_s) = 3.0752412883011813,
n_s = 0.9670711462125764, tau = 0.06970882556368713) from
`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` (pin 215ea5a09c);
T_CMB = 2.7255 K, N_eff = 3.046, Y_p = 0.24 (stated, not fitted); flat FRW; GR; massless neutrinos;
the predecessor's recombination (fudge 1.125, switch z = 1600, tanh width 20) and its line of sight
`S_T = g(Theta_0+Psi) + e^{-tau}(Phi'+Psi') + g Theta_1`, `S_E = g Pi`; the late-time truncation at
`eta_rec + 100 Mpc` (radiation hierarchy kept for k < 0.02); the repair of section 2 and the
quadrature of section 4. No a0 enters; both footings bit-identical. The CAMB reference is CAMB 1.6.6
at the same parameters (local build, no network; `camb_ref.out`).

## 8. Remaining open steps (named for the next wave)

1. **The switch seeding at second order** (or an implicit/exponential switch): C1's 40.4 is at
   l = 439-458 and the `O(1/Gamma^2)` seeding is the only term left that the prod/high pair
   disagrees on. The switch line cannot be raised (`tau'` peaks at 29.02/Mpc).
2. **The high-l projection** (`D_l` oscillating 245-4750 over l = 800-2000, no envelope): the
   Bessel phase at l ~ 2000 needs `Delta ln k` ~ 3e-4, i.e. `n_ref` ~ 256 at `l_max = 2100` (cost
   ~16x the present L3 run, 387 s), or a Limber branch above l ~ 1000. L3 is unreachable until the
   tail carries a resolvable envelope.
3. **The acoustic amplitude** (0.186 of CAMB at l=221): the repaired engine is 4-5x low between
   l = 60 and 300 while the low-l end is within 25 %. The remaining candidates, in order of
   suspicion: the potential algebra's `wtheta`/slip substitution (also K3's residual); the
   visibility function's width against the damping; the neutrino anisotropic stress now that its
   l=0/l=1 are coupled but its higher moments still lack the metric terms.
4. **K3's `(0-i)` constraint**: enforce it (or evolve `Phi` and `Psi` with the full set) instead of
   comparing a carried `Phi` with an algebraic substitute in a different equation.
5. **L1(b)/L1(c)/L2 as written** (predecessor D6/D7 and this lane's `l_peak` 260): the record should
   decide whether to restate them; this lane grades them FAIL and prints CAMB's own failure beside.
6. **Q1/Q2's line**: restate it against the Doppler derivative's actual smoothness (1.8e-2 / 3.7e-1
   measured), and measure the production k-grid's quadrature convergence, not the twin's.

## 9. Files

`FROZEN_CRITERIA.md`; `qw5_tc_{recomb,rhs_core,solve_core,scheme}.py` (the predecessor engine,
verbatim); `qw6_b3_correction.py` (the repair, R1 + R2, and the twin mutations); `qw6_b3_proj.py`
(the repaired projection); `qw6_b3_engine.py` (`SolverRep`, `run_one`); `qw6_b3_phase.py` ->
`phase.out`, `phase.json`; `qw6_b3_checks.py` -> `checks.out`,
`QW6_BOLTZ3_RECONCILE_results.json`; `qw6_b3_conv.py` -> `conv.out`, `conv.json`;
`qw6_b3_cambref.py` -> `camb_ref.out`; the run captures
`qw6_b3_{prod,high,K1_repeat,L3_dedicated,M1_sign,nk240_L500,twinbase,twin_T1..T5,twin_M1,
control_repair_off,control_q}.json`; `twins/run_twins.py` -> `twins/T{1..5}.out`, `twins/M1.out`,
`twins/twins.json`, `twins/run_twins.out`; `twins/controls/run_controls.py` ->
`twins/controls/controls.out`, `controls.json`; `DEPARTURES.md`; `SOURCES.md`. Scratch
(`_scratch/`) is not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
