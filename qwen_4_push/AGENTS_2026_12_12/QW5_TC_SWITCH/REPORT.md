# QW5_TC_SWITCH REPORT — the tight-coupling switch: the first-order treatment built and measured, the floor not delivered, the root cause found and measured

Lane QW5_TC_SWITCH, wave 2026-12-12. TEST lane, quarantined. Adopts nothing, changes no gate
word. kappa = 1/2, the share 5.41 and L* are FITTED; footings never pooled. **In this lane a0 does
not enter** (the Boltzmann step is GR plus the record's own B2 fit): both footings give identical
C_l by construction, a stated identity, never a pooled average. Criteria `FROZEN_CRITERIA.md`
committed alone first (`ed0969c132`); result commit on top.

## 0. The word

**PARTIAL (exact table).** The first-order tight-coupling scheme is built, frozen, run, and
converged in `dt`; every twin fails on content and every control passes (C-A reproduces the
predecessor's committed production spectrum to 1.2e-16). **The floor is NOT delivered:** T1 (the
switch instrument) and T2 fail, C1 = 666.5 fails, L3 fails, L1(b) and L1(c) fail as written, K3
and K-ISW fail. What passes: R1-R4, L2, L4, C0, K-REC, K1, K2, K-E, L1(a).

**The measured answer to the frozen question is a negative result with a named mechanism:** the
residual at the switch is **not** a truncation error of the tight-coupling expansion and **cannot**
be removed by any switch line — it is an **inconsistency between the two phases' equations of
motion**, measured on the same state at the same epoch: the tight-coupling monopole is
`dTheta_0 = -theta/3 + Phi'` while the full hierarchy's is `dTheta_0 = -theta - Psi'`, and the
tight-coupling dipole is `theta' = k^2 Theta_0 + k^2 Psi` while the full dipole is
`theta' = k^2 (Theta_0 - 2 Theta_2)/3 + k^2 Psi`. The ratio `full/tc` is **3.18 at k = 0.05,
3.80 at tau_tc = 6 and 6.54 at tau_tc = 10** — it does not fall as the line rises, it grows
(`phase_check.out`). No first-order slip, no `tau_tc = 40-100` and no implicit swap can remove a
factor 3 in the equations. That is the finding this lane delivers, with the numbers.

Beside it, two positive numbers: the improved scheme puts the **low-l plateau at CAMB's own
level** (`D_2` ratio **1.002**, `D_10` ratio 1.150, mean l = 2..10 **1.128**; the SW level ratio
8.43 against CAMB's own 7.51 on the same miscalibrated line), so the predecessor's 2.0-2.3x low-l
excess is **removed**; and the superhorizon drift now **matches the analytic tight-coupling
expectation** at k = 3e-3 and 1e-2 (ratio to analytic 0.94 and 1.11) — the low-l excess was
numerical, not physical.

## 1. What was built and why this scheme (as frozen, section 3 of the criteria)

Three changes to the predecessor's engine, no others:
**(a)** the momentum-conserving photon-baryon drag: `Theta_1' += -Gamma(Theta_1 - v_b)` in the
photon Euler equation (the reference carries `+Gamma(Theta_1 - v_b)`, an anti-drag that violates
the exchange; declared D1, and kept selectable as twin X3 so its effect is measured rather than
asserted: shift **85.2 cv**);
**(b)** a **first-order** tight-coupling phase: the algebraic slip
`S = (R/(1+R))[k^2((Theta_0 - 2Theta_2)/3 - c_b^2 delta_b) + H theta_b]/Gamma`, the algebraic
quadrupole `Theta_2 = 2k Theta_1/(5 Gamma)` and `E_2 = Theta_2/9`, with the joined
`(theta_g', theta_b')` pair (this is the standard first-order expansion; the slip term restores
`c_s^2 = 1/(3(1+R))` identically, and the `-2Theta_2/3` term is the viscosity channel);
**(c)** an **adaptive step**: `dt = min(dtmax, 0.1*2pi/max k, cfl/(Gamma(1+1/R)))` in the full
phase only, `cfl = 0.25`, because the stiff rates of the full hierarchy are the slip relaxation
`Gamma(1+1/R)` and the quadrupole damping `Gamma`.

Which and why, printed before the runs (criteria section 3): the **first-order slip** was chosen
over a `tau_tc = 40-100` line because **that line cannot exist in this history** — `tau'` peaks at
**29.02 /Mpc** at z = 8000, the top of the recombination table, so a line of 40-100 never fires
(measured, `phase_check.out` and the recombination table); over an implicit/exponential swap
because once the stiffness is respected by (c) the explicit RK4 is stable and the frozen K2 control
tests *this* integrator's RHS against its own trajectory (K2 passes at 7.92e-10), and because a
global `dt < 2.8/Gamma_max` costs ~6e5 steps per run (measured in development: 594,184 steps,
323 s for one N_k = 60 run) and buys nothing.

The scheme is **dt-converged**: at N_k = 60, l_max = 350, `cfl` 0.25 vs 0.08 changes `D(221)` by
0.03 % and `D(550)` by 0.06 % (`qw5_tc_dt_2.0_0.25.json` vs `..._0.08.json`); the same test at
`tau_tc = 6` gives 0.03 % / 0.05 %.

## 2. The frozen check table (inherited verbatim; measured on the improved scheme)

| check | measured | line | result |
|---|---|---|---|
| **L4** Lean DRV1 reductions | 0.000e+00 (a-d); MUTATE L4e 2.511e+01 | 1e-12; L4e must fail | **PASS** |
| **R1** z_rec | 1089.34 vs CAMB 1090.033 (0.064 %) | 2 % | **PASS** |
| **R2** r_s | 144.30 vs 144.205 (0.063 %) | 5 % | **PASS** |
| **R3** helium | 5901 / 2491 / he_e(1500) = 0.0000 | [5000,7000]/[1800,2800]/<=0.01 | **PASS** |
| **R4** tau(1100) | 1.185 | [0.5, 2.0] | **PASS** |
| **K-REC** x_e vs CAMB Recfast | ratios 1.0003..0.9385 | each in [0.90,1.10] | **PASS** |
| **L1(a)** flatness | 1.110 | <= 1.30 | **PASS** |
| **L1(b)** SW level | mean D_l(2..10) = 1.0044e-09 vs A_s T0^2 = 1.1913e-10 (ratio **8.43**) | 25 % | **FAIL** — criterion miscalibrated: **CAMB's own ratio on the same line is 7.51** (predecessor D6); the code now sits at CAMB's level, 12 % high |
| **L1(c)** frozen conservation | max |ratio-1| = **3.649** (k=1e-3: 3.021; 3e-3: 0.153; 1e-2: 3.649) | 0.02 | **FAIL** as written (predecessor D7: both frozen k are superhorizon at eta_rec); the physical window is section 4 below |
| **L2** acoustic scale | l_A 301.7 vs 301.9 (0.06 %); **l_peak 234**; l_peak/l_A 0.776 | 15 %, [200,260], [0.68,0.78] | **PASS** |
| **L3** Silk envelope (l_max 2100) | l_D fit = **inf** (no damping in the fit range; corr **0.775**), analytic 700.6 | corr >= 0.98, l_D > 400, 30 % | **FAIL** |
| **C0** record's CAMB check re-run | TT 0.032, EE 0.033, TE 0.019 | 0.1 (record 0.018/0.026/0.019) | **PASS** |
| **C1** production vs high | TT **666.461** | 0.1 | **FAIL** |
| **K1** no-op | 0.00e+00 | 1e-10 | **PASS** |
| **K2** RHS vs trajectory | 7.92e-10 | 1e-8 | **PASS** |
| **K3** Poisson residual | subhorizon **3.812e-03**; superhorizon 0.981 | 1e-3 | **FAIL** |
| **K-E** TE vs CAMB | 0.9988 | 0.9 | **PASS** |
| **K-ISW** low-l vs CAMB | corr **0.717**, mean ratio **1.115** | corr >= 0.95, ratio [0.8,1.2] | **FAIL** (the ratio now passes; the correlation does not) |
| **T1** switch instrument | raw **3.020**, robust **0.4767** at tau_tc=2; raw 2.391, robust 0.7248 at 6 | 0.05 on both | **FAIL** |
| **T2** switch at fixed settings | **443.209** | 0.1 | **FAIL** |
| **T4** low-l (reported) | D_2 **1.002**, D_10 **1.150**, mean 2..10 **1.128** (CAMB) | — | predecessor's 2.0-2.3x excess **removed** |

**C-KA (reported, not graded)** — this code against CAMB, muK^2: l=2 **1049.8/1047.9 (1.002)**,
l=10 945.9/822.4 (1.150), l=221 1655.8/5696.1 (**0.291**), l=300 571.1/4061.7 (0.141), l=550
701.2/2563.6 (0.274), l=1000 701.2/1063.6 (0.659), l=2000 701.2/231.0 (3.035).
The low-l end is now right and the acoustic amplitude is 3.4x low; the tail above l = 550 is flat
in D_l (701.2 at 550, 1000 and 2000) — a defect of the high-l tail under this scheme, named in
DEPARTURES D6, not repaired here.

**T3 (superhorizon, reported)** — `sw_cons.out`, `QW5_TC_SWITCH_results.json` T3. At k = 1e-3 the
drift across `k eta = 0.3 -> 1.0` is **-0.756** (analytic tight-coupling `exp(-(k eta)^2/2)`:
-0.366; ratio 2.07); at k = 3e-3 **-0.344** (analytic -0.366; ratio **0.94**); at k = 1e-2
**-0.407** (ratio **1.11**). So for the two modes that cross near or after recombination the
superhorizon evolution matches the analytic expectation to 6-11 %, and the low-l plateau sits at
CAMB's level: **the predecessor's 2.0-2.3x low-l excess was numerical** (the anti-drag sign plus
the k-quadrature; see D1 and section 5), not a physical defect of the model.

**M1/M2/M3 (inherited mutations).** M1 (driving-term sign flipped) bites: shift 2686.95 cv
(flatness 1.070, level ratio 9.21 — the row it guards, L1(b), already fails as written).
**M2 (neutrino octupole dropped) now bites: max shift 0.162 cv** — the predecessor recorded M2
NOT EVALUATED because its truncation diverged; under this scheme the mutation is finite and bites,
so the octupole is now tested. **M3** (QW4 recombination) reproduces the predecessor exactly:
z_rec 1282.3, r_s 129.4, l_A 337.2, l_peak 235 — R1 fails as predicted, L2 does not (D10 there).

## 3. The switch instrument in detail (`conv.out`, `conv.json`)

Frozen-k transfer error at `k_f = 0.04929378755478858 /Mpc`, single-k runs, l_max = 900, `dt = 0.05`
with the stiffness guard. Raw maximum over l = 560..820 and the robust maximum (only l with
`|Delta_l^(10)| >= 10 %` of the band maximum, 122 l used):

| tau_tc | raw max |ratio-1| | robust max |ratio-1| |
|---|---|---|
| 2.0 | 3.020 | 0.477 |
| 4.0 | 3.968 | 0.867 |
| 6.0 | 2.391 | 0.725 |
| 20.0 (reported, not graded) | 1.666 | 0.872 |

The predecessor measured 3.657 (raw) at tau_tc = 2 against a tau_tc = 10 reference; this lane
measures 3.020 with the improved scheme — the same class, ~20 % smaller. **T1 fails, and the
tau_tc = 20 row shows why no line can pass it: two high lines disagree by 87 %, so the instrument
has no converged reference at all.** That is the measurement that turned the lane from "raise the
line" to "the phases disagree" (DEPARTURES D2).

**T2** (the same switch at fixed settings, N_k = 120, l_max = 500, dtmax = 0.2): **443.2 cv**
between `tau_tc = 2` and `tau_tc = 6`. The predecessor's C1-type number for its production/high
pair was 134.1; the switch term alone is now measured at 443.

## 4. The root cause, measured (`phase_check.out`, `phase_check.json`)

On the **same state at the same epoch**, the two phases' derivatives:

| tau_tc | k [/Mpc] | dTheta_0 (tc) | dTheta_0 (full) | full/tc |
|---|---|---|---|---|
| 2.0 | 0.001 | +1.173e-04 | -2.406e-04 | **-2.05** (sign) |
| 2.0 | 0.0493 | -1.471e-02 | -4.674e-02 | **3.18** |
| 2.0 | 0.100 | -1.786e-02 | -5.491e-02 | **3.08** |
| 6.0 | 0.0493 | -1.312e-02 | -4.977e-02 | **3.80** |
| 10.0 | 0.0493 | -4.311e-03 | -2.821e-02 | **6.54** |

and the dipole `dTheta_1`: full/tc = 2.46 at k = 0.01, **0.449** at k = 0.0493, **0.270** at
k = 0.1 (tcl = 2). The ratio is O(1), it changes sign at low k, and it **grows** with the line.
A truncation error is O(k/Gamma) and must shrink; this does not. The two equations are:

    tight coupling :  dTheta_0 = -theta/3 + Phi'          theta' = k^2 Theta_0 + k^2 Psi
    full hierarchy :  dTheta_0 = -theta   - Psi'          theta' = k^2(Theta_0 - 2Theta_2)/3 + k^2 Psi

with `theta = k Theta_1` in both. The difference is a factor 3 in the `Theta_0`/`theta` coupling
and a sign difference in the potential term; both cannot be the same physical equation. This is
**not** a switch parameter: it is the record's own published l = 0 and l = 1 equations, and the
repair belongs there (a record-level correction, not a lane-level one). It also explains the
amplitude: the full phase — where the whole of recombination is integrated — carries the 3x
coupling, and the acoustic amplitude comes out at 0.29 of CAMB's while the low-l plateau (set
before the switch, in the tight-coupling phase) now sits at CAMB's level.

**Why the first-order slip does not help (as a matter of principle, printed).** The slip changes
the `O(1/Gamma)` terms inside the tight-coupling phase. The discontinuity above is `O(1)` and sits
in the leading terms of both phases. A refinement of the expansion cannot repair a mismatch between
two different equations.

## 5. Convergence study (`conv.out`, `conv.json`) — C1 is the k-quadrature

| sweep | statistic |
|---|---|
| N_k 120 vs 60 (l_max 500, tc 2, dt 0.2) | **111.70** |
| N_k 240 vs 120 | **63.81** |
| N_k 240 vs 60 | 166.87 |
| convergence order p (N_k): l = 2..100 **1.74**; 100..350 **0.91**; 350..700 **0.62** |
| l_max 500 vs 350; 700 vs 500 (N_k 120) | **0.000e+00** (truncation, not approximation — as the predecessor found) |
| the frozen pair (prod N_k 120/L 500/tc 2/dt 0.2 vs high N_k 240/L 700/tc 6/dt 0.1) | **C1 = 666.46** |

Two independent terms make up C1: the switch (T2 = 443.2, section 3) and the k-quadrature
(63.8-111.7 between successive N_k). Both fail the 0.1 line on their own. The k-quadrature is
**first order at best** (0.62-1.74), so reaching 0.1 by brute force would need `N_k ~ 5e4` — the
predecessor's named open step 3, unchanged and now re-measured.

## 6. Twins and controls (criteria section 6)

| id | measured | result |
|---|---|---|
| **X1** switch disabled (full hierarchy from eta_start) | **NOT EVALUATED** — the stiffness guard makes it unaffordable: at `eta_start` the baryon-photon ratio is `R = 6.7e-05`, so the slip relaxation rate `Gamma(1+1/R)` gives `dt = 5.7e-07 Mpc` and ~1.6e6 steps to reach `eta = 1` (~1e7 for the run). Measured `5.738e-07` at `eta = 0.0455` (`R = 6.661e-05`), `1.013e-03` at `eta = 60`. The mutation is not merely different, it is unusable — which is itself the reason a tight-coupling phase exists (D9). | **NOT EVALUATED** (criterion not evaluable as frozen) |
| **X2** slip sign flipped | shift **16.589 cv** | **FAILS as predicted (bites)** |
| **X3** legacy anti-drag restored | shift **85.192 cv** (l_peak 229 -> 198) | **FAILS as predicted (bites)** |
| **X4** zeroth-order tight coupling | shift **49.961 cv**; `l_peak` 229 -> 229; and the predecessor's 366 % class **re-measured with the zeroth engine: raw 3.477, robust 0.704** (the predecessor measured 3.657 raw — 5 % agreement, `twins/X4_T1_zeroth.json`) | **FAILS as predicted (bites)** |
| **C-A** reference engine vs committed `QW5_BOLTZ2/qw5_boltz2_prod.json` | TT max relative difference **0.000e+00** (bit-identical) | **PASS** |
| **C-B** K1 no-op on the improved scheme | 0.00e+00 | **PASS** |
| **C-C** K2 on the improved RHS | 7.92e-10 (h=0.005), 3.17e-09 (h=0.0025) | **PASS** |
| **C-D** L4 reductions | L4a-d 0, L4e fails as predicted | **PASS** |

## 7. First kill, in plain words

**The two phases solve different equations.** At the switch the tight-coupling monopole and dipole
derivatives differ from the full hierarchy's by factors 3.1-3.8 (and by a sign at low k), and the
mismatch grows with the switch line instead of shrinking. The measured switch error (T1 raw 3.02,
robust 0.477; T2 443 cv) is that mismatch, not the truncation the predecessor named. Secondary:
the k-quadrature is first order (C1 alone would still fail at 63.8-111.7); the high-l damping tail
is flat in D_l above l ~ 550 (L3's fit returns no damping, corr 0.775, C-KA ratio 3.0 at l = 2000);
and K3's Poisson residual (3.8e-3) is 3.8x the line.

## 8. What the record can and cannot take from this

- **Take:** the first-order slip treatment, written out, frozen before the runs, dt-converged,
  with twins that bite and controls that pass; the measurement that the switch residual **does not
  fall with the line** (tau_tc = 6 gives 0.725 robust, tau_tc = 20 gives 0.872) and the
  phase-consistency numbers that explain it (3.18/3.80/6.54 in dTheta_0; sign flip at k = 1e-3);
  the momentum-conserving drag correction and its measured effect (85.2 cv); the removal of the
  low-l excess (D_2 ratio 1.002 against CAMB, mean 2..10 1.128, superhorizon drift within 6-11 %
  of the analytic expectation at k = 3e-3 and 1e-2); a biting neutrino-octupole twin (0.162 cv)
  where the predecessor had a divergent one; and C0 reproduced (0.032/0.033/0.019).
- **Do not take:** any claim that the switch is fixed, that C1 or the floor is delivered, that the
  acoustic amplitude is right (0.29 of CAMB at l = 221), that the damping envelope is reproduced
  (l_D fit = inf), or that the frozen L1(b)/L1(c) rows are meaningful as written (predecessor D6,
  D7 — cited, not re-decided).
- **The repair the record needs (named, not done here):** reconcile the l = 0 and l = 1 equations
  of the two phases — one of them carries an extra factor 3 in the `Theta_0`/`theta` coupling. That
  is a correction to the published hierarchy (the record's own equations), outside this lane's
  scope; every downstream C_l number depends on it.

## 9. Remaining open steps (named for the next wave)

1. **The l = 0 / l = 1 equation reconciliation** (top item): decide which of the two forms is
   correct — the tight-coupling `-theta/3 + Phi'`, `k^2 Theta_0 + k^2 Psi`, or the hierarchy's
   `-theta - Psi'`, `k^2(Theta_0 - 2Theta_2)/3 + k^2 Psi` — and re-integrate. The factor 3 is
   measured; the resolution is a record-level equation correction.
2. **The k-quadrature** (first order, C1 63.8-111.7): a per-l adaptive k-integration or the Limber
   approximation above l ~ 200, before C1 can be attempted.
3. **The high-l damping tail**: D_l is flat above l ~ 550 (701.2 at 550/1000/2000), so L3's
   envelope fit has no damping to measure (corr 0.775). Re-measure after item 1.
4. **K3's Poisson residual** (3.812e-03, 3.8x the line) — the algebraic-Phi substitution in the
   late-time phase is the candidate.
5. **The acoustic amplitude** (0.29 of CAMB at l = 221, 0.14 at l = 300) — follows item 1.
6. **Twins at full production settings** (they were run at N_k = 60, l_max = 350 for cost, D7).
7. **L1(b)/L1(c) as written** (predecessor D6, D7): the record should decide whether to restate
   them; this lane reports CAMB's own failure beside them and grades them FAIL as frozen.

## 10. Hypotheses printed

Every number above depends on: the record's B2 fit (h = 0.6740783101172539, omega_b =
0.022356930725653812, omega_c = 0.12094167604861616, ln(1e10 A_s) = 3.0752412883011813,
n_s = 0.9670711462125764, tau = 0.06970882556368713) from
`closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json` (pin 215ea5a09c);
T_CMB = 2.7255 K, N_eff = 3.046, Y_p = 0.24 (stated, not fitted); flat FRW; GR; massless neutrinos;
the predecessor's recombination (fudge 1.125, switch z = 1600, tanh width 20) and its line of
sight `S_T = g(Theta_0+Psi) + e^{-tau}(Phi'+Psi') + g Theta_1`, `S_E = g Pi`; the late-time
truncation at `eta_rec + 100 Mpc` (radiation hierarchy kept for k < 0.02); the scheme of criteria
section 3. No a0 enters; both footings identical. The CAMB reference is CAMB 1.6.6 at the same
parameters (local build, no network).

## 11. Files

`FROZEN_CRITERIA.md` (ed0969c132); `qw5_tc_recomb.py` (background + RECFAST-type history, copied
from the predecessor), `qw5_tc_rhs_core.py` (the reference RHS + Lean reductions, copied),
`qw5_tc_solve_core.py` (the reference solver, copied), `qw5_tc_scheme.py` (the scheme, the
SolverTC, `run_one`); `qw5_tc_conv.py` -> `conv.out`, `conv.json`,
`qw5_tc_conv_nk{60,120,240}.json`, `qw5_tc_conv_L{350,700}.json`, `qw5_tc_conv_tc6.json`;
`qw5_tc_checks.py` -> `checks.out`, `QW5_TC_SWITCH_results.json`, `qw5_tc_{prod,high,K1_repeat,
M1_sign,M2_nooct,M3_legacy,L3_dedicated}.json`; `qw5_tc_phase_check.py` -> `phase_check.out`,
`phase_check.json`; `qw5_tc_sw_cons.py` -> `sw_cons.out`; `qw5_tc_cambref.py` -> `camb_ref.out`;
`twins/run_twins.py` -> `twins/X{1..4}_*.out` + `.json`, `twins/X4_T1_zeroth.json`,
`twins/m3_legacy_recomb.py`; `twins/controls/run_controls.py` -> `twins/controls/controls.out`,
`controls.json`; the development `dt`-convergence captures `qw5_tc_dt_*.json`; `DEPARTURES.md`;
`SOURCES.md`. Scratch (`_scratch/`, `_scratch_*.log`) is not committed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
