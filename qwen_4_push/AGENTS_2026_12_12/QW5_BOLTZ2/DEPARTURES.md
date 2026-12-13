# QW5_BOLTZ2 DEPARTURES (D1..D12)

Departures from `FROZEN_CRITERIA.md` (commit 0296028457).  **No threshold was moved after a
run.**  Each entry is either (a) a criterion adopted in a corrected form at the freeze, with the
reason and the numbers printed, or (b) an implementation/instrument choice that the frozen text
did not fix.  Where a criterion turned out to be wrong *as written*, the row is graded NO VERDICT
and the evidence is printed beside it — the frozen number is never quietly replaced.

## D1 (criterion form, adopted at the freeze). L2 is graded in QW4's corrected form.

QW4_BOLTZ's original freeze compared `l_peak` directly with `l_A` (10 % tolerance, `l_A` in
[200, 240]); its own pre-grade correction D1 replaced that with the CAMB-relative form now frozen
here: `l_A` within 15 % of CAMB's 301.866, `l_peak` in [200, 260], `l_peak/l_A` in [0.68, 0.78].
Adopted because the standard first peak sits near 0.72 `l_A` (the phase shift), so the original
form could not be passed by a correct code.  No number moved: this is the form frozen before any
C_l existed in this folder.

## D2 (the recombination closed form; development note, before the freeze).

Two RECFAST-type forms were implemented and measured against CAMB's Recfast before the criteria
were committed:
 (a) the escape-probability-alone form `C = 1/(1 + K Lambda_2s n_H(1-x))`, `K = lambda_alpha^3/(8 pi H)`,
     leaves the solution tracking Saha — measured on the same machinery: `x_e(1300) = 0.187`,
     `x_e(1200) = 0.022`, `x_e(1100) = 0.001`, against CAMB's 0.562, 0.323, 0.145 (the same ODE
     with the fate probability instead gives 0.408, 0.146, 0.031, and the final module — fate
     probability, the x_e x_H recombination term and the helium electrons — gives 0.569, 0.326,
     0.145).  So the escape form multiplies both terms of the bracket by a
     factor of order 0.2-0.4, so the solution still tracks Saha's clock: with x_e(1200) = 0.022
     against CAMB's 0.323 the recombination is over where CAMB's has barely begun, so a visibility
     peak near z ~ 1090 is not reachable by that form (Saha's half-ionisation is at z ~ 1370);
 (b) the three-level fate probability `C = (Lambda_2s + R_esc)/(Lambda_2s + R_esc + beta_2)` gives
     `z_rec = 1089.3` and `x_e(1200) = 0.326` against CAMB's 1090.03 and 0.323.
The criteria were frozen to (b) because it is the physically correct fate probability of a level-2
atom (downward channels over all loss channels; the same steady state the record's own
`sol61_push/.../atomic_checks.py` writes), and (b) is what K-REC validates to ~1 %.  Form (a)'s
numbers are reported here so the record can see what the alternative would have given.  The
choice is an equation choice, not a threshold move.

## D3 (the amplitude rescaling removed; declared in FROZEN_CRITERIA 2a).

QW4_BOLTZ multiplied every C_l by `amp = exp(-2 (tau_fit - tau_model))` with
`tau_model = tau(eta_rec)`.  With the corrected history `tau(eta_rec) = 1.054` while the fitted
`tau = 0.0697` — the first is the optical depth *to last scattering* (the CMB photosphere sits at
optical depth of order unity; this lane measures 1.185 at z = 1100), the second is the
*reionisation* optical depth.  They are different quantities, so QW4's factor compared two
different things and inflated the temperature amplitude by 1.29 in its own run (and would inflate
it by 7.2 with a correct history).  Removed; reionisation is a physical tanh at `z_re = 9.80`
fixed by the fitted tau, and the damping `e^{-tau}` in the line of sight is the whole treatment.
No threshold moved.

## D4 (L3's l_max; recorded before the L3 number).

L3's frozen fit range is l = 800..2000, which requires `l_max >= 2000`; the frozen C1 settings are
`l_max = 500` (production) and 700 (high), so L3 is structurally unmeasurable on them.  A
dedicated L3 run (N_k = 120, l_max = 2100, tau_tc = 2.0, dt = 0.2 — the production settings with
only `l_max` raised to what the frozen fit range needs) is added.  The estimator and its
thresholds are unchanged.

## D5 (K3's instrument).

FROZEN_CRITERIA section 7 freezes K3 as "the (0-i) momentum constraint residual against the (0-0)
evolution form".  The (0-i) combination printed in `qw4_boltz2_rhs.py`'s header,
`k^2 (Phi' + H Psi) = (3/2) H^2 sum Omega_i (1+w_i) theta_i / k^2`, is dimensionally inconsistent
(the left side is [1/Mpc^3], the right side [1/Mpc^2]).  K3 is therefore implemented as the
**(0-0) Poisson constraint** `k^2 Phi = -(3/2) H^2 sum_i Omega_i [delta_i + 3 H (1+w_i) theta_i/k^2]`
compared with the solver's evolved Phi, and it is **graded on the subhorizon columns
(k = 0.05, 0.1)**; for k = 1e-3 the constraint is a near-cancellation (`k^2 Phi` is tiny), so its
relative residual there is not a meaningful statistic (it is still printed).  Threshold unchanged
(1e-3).  Measured: 1.014e-02 subhorizon (FAIL), 1.185 superhorizon.

## D6 (L1(b) is miscalibrated as written: NO VERDICT on that row).

L1(b) compares the mean `D_l` over l = 2..10 with `A_s T_0^2`, the *pure Sachs-Wolfe* value
(derived from `int dlnk j_l^2 = 1/(2l(l+1))`, verified numerically to 1e-12 in this lane).  A full
line-of-sight spectrum also contains the early and late ISW and the Doppler terms, which add
coherently at low l.  Evidence, measured on CAMB 1.6.6 at the same parameters: CAMB's own mean
`D_l(2..10)` is **8.42x** the frozen line (using this lane's `T_0 = -0.2215`; 7.4x using QW4's
`T_0 = -0.239`), i.e. 917 muK^2 against the line's 109 muK^2.  Since the record's own reference code fails the line by a factor 8, the line
cannot be a test of a correct full code.  The row is graded **NO VERDICT**, and the informative
number — this code's low-l `D_l` against CAMB's — is reported via C-KA: **2.022x at l = 2 and
2.344x at l = 10** (this lane), i.e. the code's low-l power is genuinely about 2.0-2.3x too high
(the same statement QW4's 76.7x made, at a factor 32 smaller after the amplitude-fudge removal and
the corrected history).  That is a real defect and it is named as an open step, not hidden.

## D7 (L1(c) is ill-posed at the frozen k: NO VERDICT on that row).

L1(c) freezes k = 1e-3 and 3e-3 /Mpc with `eta_hc = 1/k`.  For those modes `eta_hc = 1000` and
333 Mpc, while `eta_rec = 280.2 Mpc`: **both modes are still superhorizon at recombination**, so
the frozen ratio compares the value *after* recombination with the value at recombination, not
horizon crossing with recombination.  The frozen numbers are reported as frozen
(|ratio-1| = 28.03 and 0.364 -> FAIL).  The physically meaningful version is the superhorizon
window `k eta = 0.3 -> 1.0` (both ends superhorizon) measured in `sw_cons.out`: the drift is
**1.036 (104 %) at k = 1e-3**, 0.516 at 3e-3 and 0.422 at 0.01 against the 2 % line — so the
conservation fails in the window where it is supposed to hold, and the drift is a real defect
(named as open step 2), not only a criterion artefact.  No threshold moved.

## D8 (M1 does not discriminate).

The sign mutation moves the numbers (flatness 1.099 -> 1.15; low-l level ratio 19.15 -> 12.24,
a 36 % change) but cannot turn a PASS into a FAIL because L1's level already fails without it.
Recorded: M1's prediction "L1 FAILS" is satisfied, but the twin has no discriminating power for
this criterion.  A twin that does bite is M3 on R1.

## D9 (M2 does not bite).

The l = 2 neutrino truncation (`N_l = 0` for l >= 3) diverges numerically: the mutated run returns
non-finite moments and no C_l (the same instability QW4_BOLTZ reported for the same mutation).
M2 is recorded **NOT EVALUATED**, and the stable-truncation requirement is named as an open step.
Per the brief, a twin that does not bite means the criterion was wrong for this implementation;
no threshold moved.

## D10 (M3's L2 half does not bite).

Under QW4's recombination the solver gives `z_rec = 1282.3` (R1 FAILS, as predicted) but
`l_A = 337.2` (11.7 % high, inside the frozen 15 % line) and `l_peak = 234` (inside [200, 260],
`l_peak/l_A = 0.694` inside [0.68, 0.78]): **L2 as frozen PASSES on the bad history**.  The 15 %
`l_A` tolerance was calibrated by QW4's D1 to *carry* the recombination residual, so it cannot
discriminate against it.  M3 therefore bites on R1 only.  Recorded; no threshold moved.

## D11 (the convergence study's instruments and two measured instabilities).

(i) The k-grid sweep converges at **order ~1**, not 2: the C1-type statistic is 91.83 between
N_k = 60 and 120 and 20.66 between 120 and 240, with per-multipole orders 1.09 (l = 2..100), 0.80
(100..350), 1.07 (350..700).  At this scheme reaching 0.1 needs `N_k ~ 5e4`; that is the named
open step behind C1.  (ii) The l_max sweep is **exactly zero** (differences 0.000e+00): the
projection truncates rather than approximates, so `l_max` is not a convergence channel — recorded
so the record does not read the zero as a success.  (iii) The explicit RK4 hierarchy is stable
only for `dt * tau'(z_switch) < ~2.8`, i.e. `dt < 2.8/tau_tc`; with the frozen `dt = 0.2` the
`tau_tc = 6` and `tau_tc = 10` runs **diverge** (`|Delta_l| ~ 1e52` and `1e263` at k = 0.05), so
QW4's "high accuracy" setting `tau_tc = 6, dt = 0.1` sits just inside the stability edge
(`dt*tau_tc = 0.6`).  The frozen-k study therefore uses `dt = 0.05` for `tau_tc = 2, 6, 10`, and
the dt sensitivity is reported separately at `tau_tc = 2` (3.97e-04).  (iv) The frozen l = 2..20
band for the frozen-k error is the far j_l tail at k = 0.05 (|Delta_l| ~ 1e-4, ratio
noise-dominated); the physical band is l = 560..820 (k*chi = 693) and both are printed.  The
numbers there: **3.657e+02 at tau_tc = 2 and 5.303e+01 at tau_tc = 6** against the tau_tc = 10
reference — the tight-coupling switch is the C1 bottleneck.

## D12 (citations of the predecessor's numbers).

QW4_BOLTZ's REPORT quotes C1 = 233 in prose while its committed JSON holds 228.142; QW5_VERIFY_NUM
already flagged this (finding F6/T0).  This lane cites 228.1 (the JSON value) and the pin
321eb6f521.  Its FROZEN_CRITERIA.md's current pin is a262e77fd9, not the 5ba9fee1a1 named in its
REPORT (a later path fix-up); both are cited in SOURCES.md.

## D13 (fidelity notes on the reproduced and derived numbers; no threshold).

(a) TWIN M3 reproduces QW4_BOLTZ's recombination to within its own numerical choices: `z_rec`
1282.3 vs its measured 1281.4 (0.07 %), `r_s` 129.41 vs 129.47, `l_A` 337.2 vs 337.0.  Its
`x_e(1100)` is 0.0122 vs QW4's printed 0.0136 (the difference is QW4's reionisation-step and
matter-temperature integration details); the twin's purpose is to substitute a *bad history*, and
it does so at the same `z_rec`.
(b) L3's analytic `l_D` is 700.6 in this lane against QW4's 1054.5.  The integral
`k_D^-2 = (16/15) int d eta/tau'(eta)` is dominated by the late-time low-`tau'` end: with the
corrected history (and physical reionisation) `tau'` is larger where it matters, so `k_D` is larger
and `l_D` smaller.  QW4's 1054.5 was computed with a `tau'` 5x too small through the recombination
era; the number is reported, not used to change the 30 % line.
(c) The fudge's effect is stated, not fitted: `z_rec` = 1089.16 / 1089.34 / 1089.36 and
`x_e(1100)` = 0.145249 / 0.145120 / 0.145107 for fudge 1.0 / 1.125 / 1.14 (`x_e(800)` moves 6 %).
(d) K2's and K3's instruments were corrected before the graded numbers and both corrections are
declared: K2's 4th-order stencil sign was flipped and its step halved twice (final h = 0.005,
0.0025 Mpc, values 7.92e-10 / 3.17e-09); K3 is graded on the subhorizon columns (D5).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
