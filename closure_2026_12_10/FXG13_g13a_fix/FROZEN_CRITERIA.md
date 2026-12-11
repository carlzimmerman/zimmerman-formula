# FXG13 frozen criteria: a route to fix G13a (cluster outer shear) that keeps the 10 passing gates

2026-12-10. Carl's decision (2026-12-10): fix the gates; work all lanes; frozen data tests decide; the answer is what
is certified in Lean from first principles; nothing is fixed and the law may vary, but every change must keep the 10
passing gates. **Committed alone, before any FXG13 script, run or number.** Information only: adopts nothing, changes
no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled.
Cold dark energy is a gravitating field component. No network. Peak RSS under 4 GB; one thread.

## 0. Record read before freezing (no FXG13 number exists yet)

- GTL1 `LEDGER.md` rows G13a: the gate is ZN4's line, "a key passes when |Z| <= 2 in both h cells" at an f*;
  STILL FAILS iff |Z| > 2 in all four cells (f* 0.034 / 0.0615 x h 0.672 / 0.686). The ledger's number is OTA1's
  counted-once rule, G-OUT-M3 3.64 / 3.31 / 3.39 / 3.08, with ZN4's base +4.41 beside it.
- OTA1 `RESULT.md`: in ZN1's "fs" mode the KiDS prediction does not take the footing; canonical and alt agree to 0.004.
  The pair "+4.41 / +4.07" is the h 0.672 / h 0.686 pair of cells, the same on both footings. TW2 (doubled share)
  reads G-OUT-M3 +1.96 / +1.64.
- ZN4 `zn4_results.json` cells (f* 0.034 and 0.0615, gas +0.005): all 15 keys printed (meas, pred, s, Z).
- VG13 `RESULT.md`: at A = 0 the at_bins floor moves S1 band sums by <= 2.3e-4; the exact-shell +2.005 / +1.950 is the
  (e2) counterfactual at A = 0.390 / 0.350 (infeasible, A_max 0.175), not a reading of the record.
- CCB1 = PA22 `RESULT.md` and `pa22.py`: shell basis cache `cache/basis_h0672.npz`, `basis_h0686.npz` (r^-2 shells
  on LAM, 1e-3 .. 60 r_ta, per cluster, miscentred, own projection); eps = 1 infall reads +3.350 / +3.166; faster
  accretion (eps < 1) is worse (+4.73 .. +8.25); a condensed core at 0.1 r_ta restores the inner keys and leaves Z_out
  unmoved; 9.6 % of 500 random full-budget profiles close G-OUT-M3; G11a W1 chi2 199.1 -> 285.0.
- FORM6: clusters are faster than v*(z) (668.5 / 807.9 km/s), so rule 6 keeps the reference layout at every radius
  and the law does not act in them; rule 5 (counted once) fixes the share at 5.41 M_b.
- By hand before freezing (seen, disclosed): on the ZN4 f* 0.034 h 0.672 cells, multiplying every key's pred by
  1.273 puts all 15 keys inside |Z| <= 2 (M3 at the line; G-MID-T3 moves in). This shaped arm (c2).

## 1. Arm (a): the estimator question

(a1) Which reading is the frozen gate: state it from GTL1 / OTA1 / ZN4 text (quoted file:line), cells and line.
(a2) Recompute, from VG13's stored responses (`vg13.json`, sha256 printed), Z(A) = Z0 - A pred rel / s on the
own_exact and own_mis routes: Z(0) must equal ZN4's +4.408134 / +4.073681 to 1e-6, and Z(A_dec) must equal
+2.0047 / +1.9499 (own_exact) to 1e-4. This shows the at_bins-vs-exact gap is a gap between two **configurations**
(A = 0 vs A = 0.39 / 0.35), not two estimators of one configuration.
(a3) The floor's reach on the A = 0 word: READ VG13 (S1 band sums <= 2.3e-4); bound |dZ| <= 2.3e-4 x pred / s.
(a4) Required lift per cell: L_req = (meas - 2 s) / pred for G-OUT-M3, in all four ZN4 cells and the four OTA1 cells.
(a5) Lean (Mathlib, reals): for a uniform shell r1 < r2, density constant, the cylinder mass
cum(R) = C/3 [r2^3 - (r2^2 - R^2)^(3/2) - r1^3 + (r1^2 - R^2)_+^(3/2)]; prove (i) the r1 < R <= r2 branch equals
C/3 [r2^3 - (r2^2 - R^2)^(3/2) - r1^3], (ii) at R = r2 it equals the shell mass C/3 (r2^3 - r1^3), (iii) the two
branches agree at R = r1, (iv) the G13A_CONV branch (without -r1^3) exceeds the shell mass at R = r2 by C/3 r1^3 > 0
whenever r1 > 0 and C > 0. Plus the linear Z algebra: Z(A) = Z0 - A k with k > 0 is strictly decreasing, so
Z(0) = Z0 for every route.
- Word: **NO GRADER ARTEFACT** iff (a2) and (a3) hold (the record's A = 0 word is the same on every route to 0.01);
  else **GRADER ARTEFACT (size)**.

## 2. Arm (b): the outer deficit as the cold component's layout (non-static / unrelaxed infall)

Grading frame (as CCB1, deciding): CCB1's basis BL (read from its cache, sha256 and LAM equality checked), per
cluster delta = 5.41 M_b (BL . dm) - 5.41 S1, band rel = sum W delta / sum W S1 on the key's set and band, applied to
the ZN4 cell: Z = (meas - pred (1 + rel)) / s. Exact keys G-OUT-M3/M2/M1/Mall, G-IN-Mall; the other ten are PROXY
(Mall band response on the cell), as CCB1. Deciding cells: f* 0.034, both h; f* 0.0615 reported. Units: mass in
X M_b; m(1) = 1 inside r_ta (counted once, rule 5, mass conservation); beyond r_ta the eps = 1 single-stream branch
(PA14 cache) minus the mean, as CCB1, fixed.

(b0) **Derived physics (READ, not re-run):** rule 3 makes the falling cold component pressureless dust. Outside the
first caustic its infall is single-stream (the eps self-similar solution is an exact solution of the pressureless
equations); inside, dust shell-crosses and the self-similar profile is CCB1's (r^-9/4). "Not yet relaxed" in this
family means a higher accretion rate, eps < 1: CCB1's family reads +4.73 .. +8.25 (worse). Stated, not regraded.
(b1) **Unrelaxed power-law family (not derived; look-elsewhere):** m(lambda) = eps = 1 profile for lambda >= l1 =
0.3636 (first caustic: the mass inside it is fixed by the single-stream flow outside); for l_c < lambda < l1 density
~ lambda^-s with m(l1) kept; uniform core inside l_c = 0.1 (CCB1's FITTED core) with m(l_c) continuous.
s in {0, 0.5, 1.0, 1.5, 2.0, 2.25, 2.5, 3.0}. Grade all keys, both f*.
(b2) **Every layout (linear programme):** variables dm on LAM nodes with lambda <= 1; constraints: non-negative
density (dm + mean shell >= 0), m(1) = 1, beyond r_ta fixed. Objective: maximise t with |Z_key| <= 2 - t for all 15
keys in both h cells at f* 0.034. Two variants: P (any non-negative density) and M (density non-increasing outward).
FEASIBLE iff t* >= 0. Report t*, the optimal profile (m at 0.05, 0.1, 0.2, 0.3, 0.5, 1), and whether its density is
monotone. scipy `linprog` (HiGHS); K-LP: the optimum's Z recomputed directly must equal the LP's to 1e-6.
(b3) **G11a** on G11R1's harness (W1 CENTRAL KRR1; W0 reported), galaxy layout E7 as CCB1 (law inside x_set, the
profile's shape beyond), for: the best b1 member, the LP optima P and M (if feasible). Row passes per G11R1's rule.
Not breaking G11a further = chi2 <= record (199.11 / 195.83).
- Words (per footing): **CLOSES G13a, KEEPS G11a** (all 15 keys inside at f* 0.034 both h, chi2 <= record, density
  monotone, derived); **CLOSES G13a ONLY BY A LAYOUT NOT DERIVED** (LP feasible but no derived or b1 member closes);
  **NO LAYOUT CLOSES** (LP P infeasible: a theorem about every counted-once layout in this frame); with G11a stated.
  A closing b1 member or LP profile is a FIT (count the chosen numbers).

## 3. Arm (c): a law variation that lifts the 1-3 Mpc shear

(c1) **y-keyed variation of nu (any nu(y)).** Clusters are faster than v*: the law does not act in them (rule 6). A
y-only variation reaches them only if the law is extended to hot systems. Compute per M3 cluster the baryon y =
G M_b,S1(< r) / (r^2 a0) at r = RC bins 6-7 (outer) and 0-2 (inner), per footing; nu_need = 6.41 L_req (outer) and
6.41 (inner, the S1 template's effective factor); compare with nu_formB(y) and with SPARC's measured g_obs / g_bar
at the same y (record file `campaign_fresh_gravity_astra/run_002/sparc_accelerations.csv`, columns B = g_bar,
obs = g_obs, m/s^2; bins [y/2, 2y] around the M3 median y). Required shift D = log10(nu_need / nu_formB(y_med)).
Allowed: |SPARC median log10(g_obs/g_bar) - log10 nu_formB| + 0.066 (G10a's line). **NO-GO (y-keyed)** iff D >
allowed on both footings, in either band; Lean the inequality on the stored rationals.
(c2) **Hot-branch amplitude lift keyed on v* (the existing rule-6 speed): pred -> L pred for every key in hot
systems.** L-window: the set of L with |Z| <= 2 for all 15 keys in both h cells, at each f*. Report [L_lo, L_hi] per
f*, and in OTA1's cells for G-OUT-M3 / Mall / M2 (printed in OTA1). Carriers, stated not derived: (i) more cold per
baryon in hot systems (X_hot = 5.41 L... breaks rule 5's counted-once and CCB1's mass conservation; moves X-COP's
model mass by log10 L, ARGUED); (ii) a lensing-only slip in hot systems, (Phi + Psi) / 2Phi = L (dynamics, X-COP,
SPARC, wide binaries, Solar System untouched by construction; PNX1 derives gamma = 1 from action (A) where screened,
so the slip is a postulate, not action (A)); (iii) the gas scale (+0.1 dex, the data side: RAW13 / RAW13b NOT
EVALUABLE). Side gates: G10a, G1/G3, G2, G9, G10c, G11a (groups slower than v*: untouched by the key, ARGUED, count
from G11R1's host velocities if available), G14 primary CMB unchanged; CMB lensing NOT GRADED (named as the deciding
test of (ii)).
- Words: **(c1) NO-GO / NOT NO-GO**; **(c2) CLOSES ALL 15 KEYS WITH ONE FITTED L (carrier X)**, or **NO WINDOW**.

## 4. Controls

- K0: ZN4 Z at no change +4.408134 / +4.073681 (and f* 0.0615 +4.13 / +3.809); CCB1's primary profile through my
  copy of the grader reproduces +3.350 / +3.166 to 0.002; VG13's own_mis (e2) +2.009 / +1.962 to 0.002 via (a2).
- K1: the b1 member with s chosen so that it equals CCB1's core-0.1 profile is not available exactly; instead the
  LP's feasible point re-graded directly (K-LP) and the b1 s = 2.25 member compared with CCB1's 0.1-core row for
  G-OUT-M3 (same outer mass layout beyond 0.1 only if equal; report the difference, no pass line).
- MUTATE: (M1) flip delta's sign: Z_out must rise above ZN4's; (M2) set L = 1: every key returns ZN4's Z;
  (M3) LP with the M3 line tightened to |Z| <= 0.5: must change feasibility or t*; (M4) a Lean twin with one
  inequality reversed must fail to build.
- Lean: standard axioms only, zero sorry; `#print axioms` for each theorem; mutant exit != 0.

## 5. By-hand guess (before any FXG13 number)

- (a) NO GRADER ARTEFACT; L_req 1.27 / 1.25 (ZN4), 1.17 / 1.14 (OTA1).
- (b1) shallower than 9/4 lowers Z_out less than eps = 1 does (worse, ~ +3.6 .. +4.4); steeper with a 0.1 core
  helps the outer band but not to 2. (b2) P feasible (CCB1's null had 9.6 % closing on M3), but with all 15 keys and
  both h cells the margin is thin; M (monotone) perhaps infeasible. G11a worse for any layout moving mass inward.
- (c1) NO-GO: cluster outer y ~ 0.02-0.06 sits inside SPARC's range; nu_need ~ 8 vs nu ~ 4-7.
- (c2) window ~ [1.25, 1.6] at f* 0.034; carrier (i) breaks rule 5; carrier (ii) is a postulate; G13a then passes
  with one fitted number. No gate word changes here.

## 6. Files

`FROZEN_CRITERIA.md` (alone first) -> `fxg13.py` -> `fxg13.json` / `fxg13.out`; `DEPARTURES.md`; `RESULT.md`;
`FXG13.lean`, `FXG13_MUTATE.lean`, `*_lean.out`. No raw data, no home paths, no names.
