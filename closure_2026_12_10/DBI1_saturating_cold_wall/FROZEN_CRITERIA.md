# DBI1 frozen criteria: does a DBI-saturating cold kinetic term evade the one-stiffness closures OSP1 / OSP2?

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay
FITTED. The cold component is cold dark energy, a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## The candidate (untrusted handoff, read as data)
deepseek_push/ANSWER_2026_12_11.md section B2: K_DBI(q) = (2 mu^2/lambda_D)(1 - sqrt(1 - lambda_D q^2)), with the stated
bell-shaped c_s^2(u) = q_max c^2 u/(1+u^2)^(3/2), u = n/rho_*. Claim: non-monotonic, so it evades OSP2; static infall
stops near rho_* ~ 2 rho_c0 while the Lyman-alpha forest (~125 rho_c0) sits on the collapsing, dust-like branch;
spirals stay on the low-u branch.

## Disclosure (written before any script, Lean file or numerical run)
Read before freezing: OSP1 RESULT.md and osp1.py (lines 28-105); OSP2 RESULT.md; KR1 RESULT.md (head); CODEX
closure_2026_12_02/CODEX_rule6_dynamics/mixed_clock/RESULT.md and results.json (the D0 lapse budget and the EW2 host
potential drops, both footings); RETRACTIONS.md 2026-08-19 entry (the DBI c_s^2 turnover). The record already holds:
the DBI family (KR1, FAIL: galaxies capture the dust), its non-monotone c_s^2 (RETRACTIONS 08-19, sf08), its finite
pole Q <= 1 + lambda_D^(-1/2) and the D0 lapse budget 597 (km/s)^2 against host drops 2.0e4-1.4e5 (CODEX mixed_clock).
Before freezing I derived by hand the bound in T1 below and evaluated it once at R = 27 (about 6.2e4 (km/s)^2), and I
saw the CODEX EW2 host drops listed above. No script was run.

## Step 1 classification (frozen reading)
- OSP2's density overlap is a statement about keys on rho_b or (rho_b, n); its n-column used FLH1's quadratic
  hydrostatic profile. A pure cold-density key whose wells stay below the forest density is therefore not decided by
  OSP2 as written.
- OSP1's class is "cold term any function of Q alone on one held clock". The DBI c_s^2 is a function of the cold density
  n alone, so DBI is a member of OSP1's class. OSP1's word is CLOSED conditional on H and F, with one STATIC LOOPHOLE
  NAMED (T3: stiff below n_2, dust-like above). The B2 shape (stiff near rho_* below the forest density, soft above) is
  that loophole. The lane's question is therefore: does the DBI shape close OSP1's T3 loophole by itself, without H, L
  or F, for every (q_max, rho_*)?

## Physics (frozen)
- Record DBI on the held static clock (CODEX mixed_clock, KR1): Z = n/(2 mu^2), w = sqrt(lambda_D) Z,
  eps = lambda_D^(-1/2) (= q_max), s(w) = w/sqrt(1+w^2). Shift charge Q = 1 + eps s(w).
  c_ad^2/c^2 = eps w / [(1+w^2)^(3/2) (1 + eps s(w))]. Held clock: c^2 ln(Q_in/Q_out) = D (lapse drop), equivalently
  h(n) = Int c_ad^2 d ln n = c^2 ln(Q(n)/Q(n_e)). B2's form is the eps -> 0 limit (u = w, q_max = eps); a sympy check
  confirms both statements (h' = c_ad^2 / n from K, and the limit).
- Forest cap (RECORD, FLH1 FROZEN_CRITERIA.md:52): c_s(n_F) <= c_F = 13 km/s at n_F = n_2, the mean cold density at
  z = 2 (KD1 omega_d per footing, as OSP1).
- Edge: the well's cold density at its outer edge is n_e = n_F/R. ASSUMPTION E (primary): n_e = today's mean, R = 27
  (the most favourable choice for hosts at z >= 0; CODEX's Q_out = Qbar(a = 1) convention). Beside: R = 27/(1.1)^3 =
  20.3 (KiDS low edge z = 0.1). The edge density needed to rescue each well, R_need = sqrt(1 + 2 D/c_F^2), is printed.
- Well rows (RECORD): KiDS host wells need mu <= 1.00 / 0.765 per Mpc, SPARC wells mu <= 7.08 / 5.62 per Mpc (MK1, as
  OSP2 T1), read as OSP2 does: at every cold density the well holds inside its graded radii. At n_F a member under the
  forest cap has mu(n_F) = sqrt(4 pi G n_F)/c_s(n_F) >= 17.0 per Mpc, which breaks both rows.
- Well depths D (RECORD, read only): (a) KiDS: the EW2 isolated host potential drops between the innermost and outermost
  sampled radii, CODEX results.json, four Brouwer mass bins, per footing (a lower bound on the depth from the edge);
  (b) SPARC / rule 6: OSP1's flat-curve galaxy, D_max = v^2 [ln(R3/1 kpc) + 1/2], v = 30, 50, 80, 120, 190, 300 km/s.

## T1 (Lean, algebra): the DBI depth bound
For every eps > 0, c^2 > 0, w_e > 0, R > 1, w_F = R w_e: if c_ad^2(w_F) <= c_F^2 then
c^2 ln(Q(w_F)/Q(w_e)) < c_F^2 (R^2 - 1)/2. Proved in Lean 4 + Mathlib (standard axioms only, zero sorry, no
native_decide). A MUTATE twin claiming the bound c_F^2 (R^2 - 1)/4 must fail to compile. B2's form (eps -> 0) is
covered as the limit (and also proved directly as a second theorem). Consequence (argued in words from the intermediate
value theorem, h continuous increasing): a well deeper than the bound holds the cold density n_F somewhere between its
edge and its centre (or has no static solution at all), where the well row fails.

## T2 (numeric, the wells)
Per footing, per well: D, the bound B(R) at R = 27 and 20.3, word HOLDS (D < B) or CROSSES (D >= B), and R_need.
Beside: B2's own pair rho_* = 2 rho_c0 (u_F = 13.5, u_e = 0.5), exact bound value. Grid check of T1: 10^5 random
(eps in 1e-8..1e2 log, w_F in 1e-3..1e4 log, R in 1.01..1e3 log), max of depth/bound must be < 1.

## Controls and MUTATE
K0: OSP1's n_2 reproduced (6.1335e-26 / 6.1329e-26 kg/m^3) and mu_F = 17.02 per Mpc at c_F. K1 (planted): a well of
depth 0.5 B(27) reads HOLDS. MUTATE (numeric): c_F x 100 -> every well must read HOLDS (the word must flip), exit 1.
SI check: one bound value and one mu(n_F) recomputed by a separate script with no shared code.

## Words (frozen)
- Step 1: **COVERED BY OSP1/OSP2** if T1 compiles and at least one graded well (KiDS or SPARC, either footing) reads
  CROSSES at R = 27; **EVADES** if T1 fails or every graded well HOLDS at R = 27.
- If COVERED: step 2 (BBN, CMB, forest, G11a, G13a, collapse test) is NOT RUN; every gate word is NOT EVALUABLE (lane
  stopped at step 1) and the overall word is **EXCLUDED (row: the named KiDS / SPARC well rows against the forest cap)**,
  conditional on E and on OSP2's well reading. No fit of (q_max, rho_*) is needed: T1 holds for every pair.
- If EVADES: a FROZEN_CRITERIA_A1.md for step 2 is committed alone before any step-2 script.
- Changes no gate word.
