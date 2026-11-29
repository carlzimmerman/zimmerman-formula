# GLR1 frozen criteria: how the held charge responds when a galaxy loses baryons after its charge stands (2026-11-21)

Frozen before any GLR1 script or number exists. Never edited after hashing (`FROZEN_SHA256.txt`); changes go in
`AMENDMENTS.md`, marked POST HOC if written after a number was seen. Scratch lane, untracked (commit freeze until Gaia DR4);
nothing committed or pushed; nothing downloaded; no existing file edited (DG1's code is COPIED into this folder and modified
here). Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 / alt
1.1312e-10 m/s^2, never pooled. Lane id GLR1 checked free (`ls -d */GLR1*`, `git log --all --grep=GLR1`, grep of the
11-2x closure folders): no collision. Adopts nothing. kappa = 1/2 FITTED; not theory closed.

**Disclosure of what was seen before freezing.** Read: DG1 FROZEN_CRITERIA.md, RESULT.md (first 150 lines; its class
numbers and gate table are therefore known), AMENDMENT_A1.md, the structure of dg1.py (history functions, gates,
edge_state) and the tail of dg1.out; ACT2 RESULT / FROZEN_CRITERIA / AMENDMENTS; EQUATIONS_IN_ORDER.md rows 2.1-4.8;
THEORY_ASSEMBLED rule 5 lines; JNC1 RESULT lines naming T2; MBS1 RESULT lines 1-40; RRG1 RESULT lines 1-60, its
FROZEN_CRITERIA sections 1-6, run_main.txt (the full s_k table and the A1 fit s_k ~ M_b^0.130-0.135); CPF1 RESULT lines
1-40; RTN1 RESULT lines 1-32 (retention barely moves the charge inside R_k: 11 times more charge gives 1.0-2.0 times more
inside R_k). **By hand, before freezing** (not blind; the checks below, not the sketch, set the words):
- In ACT2's held state (mu_in -> 0) Gauss on div P = N gives, in spherical symmetry, K P_r = G Q(<r)/r^2, so the clock's
  push is A = -grad h = a0 s/(1 - s), s = G Q(<r)/(r^2 a0), outward, and it depends only on the held charge enclosed.
- The Bernoulli definition h = -(phi_t + v^2/2 + Phi) with v = grad phi gives the Euler equation D_t v = -grad(h + Phi).
  So the held charge has a dynamical equation: each shell obeys r'' = a0 s/(1 - s) - G (M_b(<r) + Q(<r))/r^2. h is re-solved
  from N at every instant, but N itself moves only at finite speed.
- Static balance of a shell is the law (row 4.1). For point-mass baryons the shell holding Q sits at
  r_eq = r_M sqrt(X (1 + X)), X = Q/M_b. Remove baryons to f M_b and every shell moves out to
  r_eq' / r_eq = sqrt((X + f)/(f (1 + X))): 1 for X << 1, 1/sqrt(f) for X >> 1. The interior becomes the law for the kept
  baryons; the standing edge moves out.
- So I expect: slow loss gives PUFF exactly; fast loss gives oscillation about PUFF that the action cannot damp (ACT2: no sink).
  The hosted dwarfs' excess is then NOT explained by gas loss on the slow edge.

## 1. The question

Under form B (ACT2's held state: v3s action with mu_K(n), n the Morse-index crossing count, N = mu_K(n)^2 h/K + div P
conserved by Noether), what happens to the held charge when baryons leave AFTER the charge stands? DG1 graded two hand-set
edges (NR, AD) and says (FROZEN_CRITERIA.md:216) the response "is not solved in the action". GLR1 derives it from ACT2 and
grades the derived response with DG1's own gates.

## 2. Derivation route (`glr1_derive.py`, sympy where possible; zero residuals stated)

Newtonian order, spherical symmetry, gamma_L = 0, the held side (n >= k, mu_K = mu_in) with mu_in -> 0 for the derivation
(the dust share mu_in^2 h/K is 5e-5 to 2.3e-3 of N, ACT2 B2; its size is printed, not carried). Units G = a0 = 1 where
stated.
- **D1 (Euler).** From h = -(phi_t + |grad phi|^2/2 + Phi), v = grad phi: d_t v + (v.grad) v + grad(h + Phi) = 0. Sympy
  3D residual 0. With ACT2's continuity d_t N + div(N v) = 0 (ACT2 B1), the held charge is a fluid with a dynamical
  equation, not a constraint only.
- **D2 (the push).** EL_P: -grad h = W'(|P|) P/|P| with K P = a0 A/(a0 + A); Gauss div P = N (mu_in -> 0) in spherical
  symmetry: K P_r = G Q(<r)/r^2. So A = a0 s/(1 - s). Sympy: W'(p) inverts the constitutive law (residual 0).
- **D3 (shell equation and its energy).** r_i'' = A(s) - G (M_b(<r_i) + Q(<r_i))/r_i^2. Conservative: the force is
  -dE/dr_i of E = sum 1/2 dQ v^2 + baryon and self gravity + E_W, E_W = Int r^2 w(s) dr, w(s) = -s - ln(1 - s) (ACT2 E3's
  functional). Sympy: dw/ds = s/(1 - s) (residual 0).
- **D4 (static balance = the law, uniqueness).** A = g <=> g^2 = g_N (g + a0) (row 4.1); the root in s of
  s^2 + s y - y = 0 (y = G M_b(<r)/(r^2 a0)) is unique and positive (row 4.3, lawS_unique; T2). Point mass:
  r_eq = r_M sqrt(X (1 + X)) (residual 0; = ACT2 KA5's x_t).
- **D5 (stability and ordering).** dF/dr < 0 at r_eq (sympy sign, point mass; numeric for Plummer baryons on the grid of
  section 4) and Q_law(r) strictly increasing in r (so equilibria never cross).
- **D6 (direction and size).** dr_eq/dM_b < 0 at fixed Q; r_eq'/r_eq = sqrt((X + f)/(f (1 + X))) and its limits (sympy).
- **D7 (the ratchet).** D_t n = sum_j delta(t - t_j) >= 0, and mu_K(n) is constant for all n >= k, so d mu_K/dn = 0 on the
  held side: an element that re-crosses (inward or outward) keeps mu_in and stays held. Stated as a sympy piecewise check.
- **D8 (timescale).** Small-oscillation period T_osc = 2 pi / sqrt(-dF/dr) at r_eq, against the circular period
  2 pi r / v_c; printed on a y grid and for three illustrative dwarfs (numbers only, no gate).
- **D9 (slow limit).** A 1D Hamiltonian at rest in a stable equilibrium keeps its radial action J = 0 under a slow change
  (adiabatic invariance), so with D5's ordering the slow response is the static law for the kept baryons at every shell.
  Checked numerically in KA-S3.
- **D10 (fast limit).** Instantaneous loss: shells start at rest at the old r_eq, the force is outward everywhere, and the
  energy above the new minimum is conserved at fixed n (ACT2 E1). The action has no sink (ACT2 E3 / section 4), so the
  charge does not settle; the graded quantity is the time average (section 4).

## 3. Derived-response words (per footing; first that applies)

- **DERIVED: PUFF** iff D1-D7 hold with zero residuals, D5 holds on the whole grid, D6 gives r_eq' >= r_eq for every shell
  and f < 1, and the impulsive run (section 4) moves the charge-weighted median radius outward in >= 95 % of table cells
  with the time-averaged charge inside r_1/2 <= its pre-loss value in >= 95 % of cells. The slow edge reads PUFF (EXACT,
  inner profile = the law for the kept baryons); the fast edge reads PUFF IN THE MEAN, NOT SETTLED.
- **DERIVED: SHELL** iff the slow-limit equilibrium piles charge at a pinned R_s (a shell of > 1 % of Q within 5 % of R_s
  beyond the law's own profile).
- **DERIVED: STALL** iff the shells do not move (|r_eq'/r_eq - 1| < 1e-3 for the median shell at f = 0.1).
- **DERIVED: OTHER (<what>)** if the equations close but none of the above.
- **NOT DERIVABLE (<what is missing>)** if D1 or D3 fails (no dynamical equation, or a non-conservative push).
Also printed: the response timescale word (D8: T_osc / t_circ at r_1/2, median and range).

## 4. The two derived edges graded with DG1's gates (`glr1_grade.py`, a modified copy of dg1.py)

DG1's per-draw machinery, data, L (P1's copied code), classes, seeds and gates G1-G5, power plants and edge_state are copied
unchanged. Part A, Part C and Part D of DG1 are NOT re-run (they do not depend on the edge). DG1's KA1-KA5 are re-run.
- **Edge PF (slow loss, derived exact):** g_hist = gl(g_N,today), so P = log10[gl(c1 g_N*) / gl(g_N*)] (c1 = DG1's today
  baryons factor). Gas-free rows: P = 0 exactly.
- **Edge PI (impulsive loss, derived, phase-averaged):** units a (Plummer scale) = G = a0 = 1. Settled baryons c0 y PL(r),
  kept c1 y PL(r), f = c1/c0. 300 shells, log-spaced in r on [1e-3, 1e2]; a fixed inner sphere of radius 1e-3 holds the
  law charge inside it. Each shell's charge dQ_i is the law phantom of the settled baryons between its edges; it is placed
  at the exact equilibrium radius for its enclosed charge (Q_law^-1). Kick-drift-kick leapfrog, shells re-sorted every
  step (crossings allowed; one shared P, ACT2's equal-weight choice), exact discrete push A_i = r_i^2 [w(s_out) - w(s_in)]/dQ_i,
  reflection at r = 1e-3, s clipped at 0.999 (count reported). dt = 0.02 min_i (r_i/|F_i^grav|)^(1/2) at t = 0;
  T = 40 sqrt(R12/g(R12)) (R12 = 4/3); Qbar = time average of the charge inside R12 over [T/2, T].
  g_hist = (c1 y PL12 + Qbar)/R12^2; P = log10[g_hist / gl(g_N*)]. A table in (log10 c0 y in [-3, 5] step 0.5,
  log10 f in [-4, 0] step 0.25) of log10 Qbar, bilinear interpolation; points outside the table are clipped to its edge
  and counted. G5 on PI scans log10 L in [0, 4] (241 points, DG1 A1's smallest-root rule); beyond: infinite, flagged
  "beyond the table".
- **Gate rule added for a constant prediction (frozen now):** in G2, G3 and the power plants, a class whose P spread
  (max - min over its rows) is < 1e-6 dex is dropped; if no graded class remains, G2, G3m and G3r read NOT EVALUABLE
  (the edge predicts no per-system history signal). NOT EVALUABLE never counts as a fail (DG1's rule).
- Per edge: DG1's edge_state (CLOSES / FAILS / OPEN). **Lane DG1-label per footing (DG1's rule over the edges PF and PI):**
  HISTORY CLOSES THE HIGH ROWS iff one edge CLOSES with G2, G3m, G3r each having power; HISTORY DOES NOT CLOSE THEM iff both
  edges FAIL; NO VERDICT otherwise.
- **Consequence word (frozen):** "NR's CLASS-LEVEL SUCCESS IS LOST ON THE SLOW EDGE" iff PF's G1 is not PASS in at least
  one graded class; "KEPT" otherwise. The same word for PI. Printed beside DG1's NR G1 numbers (reproduced).
- L-sensitivity: G1 and G5 at P1's lower and upper L edges, reported (DG1's flag rule).

## 5. Known answers (a failure stops grading; every word then reads NO VERDICT)

- **KA-D (sympy):** D1, D2, D3, D4, D6 residuals 0; D4's point-mass r_eq equals sqrt(X (1 + X)); law at X(60) = 59.50
  (ACT2 KA5).
- **KA-S1 (static):** f = 1 in the shell code: max |r_i(t)/r_i(0) - 1| <= 1e-6 over T and Qbar equals the law phantom of
  the settled baryons at R12 to 1e-6 relative, at log10 c0 y = -2, 0, 2, 4.
- **KA-S2 (energy):** impulsive runs at f = 0.1, 0.01 and the same four c0 y: relative drift of E over T <= 1e-3 (E as in
  D3 with the Plummer potential -c1 y / sqrt(r^2 + 1) and the tail of E_W beyond the last shell integrated).
- **KA-S3 (slow limit = PF):** the baryons ramped linearly from c0 to c1 over 50 T_osc(R12) then held for 20: the charge
  inside R12 at the end equals the law phantom of the kept baryons to 2 %, at f = 0.1, log10 c0 y = -1, 1, 3.
- **KA-T (table):** five direct runs at off-grid points agree with the interpolated log10 Qbar to 0.01 dex.
- **KA-DG1:** DG1's KA1-KA5 pass in the copy, and the copy's NR edge reproduces dg1.json's per-system P_NR (median over
  draws) to 1e-9 on both footings.

## 6. MUTATE twins (each must bite; else the derived word reads NO VERDICT)

- **M1, ratchet flipped (`glr1_derive.py MUTATE`, `glr1_shells.py --mutate`):** an element moving outward un-crosses
  (n -> k - 1, mu_K -> mu_out), so its charge returns to the dust part (f_P = k^2/(k^2 + mu_out^2) ~ 1e-10) and it loses
  the push. Implemented: once a shell's radial velocity is > 0 it carries no held charge (drops out of s for everyone) and
  feels gravity only. Bites iff the derived word is no longer PUFF (the impulsive test of section 3 fails), or the static
  derivation (D4 with A = 0 for the un-held charge) has no held equilibrium.
- **M2, M_in instead of M_kept (`glr1_grade.py --mutate`):** the equilibrium is solved with the settled baryons. Then
  PF's P equals NR's. Bites iff PF's G1 class medians change by > 0.01 dex in every graded class and the derived word
  becomes STALL (median shell displacement 0).

## 7. Part B (small, analytic; `glr1_partB.py`)

Claim under test (outside, unverified): patch-keyed N with mass-dependent retention f_kept(M_b) fixes RRG1's s_k ~ M_b^b,
b = 0.130-0.135 (RRG1 A1). Patch-keyed: the charge is 5.41 per patch baryon, so X_s = 5.41 / f_kept (RRG1 holds
f_kept = F_b = 0.0909 at every mass, X_s = 59.5). A record retention law is searched by grep (retention / F_b / f_ret);
if none gives f_kept(M_b), the OUTSIDE ASSUMPTION f_kept ~ M_b^alpha, alpha in {0.25, 0.325, 0.40}, is used and labelled.
s_k scales as C_R(<R_k) / demand; d ln s_k / d ln M_b changes by -alpha e, e = d ln C_R(<R_k) / d ln X_s, bracketed by:
(e1) RTN1's law-off infall, e = ln(1.0 to 2.0)/ln 11; (e2) RRG1's NFW layout at fixed R_k and fixed concentration with
x_ta scaled by ((1 + X_s')/(1 + X_s))^(1/3) (computed from SRH1's halo(), executed read-only as RRG1 does); (e3) e = 1
(shape fixed, upper bound). Per (alpha, e): b' = b - alpha e. Words: **SIGN** RIGHT iff b' < b (raises low-mass s_k);
**SIZE**: FLATTENS iff |b'| <= 0.03; HELPS iff |b'| < |b|; HURTS iff |b'| >= |b|. **DEGENERACY**: stated as
DEGENERATE WITH F_b iff the fix enters only through X_s = 5.41/f_kept (structural; then it is RRG1's assumed F_b made
mass-dependent, and GAS1 / B.R16's exclusion of F_b = 0.0909 bears on it).

## 8. Hand estimate (frozen; to be marked HIT / MISS)

- Derived word DERIVED: PUFF on both footings, 85 %; OTHER 10 %; NOT DERIVABLE 5 %. T_osc about 1-3 circular periods.
- PF: G1 FAIL HIGH in all three graded classes (medians near DG1's "before": +0.58 / +0.37 / +0.28 canonical), 95 %.
  G2 / G3 NOT EVALUABLE (graded classes gas-free), 80 %. G4a PASS 60 %. G5 FAIL (L cannot move P), 95 %. PF FAILS, 95 %.
- PI: P about 30-60 % of NR's in dex. G1 UFD FAIL HIGH 55 %; classical PASS 60 %. G2 FAIL or NO POWER 80 %. PI FAILS 75 %.
- Lane DG1-label HISTORY DOES NOT CLOSE THEM 85 %, NO VERDICT 13 %, CLOSES 2 %. Consequence word on PF: LOST, 95 %.
- M1 bites 90 %; M2 bites 95 %.
- Part B: SIGN RIGHT (every alpha, e > 0); with e1 HELPS but does not flatten; with e3 HURTS at alpha >= 0.27 (overshoot);
  DEGENERATE WITH F_b. 70 %.

## 9. Limits stated now

Newtonian, spherical, mu_in -> 0 (dust share dropped), isotropic shells (no angular momentum of the held fluid: the clock
flow is potential, v = grad phi, so a shell has none). Stars held at today's observed Plummer scale (DG1). The lost gas
follows the stars (DG1). The multi-stream sharing of one P is ACT2's equal-weight choice. The fast edge is a phase average
of an undamped system, not a settled state. Real loss times sit between the edges; no loss history is fitted. The standing
premise (charge stood before the loss) is carried from DG1, not derived (COL1, FB1 2.2).

Compute: CPU only, nice 19, `python3 -I -B`, one thread, < 2 GB, minutes (a GPU job, CLA1, is running).
Outputs: glr1_derive.py/.out/.json (+ _MUTATE), glr1_shells.py/.out/.json/.npz (+ _MUTATE), glr1_grade.py/.out/.json
(+ _MUTATE), glr1_partB.py/.out/.json, RESULT.md.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
