# PMX1 frozen criteria: does the law need the charge at rest? A phase-mixed held halo (2026-11-22)

Written after INVENTORY.md and BEFORE any physics script or number of this lane. Never edited after hashing; changes go
to AMENDMENTS.md (POST HOC if after numbers). Cold dark energy is a gravitating field component, never a particle.
Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. kappa = 1/2 FITTED; not theory closed.
Adopts nothing. Nothing committed. The STP1-type switch is an explicit gate whose energy is unpaid (MDF1, a parallel
lane, tests a payment; not touched here).

## 0. Units, cells, constants

- Units G = a0 = M_b = 1 per (footing, log M_b): r_M = sqrt(G M_b/a0), v_f = (G M_b a0)^(1/4), t_u = r_M / v_f.
  G = 6.6743e-11, M_sun = 1.98841e30 kg, 1 Gyr = 3.15576e16 s. "2 Gyr" in code units = 2 Gyr / t_u.
- Cells: footing x log M_b in {9.4, 10.45} x k in {2, 3}: x_ta, x_k, X_s from RRG1 rows "footing|z0.0|k|logMb"
  (closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json). Dwarf end = the 9.4 cells.
- Baryons: Plummer, scale b = 0.3 r_M (STP1). Law: y = M_b(<r)/r^2, s_law = (-y + sqrt(y^2 + 4y))/2,
  g_law = y + s_law, Q_law(r) = r^2 s_law(y(r)).
- Layout grid G60 per (cell, k): 60 log-spaced radii from r_lo to x_k, where Q_law(r_lo) = 1.0. Regimes on G60:
  transition y >= 0.1; deep y < 0.1. Observed RAR scatter line: 0.054 dex.
- f_osc (STP1's definition, primary): f_osc(t) = Sum_{held, r_i < x_k} dq_i v_i^2 / Sum_{held, r_i < x_k} dq_i g_i r_i,
  g_i = gravitational pull at shell i (baryons + all charge below + central charge). An arm's f_osc = its mean over
  the window W2. Secondary (H arms): f_E = (E(t=0) - E_law) / E_W,law (oscillation energy over the law's E_W).

## 1. Part A (Q1): the tolerance, analytic (pmx1_derive.py, sympy; residuals stated)

- A1 net held force: A(s) - g = s^2/(1 - s) - y (units a0 = 1).
- A2 coarse-grained Jeans for radial held shells: a stationary 1D Vlasov f(E), E = v^2/2 + U(r), U' = g - A(s_bar),
  gives dPi/dr = lambda (A(s_bar) - g), with lambda = dQ_bar/dr, Pi = Int f v^2 dv (mean field: incoherent shells).
- A3 balance with dispersion support delta = -(1/lambda) dPi/dr: s_bar^2/(1 - s_bar) = y - delta. A root in [0, 1)
  exists iff delta <= y; it is unique and strictly decreasing in delta.
- A4 deep limit: Delta log10 g -> (1/2) log10(1 - delta/y) as y -> 0 at fixed delta/y; the 0.054 dex line is
  delta/y <= 1 - 10^(-0.108).
- A5 point-mass small amplitude: amplitude a of a held shell at X with f = <v^2>/v_c^2: (a/r_eq)^2 as a function of
  f and X (sympy closed form), and T_osc/t_circ = sqrt(X/2) re-derived.
- A6 MUTATE (analytic): push off (A = 0): A - g = -(y + s) < 0 for all s >= 0, no balance.
- Lean (PMX1.lean, compiled from fable_independent_2026/lean_2026 with `lake env lean FILE`): L1 balance root
  monotone (c1 < c2 -> s1 < s2 for s^2 = (1 - s) c, s in [0, 1)); L2 no held balance when delta > y; L3 the net-force
  identity. Twin PMX1_MUTATE.lean (L1 with the order reversed) must FAIL.

## 2. Part A numbers (pmx1_tolerance.py): f_osc,max per cell

- Two dispersion families on the law layout, first order (delta evaluated on the law layout, fine grid of 2000 log
  points on [0.05, 1.5 x_k], central differences in ln r):
  - F1 local fraction: Pi = f lambda_law g_law r (sigma^2 = f v_c^2(r)).
  - F2 isothermal: Pi = f lambda_law v_c,law^2(x_k).
- Delta(r) = log10[(y + s_delta)/(y + s_law)], s_delta the A3 root; where delta > y the point is UNHELD (|Delta| = inf).
- Measured-equivalent f of a family: f_eq = Int_{0.05}^{x_k} Pi dr / Int_{0.05}^{x_k} lambda_law g_law r dr (= f for F1).
- f_max(family) = largest f_eq with median |Delta| over G60 <= 0.054 (bisection in log f on [1e-6, 3]). Deep-only and
  transition-only medians reported.
- **Graded f_osc,max(cell, k) = max(f_max,F1, f_max,F2)** (the lenient one, so that "too tight" is conservative).
- A7 mixing clock (reported, used in the hand estimate): small-amplitude omega(X) of a held shell on the Plummer law
  (fixed charge below; stiffness from the continuum shell equation), t_mix(r) = 2 pi / (|d omega / d ln r_eq| x 0.2);
  M_mix = fraction of the law charge inside x_k with t_mix <= t0 (code t0 of the cell).
- Self-consistent check (reported if it converges within 300 damped iterations): Q_bar re-solved with delta from the
  current Q_bar at f = f_max.

## 3. Part B (Q2, Q3): held shell dynamics (pmx1_shells.py, a modified copy of STP1's stp1_shells_A3.py)

Changes from STP1 (fixed here, before any run):
- N_sh = 1000 shells, charge edges uniform in sqrt(Q) on [0.05, 1.25 X_s]; central fixed charge Qc = 0.05.
- KA-C cure attempt: STP1's dust stage gains energy at the RC = 0.05 reflection (mirroring r -> 2 RC - r always raises
  the potential) and its step ignores the enclosed shell charge. Here: signed coordinate x, r = |x|, gravity softened
  with eps = 0.05 (pair potential -dq_i dq_j / sqrt(max(r_i, r_j)^2 + eps^2), self -dq^2/(2 sqrt(r^2 + eps^2)),
  centre -Qc/sqrt(r^2 + eps^2), Plummer exact), so shells pass the centre smoothly. A centre passage = a sign change of
  x. An apocentre = d|x|/dt changes from > 0 to <= 0 after >= 1 passage. The held push is unsoftened, from the held
  charge below (STP1's exact derivative of E_W), clipped at s = 0.999999.
- Step: dt = ETA min_i min( sqrt(r_i^2 + eps^2)/|v_i|, sqrt(sqrt(r_i^2 + eps^2)/a_i) ), a_i = max(|gravity_i|,
  |push_i|), ETA = 0.01, 1e-7 <= dt <= 0.5. Step cap 2.0e7 per run (a run reaching it is NOT EVALUABLE). No wall-clock
  rule anywhere.
- Energy E = KE + PE + E_W(held) - (switch work), drift checked every 2000 steps.
- Recording: Q(<r, t) (all charge, incl. Qc) on 400 log radii in [0.05, 100], D_k(t) for both k, f_osc(t), and the
  held Pi profile, every (2 Gyr)/100 inside windows W0 = [t_start, t_start + 2 Gyr] (H arms only), W1 = [t_end - 4 Gyr,
  t_end - 2 Gyr], W2 = [t_end - 2 Gyr, t_end].

Arms (both footings, log M_b 9.4 and 10.45):
- **dust**: no switch, ts -> t0 (STP1 set-up). KA-D.
- **CA** (graded, STP1's rule): a dust shell switches to held at its first apocentre after its k-th centre passage.
- **CP**: switches at the instant of its k-th centre passage, wherever it then is (the count reaches k there).
- **H-coh(A)**: all shells held from t = 0 (Qc counted as held), on the exact discrete law equilibrium (bisection as
  STP1's KA-S), each moved to r_eq e^A at rest; A in {0.03, 0.1, 0.3}; t_end = the cell's t0. k = 2 and 3 are two
  readouts of one run.
- **H-inc(A)**: as H-coh but r_eq e^(A u_i), u_i uniform in [-1, 1] from numpy default_rng(20261122); A in {0.3, 1.0}.
- **KA-S**: H with A = 0, to t_end: max |r/r0 - 1| <= 1e-3.
- **KA-E**: every H run |drift| <= 1e-2 of (|KE| + |PE| + E_W); switch arms the same with switch work accounted.
- **KA-D** (dust): drift <= 1e-2 and R1 / x_ta <= 0.5, R_j = 90th percentile of r over shells with exactly j centre
  passages at t0 (>= 10 shells). R2/R1 and R3/R1 reported against Bertschinger's 0.682 / 0.535 (not gated: baryons are
  present). If KA-D fails on a footing, CA and CP on that footing are NOT EVALUABLE.

Metrics per (cell, k) and window (all on G60):
- Coarse-grained profile: Q_bar_W(r) = mean of Q(<r, t) over W's samples. Layout L = median |Delta|,
  Delta = log10[(M_b(r) + Q_bar_W2(r))/(r^2 g_law(r))]; L_tr, L_deep on the regime subsets.
- D_k = W2 mean of Q(<x_k, t)/Q_law(x_k); band [0.794, 1.26].
- S1 drift = median |log10(Q_bar_W2/Q_bar_W1)|. Passes if <= 0.02 dex or <= 2 D_shot, D_shot = median over G60 of
  sqrt(2 var_inc(r)) / (Q_bar ln 10), var_inc(r) = Sum_i dq_i^2 p_i (1 - p_i), p_i = fraction of W1+W2 samples with
  shell i below r (the incoherent, independent-phase expectation, no averaging gain).
- S2 coherence = median over G60 of C(r) = Var_t[Q(<r, t)] / var_inc(r) over W2. Passes if C <= 2. (The absolute
  fluctuation median std_t log10 Q is reported.)
- Stationary = S1 and S2 pass. Clip fraction > 1 % of held shell-steps over the run, or the step cap: cell NOT
  EVALUABLE.

Words (Q2), per footing and arm, over its 4 (log M_b, k) cells; dwarf end over its 2 cells (9.4), same rule:
1. NOT EVALUABLE: a KA of the arm fails, or more than 1/4 of cells are NOT EVALUABLE (dwarf end: either cell).
2. DOES NOT PHASE-MIX: S1 or S2 fails in at least half of the evaluable cells.
3. PHASE MIXING SUFFICES: every evaluable cell stationary, L <= 0.054 and D_k in band.
4. TOLERANCE TOO TIGHT: not 2, L > 0.054 in at least half the cells, and in those cells the arm's f_osc > f_osc,max.
5. STATIONARY OFF THE LAYOUT: otherwise.
**Lane word per footing = CA's word.** If CA is NOT EVALUABLE the lane word is NOT EVALUABLE and the H arms' words are
reported as the held-only evidence. ALREADY CLOSED is decided in INVENTORY.md section B (no).

Q3, per (cell, k): f_osc of CA and of CP (W2 mean) against f_osc,max: BELOW or ABOVE.

MUTATE twins (on H-coh A = 0.1, all 4 cells per footing):
- MT1 same period: each held shell feels only -omega0^2 (r_i - r_eq,i), omega0 = median A7 omega over shells with
  r_eq < x_k (no coupling, no dephasing). Bites if S2 fails (C > 2) in every (cell, k) and the absolute fluctuation in
  W2 is >= 0.7 of that in W0 (no decay).
- MT2 f x 3: H-coh at A = 0.1 sqrt(3) (small-amplitude f scales as A^2). Bites if L(MT2) >= 1.5 L(H-coh 0.1) in at
  least 3 of the 4 (cell, k) per footing.
- MT3 push off: H-coh 0.1 with the push removed. Bites if L > 0.054 or D_k out of band in every (cell, k), and its
  word is not PHASE MIXING SUFFICES.
- If MT1 or MT3 does not bite on a footing, that footing's lane word is NOT EVALUABLE (the machinery is blind). MT2
  not biting is reported as a caveat. Analytic twin A6 and the Lean twin as in section 1.

## 4. SHK1 comparison (pmx1_shk1_fluid.py, a modified copy of SHK1's shk1_fluid.py)

- SHK1's MAIN arm on supply S1 ("C1" read as Part C on S1): ZGRID equal, DTFAC 0.25, p = 1.5, k_th from SHK1's
  shk1_kth_S1.json, N 400, both footings, log M_b 9.4 and 10.45. Physics unchanged; added: the same recorder (Q on the
  400 radii in W1, W2), held kinetic f_osc and thermal f_th = Sum_{held, r < x_k} dM (gamma - 1) e / Sum dM g r; the
  wall-clock cap replaced by a step cap of 5e6.
- KA-SHK: the copy's final D_2 equals SHK1's saved fluid_runs_S1/main_*_N400.npz D2s[-1] to 1e-9 relative, else the
  comparison is NOT EVALUABLE.
- Same metrics and word rule (S2's var_inc uses zone charges); step 4 compares f_osc + f_th with f_osc,max.
  Reported as a comparison; it does not set the lane word.

## 5. Reported, ungraded

- Jeans closure check on H runs: Delta predicted from the measured W2 Pi and lambda through A3, against the measured
  Delta (median difference).
- STP1's control numbers (f_osc 0.09-0.31, time-averaged D_k 0.53-1.32) beside CA's.

## 6. Compute rules

CPU only, nice -n 19, `python3 -I -B`, <= 4 processes, < 1 GB each, total wall < 1.5 h; every run capped by steps or
simulated time; outputs .out + .json; nothing downloaded; no existing file edited; no commit.

## 7. Hand estimate (before any number)

- f_osc,max: 0.005-0.05 at 9.4 and 0.01-0.08 at 10.45, both footings (55 %). In the deep regime the held well is set
  by y, not g, so small dispersion matters (A3-A4) (80 % that the deep-only tolerance is tighter than the transition's).
- KA-D passes with the softened centre (60 %).
- H-coh: DOES NOT PHASE-MIX at every A (shells near R_k have T_osc ~ the age) (70 %).
- H-inc: stationary at A = 0.3 (60 %); off the layout at A = 1.0 (75 %).
- CA: not PHASE MIXING SUFFICES (85 %); its f_osc above f_osc,max (80 %); words the same on both footings (80 %).
- CP: NOT EVALUABLE by clip (50 %).
- SHK1: stationary off the layout, f_osc + f_th above f_osc,max (85 %).
- MT1 bites (85 %), MT2 bites (65 %), MT3 bites (85 %). Lean compiles (85 %), twin fails (95 %).
