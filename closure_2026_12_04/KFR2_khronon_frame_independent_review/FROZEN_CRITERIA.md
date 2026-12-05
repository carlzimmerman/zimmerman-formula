# KFR2 frozen criteria: an independent, hostile review of KFR1 (the clock's frame at the Sun)

2026-12-04. Committed alone, before any script, run or number of this lane. Under review: KFR1
(`closure_2026_12_04/KFR1_khronon_rest_frame_at_the_sun/`, origin 1e6266d1ed; criteria 2ed41bbd0e, result 0ab9939563
locally). Information only: this lane changes no word in any table and adopts nothing. kappa = 1/2 and 5.41 FITTED.
Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9 (mu_K = 1e9 per Mpc) stay ADOPTED.
Cold dark energy is a gravitating field component, never a particle. kfr1_derive.py is not imported or executed.

What I read before freezing (so the reader knows what these criteria were written knowing): KFR1's four files and its
script; MS3 README.md, CRITERIA.md and the keys of MS3.json (`bracket_per_gate`, the worst-U `ladder` entries); MVS2
REVIEW.md; G9P1 RESULT.md:28-36, :110-140; the gate table TABLE.md:36-62; the action as V3_FULL_PICTURE.md:23-37 and
FINAL_THEORY_2026_11_07.md:15-27 write it; FORM_B_SIX_RULES.md:15-70; CJ1 COMPLETED_FORM.md:20-30, :120-130; JDB1
RESULT.md:1-30, :70-100; the P9 owner decision; MWD1 RESULT.md:88-100; AC15 README.md:10-22, :96-101; X15 README.md:26-32;
NA1 FROZEN_CRITERIA.md:44-58; QX5 iter c FROZEN_CRITERIA.md:1-12; C6 README.md:38-48, :98-106; D10 README.md:6-12; V3W
README.md:18-21; CQ2 SEALED_PREDICTION.md:5-18; FN1 owner decision :20-27. No number below is computed yet.

## 1. The six claims as review questions

- **Q1(a)** Linear order: does a steadily moving point mass have only P = 0, J = 0 and GR's metric, and is R_A =
  2GM/w^2 = 0.034 AU at 229.8 km/s, with the planets' |delta V|/w as KFR1 prints? (Cross-check only: cite G9P1 T1 and
  MVS2 C1; recompute only R_A and the planet table.)
- **Q1(b)** Is the khronon in this action a gradient field, so that no-vorticity applies exactly? Does any term let the
  clock's flow carry vorticity or be entrained by rotating matter? Is "single-valued" needed, and is it reasonable? Is
  there a configuration KFR1 did not list in which the clock moves with the Sun?
- **Q2** Does F-gal follow given d1, and is the host's configuration really "not determined by the action" at the
  adopted stiffness P9? Are the CJ1 quotes at the cited lines?
- **Q3** In perturbed FRW, does the clock's equation of motion, derived from the action's clock sector, equal the dust
  geodesic equation? Which terms are dropped? Does P9's mu_K term change it?
- **Q4** Is the frame KFR1 assigns to each row (G1, G2, G3, G6 own; G9 none needed; G12 galactic) what the cited files
  say, path:line?
- **Q5** What are MS3's 0.063 and 0.617 (cells, speed, L*, mu_K, footing, reading, bracket or central)? Are "margin
  about 16" and "margin 1.6 instead of 5.8" fair one-line summaries?
- **Q6** Does the PROPOSED convention remove every inconsistency of KFR1's inventory, or create new ones (rule 6's
  static halo, the globular row, the wide-binary sealed REST branch, hosted systems)? Would any gate word change under
  it, on either footing? The reading for and against at equal strength.

## 2. My own checks (script `kfr2_check.py`, own sympy; pass lines fixed now)

- **C1 (Q1b, exact).** In a general stationary, axisymmetric metric with frame dragging (functions of R, z: lapse,
  g_t-psi, g_psi-psi, g_RR, g_zz), u_a = -N d_a tau for generic tau: the twisting 3-form u ^ du vanishes identically.
  Pass: every component simplifies to exactly 0. For tau = t + f(R, z): u_psi = 0 exactly, and the clock's angular
  velocity u^psi / u^t equals -g_t-psi / g_psi-psi (the frame-dragging rate) exactly. Pass: residuals exactly 0.
- **C2 (Q1b, single-valuedness).** A winding clock tau = t + f(R, z) + m psi in a static axisymmetric metric: (i) the
  condition for d tau to be timelike, solved exactly; pass: sympy returns a region excluding R < |m| c (times the
  metric factors), i.e. the clock fails on a tube around the axis; (ii) m(R) not constant makes u_R depend on psi
  (u not periodic); pass: d u_R / d psi is not identically 0; (iii) the tube radius for a clock co-moving at V_c(R0)
  229.8 km/s at R0 8.178 kpc, printed (no pass line; a number).
- **C3 (Q1b, the configuration KFR1 did not list).** A freely falling (P = 0, geodesic) irrotational clock whose flow
  line through the Sun is the Sun's orbit is kinematically allowed. Raychaudhuri with zero vorticity and zero initial
  expansion: theta' = -4 pi G rho - theta^2/3. Pass: sympy's solution blows up at t_c = (pi/2) sqrt(3/(4 pi G rho))
  exactly (residual 0). Then t_c at rho = 0.1 Msun/pc^3 (a stated round value, not data), printed (estimate).
- **C4 (Q3).** Perturbed FRW, conformal Newtonian gauge, with my own clock normalisation tau = T(eta) + chi, T' = a
  (background Q = 1; KFR1 used tau = eta + chi). Pass, each residual exactly 0 at first order:
  (i) the clock's acceleration from Christoffels equals the kinematic identity a_mu = -D_mu ln Q;
  (ii) its spatial part equals d_i Phi + v_i' + H v_i with v = -grad chi / a-normalised as derived (agreement with KFR1's
  F1 under a different normalisation = reparametrisation invariance);
  (iii) hence the clock's peculiar velocity obeys v' + H v + grad Phi = -grad(delta Q) exactly at first order.
  Then from the action's clock sector (K(Q) and P terms, quadratic order), (mu_K^2/K) delta Q = -(J + D.P) (sympy:
  the derivative of the quadratic Lagrangian with respect to delta Q, residual 0). Number: (k / mu_K)^2 at P9 for
  k = 1/Mpc, 1/kpc, 1/pc, 1/AU (no pass line).
- **C5 (Q5).** Read MS3.json: the two numbers, their cells, brackets and readings; the rung means beside them; margins
  1/x. Pass: 0.617 and 0.063 reproduced to 3 digits from `bracket_per_gate`, with their `at` cells printed.
- **C6 (Q4, Q2 quotes).** For each path:line KFR1 cites for a row's frame and for rules 4 and 6, the quoted excerpt is
  found at that line. Pass: substring found at the cited line (whitespace-normalised), each one.
- **C7 (Q1a numbers).** R_A = 2GM/w^2 at 229.8 km/s, and at 247.30 km/s (the Sun's azimuthal speed in the record's
  Galactic frame, MWD1 RESULT.md:95); the planets' largest |delta V|/w by my own closed form (R_A/2r)/sin(theta_min/2)
  with theta_min = 59.6 - 7 deg. Pass: KFR1's table reproduced to 2 % at 229.8 km/s.
- **C8 (Q2 at P9, estimate, no pass line).** In the dust limit the clock's acceleration is c^2 grad(delta Q) with
  (mu_K^2 c^2 / 4 pi G) delta Q a mass density, so a clock standing in the Galaxy (acceleration about V_c^2 / R0) needs
  a charge-density difference of about mu_K^2 g R0 / (4 pi G) across R0. Printed at P9 beside the local dark density
  0.01 Msun/pc^3 (stated round value).

## 3. Twins (each must fail its own check and leave the others passing)

- **T1** (C1): add a rigid rotation to the covector, u -> u + eps Omega R^2 d psi: u ^ du must be non-zero.
- **T2** (C2): use the contravariant u^psi in place of u_psi in the co-rotation test under frame dragging: must be
  non-zero, so the "u_psi = 0" check fails.
- **T3** (C3): drop the theta^2/3 term: no finite blow-up; the check fails.
- **T4** (C4): use KFR1's normalisation tau = eta + chi in (i): a_i = -d_i delta Q must fail (residual a H-term).
- **T5** (C5): read `Lmin` for `Umax`: must not reproduce 0.617 / 0.063.
- **T6** (C6): every cited line shifted by +5: must fail.
- **T7** (C7): theta_min = 59.6 deg (inclinations ignored): must miss Mercury's 0.098 by more than 2 %.

## 4. Words per claim

`STANDS` / `STANDS WITH LIMITS` (list the limits) / `DOES NOT STAND` (name the error) / `NOT CHECKABLE FROM THE
RECORD`. A claim stands only if my own checks reproduce it; arithmetic that stands with a framing that does not is
split and both words given. Findings as MUST FIX (changes what a reader takes from KFR1) / SHOULD FIX / NOTE, with
file:line. For Q6, the reading for adopting and against, at equal strength, and the gate words under the proposal per
row and per footing.

## 5. Discipline

One process, `caffeinate -i nice -n 17 python3 -I -B`, under 1.5 GB; `memory_pressure | tail -1` read before the run,
go at 20 % free or more. No network, no data fetch. DEPARTURES.md append-only. Never "confirms", "supports", "rules
out", "closes" or "proves" a theory.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
