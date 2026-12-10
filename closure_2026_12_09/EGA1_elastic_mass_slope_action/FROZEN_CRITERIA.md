# EGA1 — an action for emergent gravity's mass-slope term, graded on every gate (frozen criteria, 2026-12-09)

**Carl's words (2026-12-09), after RVL1 landed:** "SWING IT BRO!!!"

Committed alone, before any EGA1 script or number. Information only: adopts nothing, changes no gate word. kappa = 1/2
and 5.41 FITTED. Cold dark energy is a gravitating field component. Footings never pooled. No network: if a paper is
needed it is listed and the lane stops for Carl's GO.

## 1. Why

RVL1 (`closure_2026_12_09/RVL1_rival_theories_card/`) graded Verlinde's emergent gravity (EG): G13a PASSES (Z +0.22 /
-0.21, form B +4.41 / +4.07) and G11a's best fit on record (chi2 131, form B 199), under Brouwer's lensing assumption,
with no action. EG's apparent mass is M_D^2 = (a_V r^2 / G) d(M_b r)/dr, a_V = c H0 / 6. For a point mass it is the
deep-MOND phantom; where M_b(r) still rises it is larger by sqrt(1 + s), s = dln M_b / dln r (about 1.4 at s = 1).

## 2. The objects (fixed before any number)

Spherical identity: G d(M_b r)/dr / r^2 = g_N + 4 pi G rho_b r =: X.

**The local, covariant object (stated, then tested).** In spherical symmetry r equals the radius of curvature of the
baryonic equipotential, R_c = 2 / div(n), n = grad Psi_N / |grad Psi_N|, taken on the khronon's spatial slice. So
X_A = |grad Psi_N| + 4 pi G rho_b R_c is local and needs no centre; in vacuum X_A = g_N exactly.
The lane reports where R_c misbehaves (planar / sheet geometry, where div(n) -> 0) as a finding, not a fix.

**Member V (law level).** Form B's law written as P (P + g_N) = a0 g_N (P = phantom acceleration; the same as
nu = 1/2 + sqrt(1/4 + 1/y)) is generalised to

  P (P + g_N) = a0 X.

Point mass / vacuum: X = g_N, so V = form B exactly (K0). Deep regime: P^2 -> a0 X, EG's formula with a_V -> a0 =
c H0 / 5.79. No new constant.

**Member VA (action level).** QUMOND in form B's carrier, matter coupled to Phi only:
L = -rho Phi - (1/4 pi G) grad Phi . grad Psi + (1/8 pi G) w(u, X), u = |grad Psi|,
X = div(R_c grad Psi), w = w0(u) + phi(X), w0 fixed so that the vacuum point mass gives form B exactly. Spherical field
equation (derived in the lane, checked numerically by reciprocity): P = P_B(u) - u phi''(u) - (r/2) d phi'(X)/dr.
One choice, frozen: phi'(X) = k sqrt(a0 X), k chosen so the deep power law M ∝ r (s = 1) gives EG's sqrt 2. k is a
matched constant, counted as fitted (it cannot BEAT under the rule "no new fitted constant").

**Candidates (a) and (c)** (elastic / strain medium; the cold charge redistributing on the baryon profile) are tested
against the reciprocity statement of section 3: if their matter coupling is through the metric only, they fall in the
same class as VA, and the lane says so rather than building a second harness. JLS1's (e2) lobe machinery is not
duplicated (JLS1 is still running; its (e2) is keyed to r_ta, not to the baryon slope).

## 3. The structural test (reciprocity)

Claim to test: with matter coupled minimally (L_m = -rho Phi) and any number of auxiliary fields, the on-shell action
S[rho] has dS/drho = -Phi, so the response dPhi(x)/drho(x') is symmetric. Test on a spherical grid of shells:
K_ij = dPhi(r_i) / dm_j. Words: SYMMETRIC (max |K - K^T| / max |K| <= 1e-6) or ASYMMETRIC (>= 1e-3). Expected
before computing: form B SYMMETRIC, EG and V ASYMMETRIC, VA SYMMETRIC. If V is ASYMMETRIC, V has no action with minimal
matter coupling and is graded as a law (like EG): G0 FAILS and lensing is NOT PREDICTED unless a metric is stated.

Health (VA): ghosts, gradient instability, c_T. Psi and Phi carry spatial gradients only in the khronon frame (as form
B's QUMOND carrier); the tensor sector is untouched, so c_T = c (GW170817) by construction. The lane states whether the
X term adds a propagating mode.

## 4. Grades (both footings, never pooled; lensing from phi + psi only, the MUT2 erratum lesson)

| row | how | 
|---|---|
| G13a | ZN4 G-OUT-M3 through RVL1's harness (`rvl1_g13a.py` exec of LFX1's injection). Letter: form B's clusters are on the hot branch (rule 5; reference layout, no law), so V and VA inherit form B's cluster mass and Z unchanged. Information beside (not a word for form B): the law-with-slope acting on the baryons with no cold share, as RVL1's EG mode (V-law), H0 = 100 h of the h cell, a0 = c H0 / 5.79. |
| G11a | Record's KiDS grader via RVL1's `rvl1_g11a.py` chain (ISO1 inputs). Lenses are point masses there, so V = VA = form B exactly (stated, not rerun). Beside: form B's law on the isolated point lens with no cold (same harness as EG), to locate where EG's 131 vs form B's 199 comes from; report the 1.3-2.7 Mpc group. |
| G10a | PD1 / QX8 pooled SPARC grader (Upsilon refit, line 0.0660), X from each curve (M = g_bar r^2 / G, d(M r)/dr), algebraic like for like with form B algebraic; beside: with QX8's exact-field table added. |
| G10b | FG1 / QX11 Upsilon tilt: NOT RE-GRADED here unless the QX11 harness accepts the law by one function (decided in the run, said in DEPARTURES). |
| G10c | LAW2's measured rows (raw HUDs, FRIDA, AGC 114905, SPARC R5), LCU1's grade. Profile for s at the measured radius, frozen: gas exponential with Sigma(R_HI) = 1 Msun/pc^2, D_HI from Wang et al. 2016 (log D_HI = 0.506 log M_HI - 3.293), M_HI = M_gas / 1.33; stars exponential, R_d = r_h / 1.678; s = dln M(<R) / dln R of the cylindrical enclosed mass. g_N kept as the record's (all baryons enclosed); only X = g_N (1 + s) changes. Beside: s = 0 (the record's convention; then V = form B). |
| G10d | QX18 ellipticals: NOT RE-GRADED unless the harness accepts one function (as G10b). |
| G1, G3 | Planets sit in vacuum: X = g_N, V = VA = form B (stated, with the size of the non-spherical R_c correction). |
| G2, G6 | Binaries in vacuum: identical to form B. Pal 4: stars inside the cluster have s > 0; spherical isolated estimate of the change, beside; the word stays form B's unless the estimate moves it. |
| G4, G5, G7, G8, G9, G12, G14, G15, G16 | G4 c_T: VA inherits; V NOT PREDICTED (no metric). G5 slip: VA inherits form B's; V NOT PREDICTED. G7 inherited. G8: VA health as section 3; V FAILS (no action). G12 MW curve: spherical estimate beside, word NOT RE-GRADED. G14: the term acts only where the law acts (static clock); inherited. G15, G16 inherited. |

## 5. Words

- **BEATS FORM B**: higher tally on the letter AND the neutral reading (RVL1's neutral set), no new fitted constant
  beyond a_V = a0.
- **TRADES**: say which rows.
- **NO**: does not beat and does not trade.

Each member gets a word; the lane's headline is the best member's word.

## 6. Controls

- **K0**: point mass / vacuum: V and VA equal form B to 1e-12 (relative) on a grid of y; form B's G10a / G10c numbers
  reproduced (0.0541 / 0.0537 algebraic; HUD -0.507 / -0.545).
- **K1**: RVL1's EG numbers reproduced: G13a EG Z +0.216 / -0.209 (h0672 / h0686, f* 0.034, canonical) from RVL1's
  cache read by this lane's report, and the EG G10a 0.0960 and G10c -0.570 through this lane's code path.
- **K2**: planted profile M ∝ r: V's deep phantom / form B's = sqrt 2 to 1e-3 at y -> 0; VA's = sqrt 2 by k.
- **MUTATE**: s forced to 0 everywhere -> V = form B on every graded row (G10a rms and G10c medians equal to 1e-12);
  a0 x 2 moves G10a.
- Reciprocity grid checked on form B (must be SYMMETRIC) before reading V or VA.

## 7. By-hand guess (before any number)

- Reciprocity: V and EG ASYMMETRIC, so no action with minimal coupling; VA symmetric but its slope term is
  "slope of the slope" and differs from EG away from s = 1.
- G13a: letter unchanged (FAILS, rule 5). V-law on baryons beside: near EG, |Z| < 2 at one f*.
- G11a: identical to form B. EG's lower chi2 comes from the missing cold share / neighbour sum, not the slope term.
- G10a: V slightly worse than form B (rms ~0.06), VA worse.
- G10c: worse by 0.05-0.10 dex (HUD median about -0.6).
- Words: V NO (loses G0-type action and G5 slip as NOT PREDICTED, gains nothing on the letter); VA NO.

## 8. Machine rules

Peak RSS under 4 GB; disk watchdog pauses below 15 GB free and resumes above 20 GB (no swap condition); no git gc, no
maintenance; no home paths; explicit-path commits; replay push. Departures in DEPARTURES.md; Lean certificate of the
tallies (main exit 0, mutant exit 1).
