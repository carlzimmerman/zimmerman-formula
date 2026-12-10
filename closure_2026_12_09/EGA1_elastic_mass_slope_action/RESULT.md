# EGA1 — an action for emergent gravity's mass-slope term (2026-12-09)

**Carl's words (2026-12-09), after RVL1 landed:** "SWING IT BRO!!!"
Spec: FROZEN_CRITERIA.md (committed alone first, local 9c0688086a). Departures D1-D9 in DEPARTURES.md.
**Information only: adopts nothing, changes no gate word.** kappa = 1/2 and 5.41 FITTED. Cold dark energy is a
gravitating field component. Footings never pooled. No network; no paper was needed.

## 1. Verdict: NO

**No member beats form B, and neither trades on the tally: V and VA each read DOES NOT BEAT against form B
(10/5/2) and MUT1 (11/4/2), on the letter and the neutral tally.**

- **There is no action for Verlinde's mass-slope law with matter coupled through the metric.** If matter couples only
  as -rho Phi, the on-shell action obeys dS/drho = -Phi, so the response dPhi(x)/drho(x') must be symmetric. That
  holds whatever the auxiliary fields: an elastic medium, a second potential, or the cold charge.
  - On 9 smooth shells, form B's response is SYMMETRIC (1e-7).
  - EG's and member V's responses are ASYMMETRIC, by 11 % and 12 %. Halving the grid spacing does not change this.
  - So candidates (a), (b) and (c) cannot give the slope law in this form.
- **The term does exactly what G13a needs, but only outside form B.**
  - Form B's clusters are on the hot branch (rule 5), so V and VA leave G13a at +4.41 / +4.07 on the letter.
  - Beside, as information: V's law acting on the cluster baryons with no cold share PASSES G-OUT-M3. Z is
    +1.79 / +1.42 canonical and +0.72 / +0.39 alt. The slope term alone raises the outer amplitude by 1.35x.
  - The same law without the slope term gives +4.76 / +4.26 and FAILS.
  - The other cluster keys fail as EG's do (G-OUT-all -2.98 canonical, G-MID-T3 +2.78).
- **The same term breaks SPARC.** V's G10a rms is 0.0787 / 0.0843, against the 0.0660 line, so it FAILS; form B
  gets 0.0541 / 0.0537. SPARC's outer points have s = dlnM_b/dlnr of about 0.55, so V over-boosts them.
- **It also makes G10c worse,** as warned. HUD median -0.559 / -0.598 against form B's -0.507 / -0.545;
  AGC 114905 -1.075 / -1.113.
- **G11a: EG's lead does not come from the slope term.** The lenses are point masses, so V = form B there.
  - Form B's own law on the same isolated point lens, with no cold share, scores chi2 113.7 / 126.8. That is better
    than EG's 131.1 and the record's 199.1 / 195.8.
  - The record's gap comes from what the form B column adds (the cold share and rule-6 layout), not from the law.
  - The 1.3-2.7 Mpc group still over-predicts by 0.136 / 0.177 dex (5.2 / 7.0 sigma), as EG's does (0.179). Summing
    neighbours linearly, as both do, does not fix it.
- **The action member VA is healthy on paper but fails in galaxies.**
  - It is a QUMOND function of X = div(R_c grad Psi). Its response is SYMMETRIC (5e-8), and it equals form B
    exactly for a point mass.
  - Reciprocity turns its slope response into a gradient ("slope of the slope"): sqrt(1 + p) becomes 1, 1.03, 1.12,
    1.41, 1.86, 2.41, 3.83 for p = 0 to 3.
  - Its pieces scale as sqrt(a0 g_N) and cancel only in spherical vacuum. Inside galaxies it gives g <= 0 at 11 % of
    SPARC's points, so G10a rms is 62.
  - It carries a matched constant k = -2 sqrt 2.

## 2. The objects

- **The local covariant object for Verlinde's r.** In spherical symmetry, r is the radius of curvature of the
  baryonic equipotential, R_c = 2 / div(n) with n = grad Psi_N / |grad Psi_N|. So X = g_N + 4 pi G rho_b R_c is
  local, needs no centre, and equals g_N in vacuum.
  - Inside a uniform core in an external field, X = 4 g_ext, so it stays bounded.
  - In sheet or slab geometry (inside a thin disc layer, away from the midplane) div(n) -> 0 and R_c diverges. Disc
    galaxies then need a 3D solve, and the term is ill-defined in the layer. The grades above use the spherical
    reading, as RVL1 did for EG, which is generous to V.
- **Member V:** P (P + g_N) = a0 X. Form B is P (P + g_N) = a0 g_N, so V equals form B exactly for a point mass or in
  vacuum (K0, 0 / 2e-16). In the deep regime P^2 -> a0 X, which is EG with a_V -> a0. It adds no new constant.
- **Member VA:** L = -rho Phi - (1/4 pi G) grad Phi . grad Psi + (1/8 pi G) [w0(|grad Psi|) + phi(X)].
  - phi'(X) = k sqrt(a0 X), with k = -2 sqrt 2 matched at s = 1. w0 is fixed by K0.
  - Spherical field equation: P = P_B(u) - u phi''(u) - (r/2) d phi'(X)/dr.
  - Psi and Phi carry spatial gradients only in the khronon frame, as form B's carrier does. The tensor sector is
    untouched, so c_T = c (GW170817).
  - Its health is form B's QUMOND carrier's.

## 3. Why candidates (a)-(c) collapse to the same answer

- **Where the dependence on rho_b can enter.** In any action with L_m = -rho Phi, a local dependence on rho_b enters
  Phi as dh/drho. So it enters the force only as a gradient, grad(dh/drho), never algebraically as in EG's
  sqrt(a 4 pi G rho r).
  - VA is the simplest such member, and its gradient is what makes it repel at steep edges.
- **How (a) and (c) fall under this.** An elastic strain medium (a) and the cold charge redistributing on the baryon
  profile (c) are covered whenever they couple through the metric only.
- **The only exits** (D7), neither built:
  - rho_b inside the gravitational Lagrangian. That gives a force on baryons that is not from the metric, and is
    ill-defined for point masses.
  - A non-local action keyed to a centre. That is not covariant.

## 4. Grades (canonical / alt; letter unless marked beside)

| row | form B | V | VA |
|---|---|---|---|
| G13a G-OUT-M3, f* 0.034 (h0672 / h0686) | +4.41 / +4.07 FAILS | same (rule 5) FAILS | same FAILS |
| beside: law on cluster baryons, no cold | BLAW +4.76 / +4.26, alt +3.99 / +3.51 FAILS | **+1.79 / +1.42, alt +0.72 / +0.39 PASSES** | +4.41 / +3.94, alt +3.60 / +3.16 FAILS |
| G11a CENTRAL chi2 | 199.1 / 195.8 FAILS | same (point lenses) | same |
| beside: bare law on the isolated point lens | 113.7 / 126.8 FAILS (G3M -0.136 / -0.177) | same | same |
| G10a rms (line 0.0660), algebraic | 0.0541 / 0.0537 PASSES | **0.0787 / 0.0843 FAILS** | 62.5 / 62.9 FAILS |
| G10a with QX8's exact-field table | 0.0561 / 0.0558 | 0.0745 / 0.0789 FAILS | — |
| G10c HUD / FRIDA / AGC 114905 | -0.507 / -0.346 / -0.996 FAILS | -0.559 / -0.378 / -1.075 FAILS | -0.322 / -0.183 / -0.808 FAILS |
| G10c alt | -0.545 / -0.384 / -1.033 | -0.598 / -0.415 / -1.113 | -0.359 / -0.219 / -0.844 |
| G1, G3 (planets in vacuum) | PASSES | same (X = g_N exactly) | NOT GRADED (D4: uncancelled 1.8e-4 of g_N at 1 AU unless exact) |
| G2 binaries / G6 Pal 4 | FAILS / PASSES | same; Pal 4 isolated V/B 1.08 (beside) | FAILS / NOT GRADED |
| G4 c_T, G5 slip, G9 | PASSES | rule reading: same; law reading: NOT PREDICTED | PASSES (inherited) |
| G8 health | PASSES | FAILS (no action: ASYMMETRIC) | PASSES (inherited carrier) |
| G12 MW curve | PASSES | NOT GRADED (v_c +6 % at 8 kpc, spherical) | NOT GRADED |
| G14, G7, G15, G16 | P, P, ND, ND | inherited | inherited |

Tallies (P / F / ND / NG / NP, letter and neutral; `ega1_card.out`, certified in `EGA1.lean`, exit 0;
`EGA1_MUTATE.lean`, V's G10 flipped to PASSES, exit 1):

| member | letter | neutral | vs form B | vs MUT1 |
|---|---|---|---|---|
| form B | 10 / 5 / 2 / 0 / 0 | 9 / 3 / 1 / 0 / 0 | — | — |
| V, rule on form B's carrier | 8 / 6 / 2 / 1 / 0 | 7 / 4 / 1 / 1 / 0 | DOES NOT BEAT / DOES NOT BEAT | DOES NOT BEAT / DOES NOT BEAT |
| V, law with no action | 4 / 5 / 2 / 1 / 5 | 3 / 3 / 1 / 1 / 5 | DOES NOT BEAT / DOES NOT BEAT | DOES NOT BEAT / DOES NOT BEAT |
| VA (k matched, fitted) | 6 / 5 / 2 / 4 / 0 | 5 / 3 / 1 / 4 / 0 | DOES NOT BEAT / DOES NOT BEAT | DOES NOT BEAT / DOES NOT BEAT |

**Row-level trade (information).** V acting everywhere, with no hot branch and no cold share in clusters, would gain
G13a and lose G10a. That is the trade EG makes (EG's G10a is 0.096). It is not a member of form B: it removes rule 5
and the cold share at cluster scale, and it has no action.

## 5. Controls

| control | result |
|---|---|
| K0 point mass, y 1e-8..1e8 | V/B 0, VA/B 2.2e-16, B vs nu_B 3.3e-16 PASS |
| K0 G10a form B exact-field vs PD1 | 0.05605 / 0.05583 exact PASS |
| K0 G10c form B HUD | -0.5066 / -0.5449 vs -0.507 / -0.545 PASS |
| K0 G13a letter (form B = OFF job, RVL1's cache) | +4.408 / +4.074 (ZN4's) PASS |
| K1 EG G13a, every key, both footings, this lane's job vs RVL1's | max dZ 0.0 PASS |
| K1 EG G11a CENTRAL chi2 | 131.0624 vs 131.0624 PASS |
| K1 EG G10a / G10c (point, as RVL1) | 0.09603 / -0.5704 PASS |
| K2 planted M ∝ r, y = 1e-8 | V 1.41423, VA 1.41423 vs sqrt 2 PASS |
| MUTATE s = 0 | V = form B on G10a rms and G10c HUD to 0 PASS |
| MUTATE a0 x 2 | G10a 0.0787 -> 0.1164 moves PASS |
| Reciprocity on form B before V | SYMMETRIC 1.0e-7 (2.5e-8 at grid x2) PASS |
| Lean | EGA1.lean exit 0; EGA1_MUTATE.lean exit 1 |

**By-hand guess** (criteria section 7) against the outcome:
- Right:
  - reciprocity (V and EG ASYMMETRIC, VA SYMMETRIC);
  - G13a letter unchanged;
  - G11a: EG's lead is not the slope term;
  - G10c worse by about 0.05 dex;
  - words NO.
- Wrong:
  - G10a, which fails outright (0.079, not about 0.06);
  - VA, which is far worse than guessed (negative g at steep edges);
  - V-law on cluster baryons passes G-OUT-M3, and the bare law beats EG on G11a (113.7).

## 6. Files

FROZEN_CRITERIA.md, DEPARTURES.md, `ega1_core.py` (reciprocity, K0, K2, MUTATE, G10a, G10c, estimates ->
`ega1_core.json/.out`), `ega1_g13a.py` (-> `ega1_g13a.json/.out`, `cache_g13a/`), `ega1_g11a.py` ->
`ega1_g11a.json/.out`, `ega1_va_sign.py` -> `.json/.out`, `ega1_card.py` -> `ega1_card.json/.out`, `EGA1.lean`,
`EGA1_MUTATE.lean` and their `_lean.out`, `first_run_h_cell_a0/` (D1), `watchdog.sh`. No raw data.
