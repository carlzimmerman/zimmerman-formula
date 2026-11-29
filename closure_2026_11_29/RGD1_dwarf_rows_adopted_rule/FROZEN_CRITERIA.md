# RGD1 frozen criteria: scorecard rows 35, 36 and 37 re-graded under the adopted rule 6

Written 2026-11-29 after INVENTORY.md and committed alone, before any script or number of this lane exists. TEST lane,
not blind. It adopts nothing, relabels nothing, changes no scorecard word and edits no file of RB2, RSC1 or XJ1.
Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10), side by side, never pooled. Kappa = 1/2 and the share
5.41 are FITTED. Cold dark energy is a gravitating field component, never a particle. Nothing here says the data favour
the framework or the standard model. Anything decided after a number is seen goes in a dated amendment marked POST HOC.

## 0. The question

RB2 graded rows 35 (MW ultra-faints, bright M31 dwarfs), 36 (DF2, DF4, NGC 147, IC 1613) and 37 (Coma UDGs, MW
classical dwarfs) with the law's halo at every radius. Under rule 6 as adopted on 2026-11-29 (the law's own halo,
unscaled, inside the third caustic R_3; XJ1's exact junction outside), do RB2's labels on these rows change, when RB2's
own estimator, gates and label rules are kept and only the layout changes?

## 1. The code

- `rgd1_rb2.py`: a copy of `closure_2026_11_09/RB2_form_b_hosted_rows/rb2.py` (read-only copy, provenance header) with
  the changes of sections 2 and 3 behind switches; D10's solver imported read-only from RB2's folder
  (`rb2_d10_copy.py`). Everything not named in sections 2 and 3 is RB2's code unchanged: X1's loader and Monte Carlo
  build with seed 20261031 and the same call order, XF1's C2 bootstrap (4,000 resamples, seed 11), SE2's Coma posterior
  with its seeds, U1's DF2 / DF4 geometry, RB2's LOW rule, reach rule, class-label rule and lane-label rule.
- The layout is XJ1's own code: the prefix of `closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lens3.py`
  up to its boundary marker, executed read-only as RSC1 does; `halo`, `profile_E(footing, log M_b, 0, "k3")`, `Mph`,
  `m_nfw`, `surf_kpc`. All at z = 0.
- `rgd1_grade.py` reads the runs' JSON files and rb2.json and writes `rgd1.out` / `rgd1.json` (the words, the changes,
  the checks). Runs are one process each, in sequence, at nice 19.

## 2. Part (a): the host's mass under the adopted layout

- Host layouts: the Milky Way and M31 at the M_b at which the law's asymptotic speed is RB2's V_c,
  log10(V_c^4 / (G a0) / Msun) with V_c = 200 / 230 km/s and RB2's G = 6.67430e-11 (RSC1's convention); NGC 1052 at
  RB2's own mass, log M_b = 11 (rb2.py `MH_1052 = 1e11`).
- The rule-6 factor Q(d) = (1 + M3(x)) / (1 + min(Mph(x), X)), x = d / sqrt(G M_b / a0): RSC1's `mratio`, the adopted
  layout's mass over XJ1's law at d. Q = 1 inside the host's R_3.
- **The host's mass under the adopted layout is RB2's host mass times Q(d)**: M_host(<d) = V_c^2 d Q(d) / G for the
  MW and M31, and d^2 g_law(G 1e11 Msun / d^2) Q(d) / G for NGC 1052. RB2's convention for the host (flat V_c, the
  law's point mass) is kept; only the rule-6 change is applied.
- Wherever RB2 uses the host:
  1. Jacobi radius, primary (k = 3, today's d) and strong edge (k = 3 at the strong distance): K multiplied by Q at
     that distance.
  2. Weak edge: RB2's k = 2 is the flat host's own tidal factor 3 - dlnM/dlnr. Under the adopted layout
     k = 2 - dln Q / dln d (central difference in ln d, step 1e-3); with part (a) off it is 2 exactly.
  3. MW orbits (strong edge): the potential Phi(r) = V_c^2 [ln r + integral_0^r (Q(r') - 1) dr' / r'] (on a fine log
     grid, linear interpolation in ln r); pericentre by RB2's bisection with the upper end at min(r_now, r_c), r_c the
     circular radius of L in that potential (L / V_c when part (a) is off). Same draws, same seed as RB2.
  4. The screened reading's cut (reported): K multiplied by Q(d).
  5. DF2 / DF4: the host mass in the Jacobi radius times Q(d_proj); the "host mass B would need" is reported against
     the adopted host mass, with Q held at the 1e11 layout while RB2's search scales the baryons.
  6. Coma's host is S1's measured beta model of a cluster above v*: unchanged (rule 6 keeps the reference at every
     radius for systems faster than v*, and the beta model is a measurement, not a layout).

## 3. Part (b): a dwarf's own cold halo beyond its own R_3

- Each dwarf's layout at its central baryonic mass (RB2's: 10^logMstar for the dSphs at Upsilon_V = 2, M* for Coma and
  DF2 / DF4), z = 0: R_3 = `surf_kpc(footing, 0, log M_b, 7)`, and XJ1's reference cold mass
  CR(x) = X m_nfw(min(x, x_ta) / x_s) / m_nfw(x_ta / x_s) with X, x_s, x_ta from `halo`. **Below log M_b 6.5, R_3 is
  XJ1's extrapolation as M_b^(1/3); the shell runs do not reach those masses.** This is a limit of part (b), stated
  with every number from it.
- RB2's own field (units a0, radius in Plummer radii a): cold mass m_law(r) = [g_law(r) - g_N(r)] r^2 / y in units of
  M_b, g_law = nu(g_N) g_N on Plummer baryons, uncapped.
- **Primary reading B6 (graded):** m(r) = m_law(r) for r <= R_3; for r > R_3,
  m(r) = m_law(R_3) + t [CR(x) - CR(x_3)], t = max(0, (X - min(m_law(R_3), X)) / (X - CR(x_3))), x = r / r_M with
  r_M = sqrt(G M_b / a0) at the central M_b. This is XJ1's junction with RB2's law in place of XJ1's point-mass law:
  inside R_3 nothing changes, beyond R_3 the rest of the share keeps the reference's shape and the total at turnaround
  is X M_b; where the law at R_3 already exceeds X, t = 0 and no cold mass is added beyond R_3.
- R_3 in Plummer units is R_3 / a for each Monte Carlo draw (a varies by draw); r_M, x_s, x_ta, X and R_3 in kpc are the
  central values.
- The field: g = g_N + y m(r) / r^2 uncut; RB2's tidal cut applied to that profile (inside r_J the adopted field;
  outside, g_N + y m(r_J) / r^2). The Jacobi radius solves RB2's equation with the adopted profile. RB2's "iso" reading
  (LOW test) becomes the adopted profile uncut. k_i (the Upsilon prior's slope) is the numerical derivative of the
  adopted uncut field at r_1/2 at fixed layout. Coma's E-V virial integral uses the adopted field at every radius.
- The screened reading (reported, not graded) carries part (a) only; part (b) is not applied to D10's screened profile.
- **Reported reading C6 (not graded, not in any word):** XJ1's code literally, with its cap: m_law replaced by
  min(m_law, X) at every radius inside R_3 too. RB2's form B never capped a dwarf's phantom, and rule 6's text says
  "unscaled"; whether the cap belongs to the adopted form is the lead's question, not this lane's. Reported with the
  labels it would give.

## 4. Runs

| run | part (a) | part (b) | host M_b | dwarf M_b in the layout |
|---|---|---|---|---|
| OFF | off | off | - | - |
| ON (graded) | on | on | central | central |
| A_ONLY, B_ONLY (reported) | on / off | off / on | central | central |
| HM, HP (brackets) | on | on | -0.2 / +0.2 dex | central |
| DM, DP (brackets) | on | on | central | -0.2 / +0.2 dex |
| C6 (reported) | on | on, capped | central | central |
| MUTATE (wrong twin) | on | on | central | central, but the first caustic (R_fold: `profile_E(..., 1.0)`, `surf_kpc` column 2) in place of the third for hosts and dwarfs |

Brackets move only the M_b given to the layout (R_3, t, Q); RB2's host convention (V_c, the 1e11 Msun law mass) and the
estimator's baryons are unchanged. NGC 1052 is bracketed by HM / HP; a scan of its layout over log M_b 10.5 to 11.6
(step 0.1, the lead's range) is reported for DF2 / DF4 (the DF part only).

## 5. Known answers (a failure prints no word)

- **KA0, reproduction:** run OFF reproduces rb2.json: every per-system Delta and sd (iso, prim, weak, strong),
  Delta_screened, rJ_over_r12, k_i, s_i, LOW and reach; every class statistic (median and 95 % interval, all readings);
  Coma's posteriors (main, half, all readings) and knob widths; DF2 / DF4 numbers; the class labels, LOW-row words and
  lane label. Numbers to 1e-10, words exactly.
- **KA1, layout:** R_3 of the Milky Way at log M_b 10.825 is 99.5 within 1 kpc and R_fold 185.8 within 1 kpc on both
  footings; the adopted layout's mass over the law's at 150 / 200 / 273 kpc reproduces RSC1's KA2 targets (from
  `xj1_mw.out`) within 0.01.
- **KA2, junction:** for a test dwarf (log M_b 7, Plummer a = 0.3 kpc, both footings) the B6 cold mass is continuous at
  R_3 (relative 1e-9) and equals X at turnaround when t > 0 (relative 1e-6); with R_3 set to infinity the B6 field
  equals RB2's gB exactly at 50 radii; with Q = 1 the orbit code returns RB2's pericentres exactly (part of KA0).
- **KA3, SI hand checks (printed, by an independent line of arithmetic in SI):** the MW and M31 host M_b from
  V_c^4 / (G a0); one host Jacobi radius and one Q-scaled mass; R_3 / R_fold ratio near 0.535 (FORM6's statement).
- **Wrong twin** (MUTATE, outputs `_MUTATE`): R_fold in place of R_3. KA1 must fail, and the twin prints no word.

## 6. Labels, statistics and words

- RB2's labels, per footing: the class label string of each graded class with its annotations (bracket-sensitive,
  screening-sensitive), exactly as RB2 composes it; the class labels of the reported classes (M31 others, LG field);
  every system's LOW flag and reach word; the lane label.
- Rows: 35 = MW ultra-faint and bright M31 class labels and the LOW flags / reach words of the systems in those classes
  (Cassiopeia III on alt in RB2); 36 = the LOW flags and reach words of DF2, DF4, NGC 147 and IC 1613; 37 = Coma UDGs
  and MW classical class labels and the LOW flags / reach words of systems in those classes.
- **Lane word per row and footing: LABELS UNCHANGED** if every label of the row on that footing in run ON equals RB2's;
  else **A LABEL CHANGES** with the label named. **FRAGILE** is added if any of HM, HP, DM, DP gives a different word
  from ON for that row and footing. A_ONLY, B_ONLY and C6 are reported and enter no word.
- Graded statistics and their own uncertainty, per footing: each graded class's C2 median at the primary reading
  (uncertainty: the 95 % interval's width / 3.92); Coma's main posterior median (its sd); each LOW row's residual at the
  strong edge (its s_strong; for DF2 / DF4 its e). Reported: the largest change ON minus OFF in dex beside that
  uncertainty, over ON and the four brackets, and the five systems whose per-system primary Delta moves most.
- Individual rows outside 35 to 37 (Crater II, Antlia II, Sagittarius, CVn I, the LG field, M31 others, M31 dE): changes
  reported, no word.

## 7. Priors (before any run)

- Row 35: LABELS UNCHANGED on both footings, 0.85 each; A LABEL CHANGES 0.15 (most likely through a strong-edge
  annotation or bright M31's alt margin of 0.046 dex); FRAGILE 0.10.
- Row 36: LABELS UNCHANGED on both footings, 0.95 each (DF4 needs a host about 100 times heavier; Q changes it by
  about 0.05 dex).
- Row 37: LABELS UNCHANGED on both footings, 0.95 each (Coma's host is unchanged; the classical dwarfs' r_J is far
  outside r_1/2).
- Expected: the largest change in a class median under 0.01 dex; in DF4's residual under 0.005 dex; the systems that
  move most are the very diffuse ones (Andromeda XIX, Antlia II, Bootes III, Crater II), through part (b). C6 moves the
  diffuse systems more than B6.

## 8. What I had seen before freezing

Everything in INVENTORY.md: RB2's labels and printed numbers, RB2R's and DSB1's words, RSC1's numbers, XJ1's layout at
log M_b 4 to 11.3 at z = 0 (R_3, t, X, the cap), and the rb2.json rows of six systems (their r_J / r_1/2, distances,
masses). Not computed before this freeze: Q at any satellite, any adopted-layout residual, pericentre or label.

## 9. Limits stated now

RB2's limits all carry (spherical isotropic equilibrium Plummer dwarfs, the Wolf estimator, an instantaneous tidal
cut, the hosts' conventions). Added here: the host keeps RB2's convention and takes only the rule-6 factor Q from
XJ1's point-mass host layout; part (b) uses central-value layouts per system and XJ1's R_3 extrapolated below log M_b
6.5; the screened reading takes part (a) only; the orbit potential beyond the host's turnaround radius uses Q as XJ1's
code gives it.

Kappa = 1/2 FITTED. Rule 5 and rule 6 are rules, not solutions of the action. Not a derived closure.
