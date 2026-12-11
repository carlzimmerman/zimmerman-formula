**FXG11 verdict: no route found; G11a stays FAILS. Arm (a), the non-static cold halo: CLASS CLOSED / CLASS CLOSED (class minimum chi2 117.2 / 115.0, from 199.1 / 195.8; line 73.68). Arm (b1), hosted contamination: NO c_F / NO c_F (more contamination makes G3M worse). Arm (b2), miscentring: CANNOT RAISE. Arm (c1), nu-only law change: CANNOT MOVE. Arm (c2), lens-keyed lensing slip: DOES NOT PASS / DOES NOT PASS (best 95.3 / 91.0). Information (D1, post hoc): with a free profile per mass bin the infall budget passes G11a at beta = 1.0 (59.4 / 57.3) but not at the frozen beta = 0.296 (99.2 / 97.3). The binding number is the size of the excess beyond turnaround.**

# FXG11 RESULT: routes to a G11a pass that keep the 10 passing gates (2026-12-10)

Carl's decision (2026-12-10): fix the gates; frozen data tests decide; the answer is what is certified in Lean.
- **Criteria:** `FROZEN_CRITERIA.md`, committed alone first (local baf0afb2e5).
- **Code:** `fxg11.py`, committed before its first run (local edb0476ab0).
- **Outputs:** `fxg11.out` / `fxg11.json`, log `run_main.txt`. MUTATE (c2): `fxg11_MUTATE_slip_unkeyed.*`. Information:
  `fxg11_info_d1.*`.
- **Lean:** `FXG11.lean` (built by `fxg11_make_lean.py` from `FXG11_core.lean` and `fxg11.json`), `FXG11_MUTATE.lean`.
- **Departures:** D1-D5 in `DEPARTURES.md`.

**Information only: adopts nothing, changes no gate word.** kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
Cold dark energy is a gravitating field component. No network. Every input was already on disk.

## The baseline

The harness is G11R1's (W1 = ISO1: rule 6, CENTRAL, a1 with the W10 recount, c_F 0.013, B21 data and covariance).
K0 reproduces chi2 **199.1117588282 / 195.8266541520** (rel 2e-13 / 3e-14). The model is low beyond 0.5 Mpc:
- G1M +0.185 / +0.181;
- G3M +0.273 / +0.272.

## Arm (a): the non-static cold halo

**The class.** SHELL1 reads the record's equations as allowing no static cold charge over most of a group's
formed halo, with inward free fall as the only transport. So the time-averaged cold layout is the rule-6 layout
moved inward, plus whatever external excess falls in. The frozen class A(beta) is every r_ta-scaled layout with
three properties:
- the enclosed change u(r) >= 0 everywhere (inward-only transport, positive infall excess);
- the density stays non-negative in all four bins;
- nothing changes inside 0.12 r_ta, which holds R_set for every bin (0.074 r_ta), so rule 6 and SPARC are untouched.

The infall excess beyond r_ta is capped by the spherical-collapse value for a point seed in EdS:

  beta = (9 pi^2/16) (3/5)(3 pi/4)^(2/3) / (9 pi^2/16 - 1) - 1 = **0.2958**.

Lean `beta_bounds` proves 0.29 < beta < 0.30 from Mathlib's pi bounds. Light reads cold plus baryons, so the budget
is (1 + 1/5.41) beta = 0.3505 X.

**Grade.** The model is linear in u (rel 8e-13), so the class minimum is a convex quadratic programme.

| class (canonical / alt) | class min chi2 | G300 | G1M | G3M | G11c proxy A | word |
|---|---|---|---|---|---|---|
| **A(0.2958), frozen primary** | **117.21 / 115.03** | +0.002 / -0.001 | +0.042 (2.0 s) / +0.041 (2.0 s) | +0.137 (3.7 s) / +0.137 (3.7 s) | 1.088 / 1.004 | **CLASS CLOSED / CLASS CLOSED** |
| A(1.0), bracket | 82.56 / 80.25 | +0.002 / -0.002 | +0.019 / +0.018 | -0.019 / -0.019 | 1.088 / 1.004 | (in no word: every group inside 2 s, chi2 above the line) |
| A(inf), bracket | 74.03 / **71.76** | +0.001 / -0.002 | +0.016 / +0.015 | -0.027 / -0.027 | 1.092 / 1.008 | (in no word: alt passes, but with u = 11.3 X beyond r_ta, about 11 times the region's cosmic charge, which breaks G14) |
| MUTATE: any sign, no density, no budget | 72.43 / 70.17 | | | | | BITES (the minimum falls) |

- **What the frozen minimiser does.** It spends the whole infall budget inside r_ta: +0.44 X at 0.12-0.6 r_ta, a small
  dip at 0.6-0.8 r_ta, and nothing added beyond r_ta. It closes G300 and nearly closes G1M (2.0 s). G3M stays
  3.7 s short.
- **The class floor is not the budget alone.** With an unlimited budget (A(inf)) the canonical class still sits at
  74.03, above the line, and needs about 11 X beyond r_ta to get there.
- **G13a, beside** (it FAILS today, so it is not a keep-gate; D4). The frozen minimiser, carried to the clusters at
  their own r_ta, moves the outer shear by +80 % / +75 % (+27 % / +25 % is needed).
  - Z_out: +4.41 -> **-2.68** canonical, +4.07 -> **-2.20** alt, an overshoot.
  - Z_mid: +2.16 / +2.53.
  - So the r_ta-scaled infall family reaches G13a's outer band with room to spare. That differs from G11R1's
    M_b-scaled shells, because this class is scaled to the region's charge X.

**Information (D1, post hoc, in no word): a free profile per mass bin.** This allows mass-dependent accretion
histories.

| per-bin class | chi2 (canonical / alt) | G1M | G3M | passes? |
|---|---|---|---|---|
| beta 0.2958 | 99.17 / 97.27 | +0.044 (2.1 s) / +0.043 (2.0 s) | +0.133 (3.6 s) / +0.133 (3.6 s) | no |
| beta 1.0 | **59.35 / 57.32** | +0.022 / +0.021 | +0.005 / +0.004 | **yes, every group, p 0.13 / 0.17** |

The bin dependence (the anti-hierarchy) is absorbed once each bin's region keeps its own history. What then binds
is the size of the excess beyond turnaround:
- it must reach about the region's own mass (beta about 1);
- the point-seed collapse value is 0.296;
- the smallest passing beta between the two was not computed.

## Arm (b): the grader and data side

- **(b1) Hosted contamination: NO c_F / NO c_F.** c_F was scanned over [0, 0.5] in steps of 0.001; none passes.
  - In the record's host model (3 x the lens mass at 0.68 R_h), more contamination lowers the model at 1.3-2.7 Mpc:
    G3M +0.273 at 0.013 -> +0.312 at 0.2.
  - The chi2 minimum is 198.43 / 195.14, at c_F = 0.
  - KRR1's bracket 0.005-0.024 moves chi2 by under 1.
- **(b2) Miscentring: CANNOT RAISE.** Lean `esd_offset_free`: once the lens mass lies inside the circle, the ESD at R
  is M / (pi R^2), whatever the offset (the classical lensing identity enters as hypotheses, D2). Two consequences:
  - for R >= r_ta + d the offset changes nothing;
  - inside, it only lowers the model.

  The deficit is positive (model low), so miscentring cannot supply it.
- **(b3)** GPC1's ledger (covariance, Eddington, hot CGM, isolation, photo-z, Sigma_crit, boost, m, IA, M* level) is
  not re-graded. None of those passes.

## Arm (c): a law variation at group scale

- **(c1) nu-only: CANNOT MOVE.** Lean `layout_law_local` and `layout_total`: rule 6's layout (mode 1, the record's
  exact junction) depends on the law's phantom mass only on [0, x_set]. Two laws that agree there give the same layout
  everywhere, and the total at x_ta is X whatever the law. So a change of nu(y) confined below the y the law sees
  inside x_set leaves every G11a radius unchanged. That y is y = 1/x_set^2, about 0.0095 here; R_set is 51-105 kpc,
  inside the first graded radius beyond G100's inner edge. Beyond r_ta the ESD fixes the total, and the total is the
  cosmic share X, not nu. Only the budget (X, 5.41, kappa) or the layout rule can move G11a.
- **(c2) Lens-keyed lensing slip: DOES NOT PASS / DOES NOT PASS.** M_L = M (1 + eps S(y/y_c)), S = 1/(1 + u^2), with
  y the body's own Newtonian y. Dynamics is untouched, so G10a, G2 and G10c are unchanged exactly.

  | y_c | eps (least squares) | chi2 canonical | chi2 alt | G1M canonical | G3M canonical | G11c proxy A |
  |---|---|---|---|---|---|---|
  | 1e-5 | 14.8 / 12.8 | 183.93 | 174.48 | +0.185 | +0.261 | 1.134 / 1.039 |
  | 3e-5 | 4.07 / 3.39 | 159.33 | 151.53 | +0.185 | +0.070 | 1.134 / 1.039 |
  | 1e-4 | 1.81 / 1.67 | 123.28 | 113.17 | +0.148 | -0.029 | 1.134 / 1.038 |
  | 3e-4 | 1.16 / 1.08 | 95.88 | 90.98 | +0.049 (2.4 s) | -0.033 | 1.117 / 1.018 |
  | 1e-3 | 0.73 / 0.67 | 95.34 | 96.84 | -0.007 | +0.039 | 1.052 / 0.953 |

  - No eps in [0, 20] passes at any y_c.
  - A slip keyed to y cannot follow the bin dependence. At fixed R, low-mass lenses sit at lower y and get more slip,
    and G1M asks for exactly that. But G3M rises with bin.
  - CMB lensing and G13a are NOT EVALUABLE for this family (the keyed variable is not defined for linear modes).

## What this leaves (the one open number)

The record's G11a deficit is a mass deficit beyond about 0.5 r_ta, and it differs by mass bin. Three ways to supply it
are now ruled out:
- the data side (b1, b2, GPC1);
- the law's shape (c1, c2);
- any static layout (record).

The non-static cold halo closes G11a if each region's excess beyond turnaround is about its own mass and depends on
the region's history (D1). The point-seed collapse value is 0.296. What sets that excess is the seed profile:
- a shallower seed (Bertschinger eps < 1) gives an excess that grows with radius;
- that growing excess is the two-halo term by another name.

So the next lane is forced, not chosen. It must derive the excess beyond r_ta (the seed slope) from action (A)'s cold
sector on the record's background, without double counting the a1 neighbours, and grade it on G11a, G13a (which this
family overshoots at beta 0.296) and G14.

## Controls

| control | result |
|---|---|
| K0 (every arm) | 199.1117588282 / 195.8266541520, rel 2e-13 / 3e-14: PASS |
| linearity, shells / slip | 7.9e-13 / 5.4e-13 (canonical), 6.5e-13 (alt slip): PASS |
| K1 (a) planted u* = 0.15 beyond r_ta | chi2 1e-27, max dev 1e-14 / 1e-15: PASS |
| K1 (c2) planted eps = 1 at y_c 1e-4 | recovered 1.0 (1e-6 line): PASS |
| R_set inside the first edge | 0.074 r_ta in every bin, both footings: PASS |
| MUTATE (a), constraints dropped | 117.2 -> 72.4 / 115.0 -> 70.2: BITES |
| MUTATE (c2), unkeyed slip (S = 1) | eps_ls 0.213 / 0.158, chi2 155.08 / 169.37 at every y_c (keyed: 91.0-183.9, y_c-dependent); inner groups go 2-3 s low: BITES |
| Lean `FXG11.lean` | exit 0; beta_bounds, esd_offset_free, layout_law_local, layout_total use [propext, Classical.choice, Quot.sound]; words by `decide`, no axioms; zero sorry; peak RSS 2.40 GB |
| Lean `FXG11_MUTATE.lean` (arm (a) canonical pass flag flipped) | exit 1 (`a_word_canonical` fails): BITES |
| Machine | main run 625 s, peak RSS about 1.7 GB; nice 15, one thread, no network |

## A1 (addendum): the own-halo ceiling, the per-bin charge the data demand, and what scales that way

- **Criteria:** `AMENDMENT_A1_CRITERIA.md`, committed alone first.
- **Code:** `fxg11_a1.py`; outputs `fxg11_a1.out` / `fxg11_a1.json`, log `run_a1.txt` (D6).
- **Where the question came from:** a sibling session's reading of an untrusted DeepSeek check. It was re-derived here
  on this harness.
- **How arm (a) differs from DeepSeek FREECOLD.** FREECOLD (uncommitted, untrusted, not re-run here, none of its
  numbers used) grades an NFW cold halo with the law off in groups. Arm (a) keeps the record's rule-6 layout (the law
  on inside R_set) and grades a whole class of inward-only redistributions plus a bounded infall excess as a convex
  programme.

**V1: CEILING HOLDS / CEILING HOLDS.**
- Lean `esd_le_point` (ESD <= M_tot/(pi R^2) when the projected mass is at most the total and Sigma >= 0) and
  `esd_eq_point_iff` (equality iff all the mass is inside R and Sigma(R) = 0).
- On the harness, beyond 1.2 r_ta the median lens's own rule-6 ESD equals the point-mass ESD of (1 + X) M_b to
  1.3e-4 in every bin and both footings. Lean `v1_*` checks the frozen band [0.999, 1.001].
- The stack's base component reads 1.0000 at 1.41-2.60 Mpc in bins 1-3, and 0.957 at 1.41 Mpc in bin 4 (r_ta =
  1.41 Mpc).
- Against X M_b alone (without the baryons) the ratio is 1.017.
- MUTATE (point mass x 0.9): CEILING FAILS (bites).

So no cold layout that keeps the region charge X can raise a lens's own ESD at R >= 1.2 r_ta. Only three things can:
- more gravitating charge;
- a lensing response beyond the mass;
- a different neighbour or host accounting.

Inside r_ta the ceiling does not bind. That is where arm (a)'s redistribution acts: G1M goes from +0.185 to +0.042.

**V2: the extra charge the data demand.** A point-like extra charge q_b X M_b in 0.8-1.0 r_ta, per bin, q >= 0
(the free-sign fit gives the same q):

| | bin 1 | bin 2 | bin 3 | bin 4 |
|---|---|---|---|---|
| q_b (canonical) | 2.01 | 0.80 | 0.74 | 0.68 |
| extra charge [M_b] | 119.6 | 47.6 | 44.0 | 40.2 |
| (1 + q_b) | 3.01 | 1.80 | 1.74 | 1.68 |

- The demand falls with mass: d log(1 + q) / d log M_b = **-0.279** on both footings (alt q 2.01 / 0.80 / 0.74 / 0.68).
- **This alone does not pass.** chi2 167.8 / 164.4. G3M improves to +0.070, but G1M stays at +0.189 / +0.186. The
  0.5-1.1 Mpc deficit lies inside r_ta for bins 2-4 (r_ta 1.0-1.4 Mpc), so a charge at r_ta cannot reach it.
- G11a needs both pieces:
  - more charge beyond r_ta, falling with mass (V2);
  - charge moved inward inside r_ta (arm (a)).

**V3: which derived quantity scales that way.**

| candidate (canonical) | bin 1 | bin 2 | bin 3 | bin 4 | log-slope | word |
|---|---|---|---|---|---|---|
| (i) uncapped law's charge at r_ta, Mph(x_ta)/X | 2.32 | 1.88 | 1.74 | 1.61 | -0.169 | **SAME DIRECTION** |
| (ii) x_ta = r_ta / r_M | 138 | 112 | 104 | 96 | -0.169 | DIFFERENT (value test) |
| (iii) X (the share) | 59.49 | 59.49 | 59.49 | 59.49 | 0 | DIFFERENT |

Alt (i) gives 2.55 / 2.06 / 1.91 / 1.77, also SAME DIRECTION.

The one derived quantity with the demanded trend is the law's own unscaled charge at turnaround, which rule 6's cap
replaces by X. It matches the demand within 4 % in bins 2-4 (canonical) and gives 2.32 against 3.01 in bin 1. Its
slope is -0.17 against -0.28.

This points to one forced, ungraded layout: the law unscaled out to r_ta, then flat at Mph(x_ta), not capped at X. It
raises the region's charge above the cosmic share by 1.6-2.3 times, so it must also face G14 (and G13a). It is not
graded here. GLX1's bare law (uncapped beyond r_ta too) scored 113.7 / 126.8.

## A2: Model U graded (criteria `AMENDMENT_A2_CRITERIA.md`, code `fxg11_a2.py`, output `fxg11_a2.json` / `run_a2.txt`)

Model U is the forced pointer from A1 (V3 (i)). The law holds unscaled out to r_ta, and beyond that the charge stays
flat at Mph(x_ta), with no cap at X: C_U(x) = Mph(min(x, x_ta)). No number was fitted. U + (a0) is a separate,
disclosed arm: arm (a)'s inward-only redistribution of U's own charge (beta = 0).

All controls pass:
- K0: 199.1117588282 / 195.8266541520 exact, raw W1 58.826 / 63.368, and G13a Z_out +4.4081 / +4.0737;
- linearity: 1e-13;
- MUTATE U capped at X: 192.63 / 170.86, which bites;
- MUTATE budget f = 1: E = 0.

**(1) G11a.** Chi2 on 48 points, line 73.68. Starred groups lie outside 2 sigma.

| cell | U canonical | U alt | U + (a0) canonical | U + (a0) alt |
|---|---|---|---|---|
| KRR W1 (registered) | **128.90** (G200*, G300*, G1M* +5.6 s) | **96.25** (G300*, G1M* +4.0 s) | **93.70** (G200* +2.8 s) | **79.77** (all groups inside) |
| KRR W0 | 570.91 | 652.18 | 630.07 | 719.19 |
| raw K1000 D7 W1 (44 dof) | 68.69, p 0.010 (G3M* -3.8 s) | 69.00, p 0.009 (G3M*) | 64.43, p 0.024 (G3M* -3.1 s) | 64.83, p 0.022 (G3M* -3.5 s) |
| raw K1000 D7 W0 | 297.19 | 299.10 | 292.20 | 301.87 |
| word | **FAILS** | **FAILS** | **FAILS** | **FAILS** |

U removes most of the record's G1M / G3M deficit: G1M goes from +0.185 to +0.126 (canonical) and to +0.085 (alt).
It overshoots G200 / G300, and on the raw cell it overshoots G3M (-0.18). With inward redistribution, the alt footing
has every group inside 2 sigma, but chi2 79.77 is still above the line.

**(2) Global budget** (CFG556 halo model). In the primary cell (M_ta >= bin 1's region), F_ta = 0.657, the extra
cold in the regions is E = +0.217 / +0.305 of the cosmic cold, and what lies outside is A = 0.343. The word is
**BUDGET FEASIBLE** on both footings. The field deficit is D = E/A = **0.63 / 0.89**: the field between regions
must lose 63 % / 89 % of its share of the cold. The bracket cell (grid minimum, where turnaround regions overlap,
F_ta 1.04) is INFEASIBLE; it carries no word. The rows that would see the deficit are NOT EVALUABLE here: G14's CMB
share, the growth / S8 rows and the 0.912-1.00 late window. The x_ta scaling M^(-1/6) is proved in Lean and agrees
with the RGK1 nodes to within 2 %.

**(3) G13a** (2 keys only; the overlap with FXG13 is disclosed in D7). U's cluster cold is 2.93 / 3.26 times the
record's (median).

| footing | outer / mid lift | Z_out, Z_mid at f* 0.034 | Z_out, Z_mid at f* 0.0615 | word |
|---|---|---|---|---|
| canonical | +22.0 % / +30.8 % | +2.47, +0.27 | +2.13, +0.04 | FAILS (toward) |
| alt | +34.9 % / +47.2 % | +1.15, -0.24 | +0.79, -0.49 | PASSES (2 keys) |

X-COP is NOT EVALUABLE: U multiplies the cluster charge by about 3, and it is not graded here.

**(4) G10.** For all 258 SPARC / HUD rows, x_out <= x_ta. The largest x_out / x_ta is 0.056 for SPARC and 0.064 for
the HUDs. The word is **UNCHANGED**: G10a PASSES and G10c FAILS stand.

**(5) Bin 1.** U gives 2.319 / 2.550 times X against the demanded 3.010. It is reported and not tuned.

**Overall: U EXCLUDED [G11a] and U + (a0) EXCLUDED [G11a], on both footings.** No gate word changes.

The quantity that links G11a and G13a is Mph(x_ta)/X, the law's own charge at turnaround. In one move it lifts the
groups' charge beyond r_ta and the clusters' cold.
- On the alt footing it brings G13a's two keys inside, and it brings G11a's groups inside once the inward arm is
  added. The G11a chi2 still misses the line (79.77 against 73.68).
- On the canonical footing it falls short on both gates.

Lean (`FXG11.lean`):
- the algebra behind U: `mph_bounds`, `xta_exponent` and `budget_identity`;
- the A2 words by `decide`.

`FXG11_A2_MUTATE.lean` puts U's canonical chi2 one below the line, and it must fail.

## A3: the baryon-budget law (criteria `AMENDMENT_A3_CRITERIA.md`, code `fxg11_a3.py`, output `fxg11_a3.json` / `run_a3.txt`)

**Word: FAILS on both footings, in all four arms.** G11a fails in every arm, and the budget is broken in every arm.
No gate word changes. The proposal came from outside the record and is graded, not adopted.

All controls pass:
- b = 1 reproduces 199.1117588282 / 195.8266541520 exact (A-T and A-P) and raw 58.826 / 63.368;
- the SHMR copy equals PA7's;
- QX8 G10a K0 gives 0.0541 / 0.52 and 0.0537 / 0.44;
- MUTATE b -> 1/b moves A-T from 66592 to 900 (canonical), so it bites.

**(1) Derivable?** No. Rule 5 is postulate P15. Rule 6's region identity, M_ta = (1 + 1/C) X M_b with
s = 1/(1 + C), gives C s M_ta = X M_b (Lean `rule6_share`). So rule 6 already charges each turnaround region with
5.41 times its original, cosmic-share baryons. The proposal's premise is therefore not new. The factor on top of it is
a new assumption:
- **Reading A:** Q = b Q_rule6, with b = s / f_b,obs. Lean: the charge per original baryon of the region is C b > C
  (`readingA_per_region`, `readingA_broken`).
- **Reading B:** the premise applied at the halo, Q = C s M_halo. Lean: this is below rule 6 when M_halo < M_ta
  (`readingB_below`).

**(2) f_b,obs on disk?** For KiDS and SPARC, only LCDM stellar-to-halo relations are on disk: Moster 2013 (primary)
and Behroozi 2013, as coded in PA7. They are not framework-native, and that is disclosed. For X-COP, the gas, stellar
and hydrostatic masses are on disk.

**b at the KiDS bins** (log M_b 10.22 / 10.73 / 10.96 / 11.16):

| relation | bin 1 | bin 2 | bin 3 | bin 4 |
|---|---|---|---|---|
| Moster | 3.59 | 4.32 | 8.47 | 16.93 |
| Behroozi | 4.42 | 4.50 | 7.91 | 22.40 |

b **rises** with mass, while A1's demanded charge factor (1 + q) **falls**: 3.01 / 1.80 / 1.74 / 1.68.

**(3) G11a.** KRR W1 is the registered cell, line 73.68 (canonical / alt).

| arm | KRR W1 | raw K1000 D7 W1 (line 68.71) | G10a (QX8) |
|---|---|---|---|
| A-T (b X, law local) | 66592 / 66834 (all groups -1 dex) | 172.8 / 169.5 | PASSES (unchanged) |
| A-P (profile x b) | 134200 / 147488 | 70.05 / 72.68 | FAILS (rms 0.419 / 0.456) |
| B-T (C b, law local) | 358.9 / 356.1 (G3M +3.0 s, G300 -2.7 / -3.0 s) | 98.7 / 101.8 | PASSES (unchanged) |
| B-P (profile x C b / X) | 480.3 / 509.3 | 72.2 / 76.1 | FAILS (rms 0.099 / 0.094) |

- The Behroozi brackets carry no word: A-T 143603 / 143974 and B-T 673 / 676.
- The raw cell fits a level per bin, so it absorbs most of the amplitude (its lambda falls to 0.07-0.35 in reading
  A). The registered KRR cell does not.

**(3b) SPARC.** b at Upsilon 0.5 has median 6.0 (range 2.3-71): galaxies are the most boosted, as suspected.
- **Layout P** (the boost reaches the inner phantom): G10a breaks.
- **Layout T** (the law stays local; the total only matters beyond x_set): G10a is unchanged, because every SPARC
  radius lies inside the cap.

**(4) Budget (FDP1).** Charge per original baryon of the turnaround region, against the share C = 5.41:

| reading | KiDS bins 1-4 | SPARC max | word |
|---|---|---|---|
| A | 19.4 / 23.4 / 45.8 / 91.6 | 384 | **BROKEN** |
| B | 1.76 / 2.13 / 4.17 / 8.33 | 34.9 | **BROKEN** (bin 4 and SPARC, where the LCDM halo exceeds the record's turnaround mass; D9) |

**(5) X-COP.** f_b,obs(R500) runs 0.112-0.189, so b runs 0.83-1.40 (median 1.005). The proposal's claim that b tends
to 1 holds on the median. Spread above 10 % in 6 of 12 clusters (worst ZW1215, 1.40) makes the word NOT EVALUABLE
(D10).

The boost that SHMRs give runs the wrong way with mass, and it is 2-10 times too large. Without the boost, the premise
is rule 6 itself.

Lean (`FXG11.lean`): `FXG11A3.rule6_share`, `readingA_per_region`, `readingA_broken` and `readingB_below` (standard
axioms), plus the arm words by `decide`. `FXG11_A3_MUTATE.lean` puts A-T's canonical chi2 below the line and exits 1.
