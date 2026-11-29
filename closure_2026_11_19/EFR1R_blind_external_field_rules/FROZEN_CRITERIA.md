# EFR1R frozen criteria: is there any external-field rule (or simple frozen principle) that fixes row 36?

Frozen 2026-11-19 before any EFR1R script exists and before any EFR1R number is computed. BLIND re-run: nothing in
`closure_2026_11_19/` outside this folder was opened. TEST lane: adopts nothing, relabels nothing, registers nothing, edits
no scorecard row and no Gaia DR4 registration. Every rule below is a **candidate, NOT ADOPTED**. kappa = 1/2 FITTED; not
theory closed. Cold dark energy is a gravitating field component, never a particle. Footings canonical a0 = 9.3603e-11 and
alt a0 = 1.1312e-10 m/s^2, graded separately, never pooled. SI throughout (G 6.674e-11, Msun 1.989e30, pc 3.0857e16 m, the
lanes' own constants where their code is copied).

## 0. The question and the rows

Row 36 (CJ1): DF2, DF4, NGC 147, IC 1613 sit below form B (B = the isolated law with a tidal cut, no external field effect).
A rule "works" only if it lifts row 36 while keeping row 35 (MW ultra-faints, bright M31 dwarfs), row 37 (Coma UDGs, MW
classical dwarfs) and row 38 (the Gaia DR4 wide-binary prediction).

## 1. What the action forces (derivation, stated before any number; checked numerically in KA6)

PAPER68's action (eq. S) has, in its static limit with zero residual, the field equation
div[mu(|grad psi|/a0) grad psi] + mu_K^2 psi = 4 pi G rho_b, mu(x) = x/(1+x), phi = psi (plus the L* screen of v3s).
1. This is AQUAL in the TOTAL potential. For a subsystem inside a host whose field is nearly uniform across it,
   psi = psi_host + psi_int and mu depends on |g_host + g_int|. The internal field cannot be separated from the host's:
   **the static limit forces an external field effect** (Bekenstein-Milgrom). Where |g_host| >> |g_int| the subsystem is
   quasi-Newtonian with G_eff ~ G / mu(g_e/a0) (times an anisotropy factor); where |g_host| << |g_int| it is the isolated
   law. There is no free constant in it: its strength is set by the actual host field e = |g_host| / a0 alone.
2. The same action's khronon dust obeys Dv_tau/Dt = -grad phi + grad Xi. A static host has Xi = Phi + C (PAPER68 section
   "What fails"), so held dust has no weight across a hosted system: in the dust reading **hosted dwarfs are Newtonian**.
3. Form B departs from both: its rule 5 ("a body that brought no charge has no halo, and real mass feels no external
   field effect") treats the dwarf's cold component as real mass it brought. That is NOT a consequence of the static
   limit; it is a choice outside it. So within the action, the only forced rules are (1) and (2); any rule that switches
   the external field on for some dwarfs and off for others is not forced by the action.
4. The external field can only LOWER a dwarf's predicted field toward Newton (mu <= 1 everywhere, and the isolated law is
   the zero-field limit). So for any row, Newton on its own baryons is the floor of every external-field rule.
5. Wide binaries (row 38): the governing DR4 prediction (CQ2 / the 11-05 D2 rows) is the screened one: inside L* (21.7 /
   22.9 pc) a 30 kAU binary is Newtonian to 4.5e-5 / 4.0e-5. A rule leaves row 38 unchanged unless it removes the screen
   or adds a boost. Every rule below only lowers boosts or acts on hosted dwarfs, galaxies or their charge, and keeps the
   screen, so each is checked structurally against this (section 5) and none is expected to move row 38.

## 2. The rules (all FROZEN now; all candidate, NOT ADOPTED)

Common: "R1 reading" = the record's static external-field law: v3 (AQUAL simple-mu, L* floor screen), the host's actual
field, no tidal cut. dSphs: X1's committed `emb_floor` tables at X1's x_e (E_mid host masses MW 6e10, M31 1e11, under the
law); Coma UDGs: S1's estimator through RB2's copied solver at x_e = g_beta(d_mean)/a0 (RB2's M1); DF2 / DF4: the copied
D10 solver (rb2_d10_copy.py) at x_e = the law field of NGC 1052's 1e11 Msun at the projected distance, L* floor, field
read at r_1/2 = 1.30477 a (U1's geometry). "Newton" = the dwarf's own baryons, no cold component.

| id | rule | where it comes from |
|---|---|---|
| R0 | form B as frozen (RB2: isolated law, tidal cut at r_J, k = 3, primary distances) | baseline |
| R1 | the R1 reading everywhere (external field on for every hosted system) | forced by the static limit, item 1 |
| R2 | hosted systems Newtonian; field dwarfs the isolated law | forced by the static dust identity Xi = Phi + C, item 2 |
| R3 | host-field threshold: R1 reading iff e >= e_c, else R0; primary e_c = 0.1 | simple principle |
| R4 | field / internal ratio: R1 reading iff e >= g_int, else R0; g_int = the isolated law at r_1/2 (a0 units, central values) | the quasi-Newtonian criterion of item 1 |
| R5 | crossing speed (rule 6 carried to hosts): a satellite of a host whose v_L = (10 G 6.41 M_b H0)^(1/3) (clusters: their hydrostatic total mass, v_L = (10 G M H0)^(1/3)) exceeds v*(0) = 668.5 / 807.9 km/s is Newtonian (its charge belongs to the host's reference layout); else R0. Its dwarf-own variant (the dwarf's v_L > v*) is reported: it touches no dwarf | JNT2 rule 6 |
| R6 | maximal tides: R0's cut, k = 3, at RB2's strong-edge distance, with host mass inside d = max(V_c^2 d / G, 60.5 M_b,host) (the host's whole PD1 charge share as a point mass; MW 6e10, M31 1e11, NGC 1052 1e11); Coma: its beta model unchanged | tidal-radius-limited, most generous the record allows |
| R7 | formation origin (THEORY rule 5, "a body that brought no charge has no halo"): systems with a published collision / tidal-debris origin are Newtonian; frozen flag set = {DF2, DF4} (van Dokkum et al. 2022 trail, PROVISIONAL, from memory, not on disk); every other row R0 | non-EFE charge-origin rule |
| R8 | stellar-mass charge threshold: catalogue M* >= 1e8 Msun -> Newton; else R0 | non-EFE simple principle |
| R9 | lost-gas counting (DG1): baryons raised by the lost gas | reported structurally only: it raises every prediction, so it can only push row 36 further down |

Threshold scans (reported, not graded): R3 over e_c, R4 over the ratio, R8 over the M* threshold. For R3 and R4 the
frozen bracket argument decides every value at once: each object is graded under R0 and under R1; a threshold rule gives
each object one of the two, so an object LOW under both is LOW for every threshold. Also reported: for NGC 147 and IC 1613,
the actual external field e (a0 units, L* = 0 and floor, central values) that would end LOW, found by a solver scan.

## 3. Estimators and statistics (the record's own; code copied, not imported)

- **dSph rows (NGC 147, IC 1613, all classes):** RB2's copy of X1's loader and build (seed 20261031, same call order),
  Wolf E-W at r_1/2, Delta = log10(g_obs / g_pred) per draw; per system median and sd over the 2,000 draws.
  Rules act per draw: R0 / R6 / Newton exactly; R1 through X1's `emb_floor` table interpolation (X1's pred_draws).
- **DF2 / DF4:** RB2's copy of U1's inputs and geometry, E = 2 ln(sigma_obs / sigma_pred), u by U1's rule.
- **Coma UDGs:** RB2's copy of S1's estimator and SE2's post_udg, main widths with the knob widths re-derived for the rule
  by S1's / SE2's recipe (RB2's convention).
- **Budget (DSB1):** DSB1's amended primary reading (run_class, N 4,000, seed_of(cls, f, "prim"), frozen budget T1-T18,
  censored rows drawn on [0, UL]) through a verbatim copy of dsb1.py's definitions with one hook at the prediction line.
  Inside the budget a rule acts on dSphs exactly per draw for R0 / R2 / R5 / R6 / R7 / R8 (Newton or a cut), and as a
  per-system central offset log10(g_R1 / g_iso) for the R1 reading (X1 tables at central values; censored rows not in
  X1's tables use their class median offset; disclosed). Coma inside the budget: per-galaxy central offset
  log10(g_rule / g_B) applied to every draw.

## 4. Grading lines (per rule, per footing)

- **Row 36, per object LOW** (RB2's line with the rule's prediction in place of the isolated law):
  dSph: Delta_rule + 2 s < 0, s = hypot(sd, 0.15 k), k = d log10 g_rule / d log10 M_b at central values (numerical);
  DF2 / DF4: E_rule + 2u < 0. **Row 36 FIXED** iff none of the four is LOW; else NOT FIXED (count printed).
- **Row 35 KEPT** iff, under DSB1's budget, neither MW ultra-faint nor bright M31 reads FAILS (HIGH or LOW). RB2's
  measurement-only statistic (XF1 C2) is reported beside it.
- **Row 37 KEPT** iff Coma UDGs (SE2 posterior, main, re-derived widths) and MW classical (C2) read CONSISTENT (95 %
  interval contains 0) AND neither reads FAILS under DSB1's budget.
- **Row 38 UNCHANGED** iff the rule keeps the screen and adds no boost (structural, section 1 item 5).
- **Rule word, per footing:** WORKS iff 36 FIXED, 35 KEPT, 37 KEPT, 38 UNCHANGED; else FAILS (naming the rows).
  Across footings: WORKS only if WORKS on both.
- **Controls (reported, attached to the word as "BREAKS A CONTROL: ..." but not changing it):** the LG field class
  (C2 and budget, FAILS = interval excludes 0), NGC 185 / NGC 205 LOW lines, and, for rules acting on isolated
  galaxies (R8), SPARC: each SPARC galaxy with 0.5 L[3.6] >= the threshold turned Newtonian, median log10(g_obs / g_N)
  at its last point (Upsilon_disk 0.5, Upsilon_bul 0.7, rotmod files); the control breaks if that median exceeds 0.10 dex.
- **Lane label:** A RULE WORKS (name it, still candidate, NOT ADOPTED) or **NO RULE WORKS**, with a closure statement
  saying which object no rule reaches and why.

## 5. Known answers (a failure stops grading; printed in efr1r.out)

- KA1 RB2's row-36 residuals: NGC 147 and IC 1613 per-system Delta_iso, sd, k_i, s_i, LOW equal rb2.json to 1e-9;
  DF2 / DF4 E_iso, u equal rb2.json to 1e-9 (RB2: 0.743 / 0.781 and 0.943 / 0.981 dex below).
- KA2 DSB1's row-35 budget: UFD +0.572 [-0.043, +1.173] / +0.542 [-0.087, +1.127]; bright M31 +0.171 [-0.245, +0.609] /
  +0.134 [-0.271, +0.547]: medians and ends equal dsb1_amended.json to 1e-9.
- KA3 RB2's class C2 (prim) for MW classical, MW ultra-faint, bright M31 and Coma main posterior equal rb2.json to 1e-9.
- KA4 R1 reproduces RB2's M1 (law with the external field): MW classical +0.3563 / +0.3207, bright M31 +0.6326 /
  +0.6002, Coma main +1.1203 / +1.0755, to 1e-4.
- KA5 Newton for every dSph row equals X1's Delta[Newton] to 1e-9.
- KA6 the copied solver: x_e -> 0 (1e-8) returns the isolated law at r_1/2 to 2e-3 for DF2's y; at x_e = 10 the field
  is within 10 % of g_N / mu(x_e) (quasi-Newtonian limit, item 1).

## 6. MUTATE (separate outputs efr1r_MUTATE.out / .json)

- MU1 oracle (per-object, NOT a rule): Newton for the four row-36 objects by name, R0 elsewhere. Bites iff it reads
  36 FIXED, 35 KEPT, 37 KEPT on both footings (the machinery can say yes).
- MU2 identity: R3 with e_c = 1e9 returns R0's row-36 and class numbers exactly; with e_c = 0 it returns R1's exactly.
- MU3 planted lift: the four row-36 dispersions times 2.5 under R0 -> row 36 must read FIXED (bites iff FIXED).

## 7. What was seen before this freeze (not blind to these)

Read: CJ1 rows 30, 31-38 text; RB2 RESULT, FROZEN_CRITERIA and code; RB2R RESULT_BLIND; DSB1 RESULT_BLIND_AMENDED and
code (run_class, central_dsph, label_of, seed_of); EFC1 RESULT; JNT2 RESULT head; THEORY_ASSEMBLED section 1; PAPER68
action, static limit and "What fails"; DR4MAP rows P0-P8, S1-S11 (CQ2 governing). Numbers seen: X1's per-system Newton,
iso and AQUAL+EFE (L* 0) Deltas, x_e, y for every LVD row (e.g. NGC 147 Newton -0.17, iso -0.56, EFE -0.56, x_e 0.118;
IC 1613 +0.21, -0.54, -0.54, x_e 0.013; UFD EFE values mostly +0.6 to +2.4); Coma UDG masses (admitted 5.0e7-2.47e8;
three >= 1e8: 2.47e8, 1.37e8, 1.33e8); U1's DF2 / DF4 iso E. Not computed before this freeze: any rule's number, any
DF2 / DF4 external-field number, any budget under any rule, any SPARC number.

**Hand estimate (frozen):** R1 lifts DF2 out of LOW 0.6, DF4 0.5; R1 leaves NGC 147 and IC 1613 LOW 0.95; R1 breaks rows
35 and 37 0.9; R2 breaks row 35 0.95 and leaves IC 1613 LOW 1.0; R3 / R4 leave NGC 147 and IC 1613 LOW for every threshold
0.95; R5, R6 leave row 36 NOT FIXED 0.9; R7 fixes DF2 / DF4 only 0.9; R8 at 1e8 fixes row 36 0.8, keeps row 35 0.9,
Coma CONSISTENT 0.5, breaks SPARC 0.95. Lane: NO RULE WORKS 0.85.

## 8. Limits stated now

Spherical, isotropic, equilibrium Plummer dwarfs; Wolf estimator; Upsilon_V 2; no gas term (as the record). Host
fields by the lanes' conventions (flat V_c hosts, MHOST, Coma's beta model, NGC 1052's baryons under the law). The R1
reading inside the budget is a central offset (section 3). The R7 flag is a literature claim not on disk. Single
process, < 4 GB.

Outputs: efr1r_rb2_base.py and efr1r_dsb1_base.py (verbatim copies of the definitions of rb2.py and dsb1.py, each with
a provenance header and, in the DSB1 copy, one marked hook line), rb2_d10_copy.py (verbatim), efr1r.py, efr1r.out,
efr1r.json, efr1r_MUTATE.out, efr1r_MUTATE.json, RESULT_BLIND.md. Any change after this freeze goes in AMENDMENT_A#.md,
labelled post hoc.

kappa = 1/2 FITTED; not theory closed. Every rule here is a candidate, NOT ADOPTED.
