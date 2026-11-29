# JNC1 FROZEN CRITERIA: which junction does the adopted action select?

2026-11-21, written before any script of this lane exists and before any number of this lane is computed. Scratch
TEST lane, untracked (commit freeze until Gaia DR4); nothing is committed or pushed. A theory screen on the record's
existing layouts; adopts nothing, relabels nothing. Cold dark energy is a gravitating field component, never a
particle. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (1.1312e-10 m/s^2) are graded separately, never pooled.
kappa = 1/2 FITTED.

## 0. What was read before this freeze (no new number)

CSK1 and RRG1 RESULT.md (2026-11-21); the three junction codes (below); EQUATIONS_IN_ORDER.md; THEORY_ASSEMBLED
2026-11-10; QX17 RESULT.md (E3 current, static row); PAY2 RESULT.md; FBC1 RESULT.md; CSD1 RESULT.md part 1; LFS1
RESULT.md items 1-4; the Codex `JUNCTION_THEOREM.md`, `TRANSPORT_PATH.md`, `REVIEW.md` (its 7,110-profile counts);
BJ1 RESULT.md including its flux-level note; XJ1 RESULT.md (s, t ranges); FZS1 RESULT.md and `fzs1_hm.out`.

## 1. Charge accounting of each junction, read from the code (no judgement)

Notation (FRZ1's halo model, all three lanes): C_B(r) = M_B - Bar, the law's enclosed cold charge (FRZ1 mode "B",
`closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_hm.py:100-105`: the law's phantom capped at the share,
plus a remainder rem r / R_s when the cap is not reached inside r_ta); C_R(r) = M_R - Bar, the gathered reference
(mode "Rb", frz1_hm.py:102-103, NFW-shaped); C_tot = C_R(r_ta) = C_B(r_ta) (BJ1 FROZEN_CRITERIA.md:36); the grid ends at
r_ta (frz1_hm.py:93, 99). All three keep the reference for haloes above v*.

- **FZS1, rescaled** (`closure_2026_11_10/FZS1_forest_settled_radius/fzs1_hm.py:68-79`; same algebra in
  `closure_2026_11_14/FWN1R_blind_split_f_ceiling/fwn1r_lib.py:49-66`): C = s C_B for r <= R_set, C = C_R beyond,
  s = C_R(R_set) / C_B(R_set). Enclosed charge equals the reference at every r >= R_set, so also at R_zv (if
  R_zv >= R_set) and at r_ta. No charge crosses R_set relative to the reference; inside, the law's shape is kept and its
  amplitude multiplied by s. Total conserved: yes.
- **XJ1, exact** (`closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_lib2.py:59-78`): C = C_B for
  r <= R_set (unscaled), C = C_B(R_set) + t [C_R(r) - C_R(R_set)] beyond, t = [C_tot - C_B(R_set)] / [C_tot -
  C_R(R_set)] (line 76). Enclosed charge equals the reference only at r_ta. The extra charge C_B(R_set) - C_R(R_set)
  inside R_set (positive at low mass, s < 1; negative at high mass, s > 1) is drawn from (or deposited into) the whole
  shell R_set < r < r_ta, in proportion to the reference's increments. Total conserved: yes, at r_ta only.
- **BJ1, charge budget** (`closure_2026_11_14/BJ1_charge_budget_junction/bj1_lib.py:69-109`): Q_k = C_R(R_k).
  "under" (C_B(R_k) >= Q_k, lines 79-86): law unscaled inside R_set <= R_k with C_B(R_set) = Q_k, C = Q_k flat
  (no cold charge) on R_set < r < R_k, C_R beyond R_k. Enclosed charge equals the reference at every r >= R_k.
  "over" (C_B(R_k) < Q_k, lines 87-96): law unscaled out to the equal-charge radius R_set > R_k (C_B = C_R there, or
  r_ta), C_R beyond (line 101). Here the charge inside R_k is C_B(R_k) < Q_k: read from line 101 the over branch moves
  Q_k - C_B(R_k) OUT across R_k, into R_k < r < R_set, so the criteria line "the charge inside the capture surface is
  conserved identically" (BJ1 FROZEN_CRITERIA.md:49-50) and `BJ1.lean` `no_charge_crosses` (hypothesis CBset = Q)
  hold for the under branch only; in the over branch the conserved surface is R_set. Total conserved: yes.

So, from the code, all three conserve the total gathered charge inside r_ta. They differ in where the charge
difference between the law and the reference is drawn from, and FZS1 alone alters the law's amplitude inside.

## 2. What the action imposes (the tests)

- **T1, the conserved current, global** (QX17 E3, `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md:61-64`;
  THEORY_ASSEMBLED line 2 and rule 5; section 4 item 4). A junction passes T1 on a row if: (a) |C(r_ta) / C_R(r_ta) - 1|
  <= 1e-9; (b) no negative cold density: the smallest grid step of C >= -1e-9 C_tot; (c) no surface charge: at each
  junction radius the outer formula's limit equals the inner value to 1e-9 C_tot.
- **T2, the static balance** (EQUATIONS_IN_ORDER.md:58 and 80, static limit and `QX1.lawS_unique`; QX17 RESULT.md:108;
  CSD1 RESULT.md:90-93, "the static balance of FLD1's equation is the law"). In a standing region containing the centre,
  the field and so the enclosed charge are the law's, uniquely, at every radius. T2a: C = C_B (max relative residual
  <= 1e-3) at every node r <= R_stand, the junction's own declared standing region (FZS1: R_set; XJ1: R_set = R_k;
  BJ1: R_set). T2c (beyond the standing region): the field is the Gauss field of the enclosed charge (PAY2 RESULT.md:13-17);
  all three compute M = Bar + C and g = G M / r^2, so T2c holds by construction; not a discriminant.
- **T2k, the caustic rule's standing region** (reported as a second column): the standing region is r <= R_k (the rule
  CSK1 screens). C = C_B at every node r <= R_k, same tolerance.
- **T3, interface conditions of the field equations.** (a) No sheet: T1(c). (b) The normal-current condition
  [J^r] - Rdot [J^t] = 0 with the full current (JUNCTION_THEOREM.md, "Conserved-current theorem"; CSD1 P1b), which needs
  the exterior velocity, the front speed, and lambda, P at the interface. (c) LFS1 item 4 (LFS1 RESULT.md:78-80): a
  standing region whose edge lies in falling clock has zero polarization charge in total. None of the three codes
  carries velocities, a front history or the polarization field. **T3 is therefore NOT EVALUABLE for every junction;
  this is fixed here, before numbers.** Reported only, as diagnostics: one-sided densities at the junction radius and
  the advective sign 1 - N_in / N_out (an outward-growing front with a standing interior needs outflow where it is
  negative), and for BJ1's under branch the empty shell (N_out = 0 at R_set: a growing R_set needs a surface reservoir).
- **U, uniqueness.** A hybrid layout H (defined frozen here, step 3 of the brief): law unscaled for r <= R_k; for
  R_k < r <= R_h, C = C_B(R_k) + t_h [C_R(r) - C_R(R_k)], t_h = [C_R(R_h) - C_B(R_k)] / [C_R(R_h) - C_R(R_k)]; C_R
  beyond R_h; R_h = R_zv (FLD1's column 3, capped at r_ta) if t_h >= 0 and R_zv > R_k, else R_h = r_ta (H = XJ1 on that
  row). If H passes T1 and T2a on every row of a footing, the action's tests do not single out a draw choice; no
  junction can then be SELECTED on that footing.

Grid: z in {0, 0.3, 2.2, 3.0, 4.4}, k in {2, 3}, every FRZ1 halo below v*(z) (X.vstar) outside regime "L"; R_k from
XJ1's shell runs (XL.rsurf_com, columns 6, 7), capped at r_ta as each lane caps it. FZS1 is evaluated with R_set = R_k
(the radius at which the caustic rule's H9 edge would place it) and, for KA4 only, at R_fold.

## 3. Words

Per junction and footing (primary, the junction's own terms):
- **EXCLUDED BY T1** if T1 fails on any row; else **EXCLUDED BY T2** if T2a fails on any row.
- **SELECTED BY THE ACTION** if it passes T1 and T2a, T3 is evaluated and passes, and U shows no other layout passes.
- **ALLOWED** if it passes T1, T2a and an evaluated T3, but U does not single it out.
- **NOT DECIDED (missing: ...)** if it passes T1 and T2a and T3 is not evaluable; the missing items are named.
Second column, as the caustic rule's junction: the same, with T2k in place of T2a ("EXCLUDED BY T2k").

Lane word (primary column, per footing): **ONE JUNCTION SELECTED** if exactly one is SELECTED; **SEVERAL ALLOWED** if two
or more are ALLOWED and none SELECTED; **NONE ALLOWED** if all three are EXCLUDED; otherwise **NOT DECIDABLE FROM THE
ACTION**.

## 4. Known answers (all must pass before any word is read)

- KA1 (FZS1): `fzs1_hm.out` line 6, canonical z 2.2, halo nearest M 1e11 / 1e12: R_set (f 1) = 0.0545 / 0.1209 Mpc/h
  comoving, R_set / r_ta 0.114 / 0.115 (+-0.00006 / +-0.0006).
- KA2 (XJ1): `xj1_ka_tables3.out` line 1, canonical z 2.2, Ec3: 151 haloes below v*, t range [0.9237840662303783,
  1.0384520171664742], s range [0.5185247701584951, 1.6984448000370123] (relative 1e-9).
- KA3 (BJ1): `bj1_ka_tables.out`, alt z 4.4 B3: under 96 / over 12; D_k 0.486-1.101; R_set / R_k over 27.819-34.919
  (counts exact; numbers +-0.0006).
- KA4 (implementation): this lane's FZS1 formula at R_set = R_fold equals `fwn1r_lib.split_fn(f = 1)` node by node
  (relative 1e-12), canonical and alt, z 2.2.

## 5. MUTATE twins (separate outputs)

- MU1: T2a's tolerance set to infinity (the static balance dropped). Must change FZS1's word from EXCLUDED BY T2 (if that
  is the main word) to NOT DECIDED.
- MU2: T1's reference total multiplied by 1.01. Every junction must become EXCLUDED BY T1 and the lane word NONE ALLOWED.

## 6. Expectations (stated before numbers)

FZS1 EXCLUDED BY T2 (90 %); XJ1 NOT DECIDED (85 %); BJ1 NOT DECIDED on its own terms (80 %) and EXCLUDED BY T2k as the
caustic rule's junction (90 %, the empty shell); H passes T1 and T2a (85 %); lane word NOT DECIDABLE FROM THE ACTION on
both footings (80 %). Heavy run: none expected to decide the action question; a forest run could only show whether the
forest verdict depends on the draw choice, which BJ1 against XJ1 already shows on the record (both conserve the total).

## 7. Compute

Light only: nice -n 19, python3 -I -B, single thread, FRZ1 halo-model profiles (no boxes, no forest). Amendments go to
AMENDMENTS.md, marked POST HOC if written after numbers. This file is never edited after hashing.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
