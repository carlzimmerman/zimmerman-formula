# JNC1 RESULT: which junction does the adopted action select?

2026-11-21. Scratch TEST lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed. Criteria
`FROZEN_CRITERIA.md`, sha256 22810b75fdad8f45b44eda71371f3cd2ce75caecf9b4704a16b6277578922615, frozen
2026-11-21T20:06:53Z before any script or number (`FROZEN_SHA256.txt`). No amendments. Cold dark energy is a
gravitating field component, never a particle. Footings canonical / alt, never pooled. A theory screen on the record's
own layouts, not a construction.

## 1. Words

| junction | canonical | alt | as the caustic rule's junction (standing region r <= R_k), both footings |
|---|---|---|---|
| FZS1, rescaled (s x law inside R_set) | **EXCLUDED BY T2** | **EXCLUDED BY T2** | EXCLUDED BY T2k |
| XJ1, exact (law unscaled; t x reference outside, to r_ta) | **NOT DECIDED** | **NOT DECIDED** | NOT DECIDED |
| BJ1, charge budget | **NOT DECIDED** | **NOT DECIDED** | EXCLUDED BY T2k |
| H, hybrid (frozen in criteria; XJ1 with the draw stopped at R_zv) | NOT DECIDED | NOT DECIDED | NOT DECIDED |
| **lane word** | **NOT DECIDABLE FROM THE ACTION** | **NOT DECIDABLE FROM THE ACTION** | |

Every NOT DECIDED is missing the same items:
- the interface velocity and front-speed history;
- lambda and P at the junction (T3: the normal-current condition and LFS1's neutrality);
- the delivered-charge history, which says which charge crosses R_k.

Said plainly:
- **The action excludes FZS1's rescaled junction.** Inside a standing region the static balance is the law, uniquely, so
  the halo's amplitude cannot be multiplied by s. s differs from 1 by more than 1e-3 on 1689 of 1690 rows (canonical)
  and 1784 of 1790 (alt).
- **Charge conservation does not pick between XJ1 and BJ1.** All three junctions, and the hybrid, conserve the total
  gathered charge inside r_ta to 4e-16. They differ only in where the difference between the law and the reference is
  taken from, and the action's conserved current allows any of these draws (Codex `TRANSPORT_PATH.md:25-36`).
- **What would decide is not in the action as the record has it.** The interface conditions need a flow history and
  the polarization field at the junction. None of the three codes carries them, and COL1 has no equation behind the fold.
- **For the caustic rule specifically**, FZS1 and BJ1 are both excluded: FZS1 by its rescaled interior, BJ1 by the empty
  shell inside R_k on its under rows. XJ1 and H stay open. So SRH1's H9 edge (sheet E4, built on FZS1) does not rest on a
  junction the action allows for a standing interior.

## 2. Charge accounting

The algebra is read from the code (criteria section 1). The numbers are `jnc1_summary.out`, over every halo below v*
at z 0, 0.3, 2.2, 3.0, 4.4 and k 2, 3: 1690 rows canonical and 1790 alt. "dQ(R)" is the charge inside R over the
reference's, minus 1.

| | FZS1 rescaled (`fzs1_hm.py:68-79`) | XJ1 exact (`xj1_lib2.py:59-78`) | BJ1 budget (`bj1_lib.py:69-109`) |
|---|---|---|---|
| inside the standing radius | s C_B (s = C_R / C_B at R_set; 0.31 to 1.78) | C_B | C_B inside R_set |
| total at r_ta vs reference | equal (0) | equal (4.4e-16) | equal (0) |
| dQ(R_k), canonical / alt | 0 / 0 | -0.438 to +1.996 / -0.424 to +2.233 (inward on 1180 / 1333 rows, outward on 510 / 457) | under rows 0; over rows -0.438 to -0.0002 / -0.424 to -0.0005 (outward) |
| dQ(R_zv) | 0 | -0.090 to +0.645 / -0.078 to +0.653 | under 0; over -0.396 to 0 / -0.391 to 0 |
| where the extra charge inside comes from | nowhere: the law's amplitude is cut or raised instead | the whole shell R_k to r_ta, in proportion to the reference's increments (t 0 to 1.10) | under: the shell R_set to R_k, emptied. Over: charge moves out across R_k into R_k to R_set, R_set / R_k 1.01 to 34.9 |
| surface conserved | every r >= R_set | r_ta only | under: every r >= R_k; over: every r >= R_set |

- **Surprise: BJ1's over branch moves charge outward across R_k** (up to 44 % of Q_k). BJ1's criteria
  (FROZEN_CRITERIA.md:49-50: the charge inside the capture surface "is conserved identically") and `BJ1.lean`
  `no_charge_crosses` (hypothesis CBset = Q) describe the under branch only.
- **The hybrid H.** It falls back to r_ta, becoming XJ1 on that row, where the reference inside R_zv cannot pay for
  the law inside R_k: 149 of 1690 rows canonical and 196 of 1790 alt, all at log M_b <= 8.13 / 8.41 and at z 0 and 0.3 only. This agrees with RRG1's
  phi_zv > 1 rows.

## 3. Tests

- **T1, the conserved current, global** (QX17 E3, `closure_2026_11_06/QX17_covariant_field_equations/RESULT.md:61-64`;
  rule 5). The checks are: total at r_ta, no negative density, no surface sheet. All four layouts pass on both
  footings: worst total 4.4e-16, worst step -4.3e-16 C_tot, worst sheet 5.2e-16 C_tot.
- **T2a, the static balance in the junction's own standing region** (`closure_2026_11_06/EQUATIONS_IN_ORDER.md:58`
  and `:80` `QX1.lawS_unique`; QX17 RESULT.md:108; `closure_2026_11_14/CSD1_charge_delivery_at_the_caustic/RESULT.md:90-93`).
  - FZS1 fails: worst |C / C_B - 1| is 0.780 / 0.735. Only 1 and 6 rows sit within 1e-3, where s happens to cross 1.
  - XJ1, BJ1 and H give exactly 0.
  - T2c, the Gauss field beyond the edge (PAY2 RESULT.md:13-17), holds by construction in all of them, because all
    use g = G (Bar + C) / r^2.
- **T2k, standing region r <= R_k.**
  - FZS1 fails, as under T2a.
  - BJ1 fails on every under row: 1180 / 1330 rows, worst 0.666 / 0.691. Those rows have no cold charge between R_set
    and R_k.
  - XJ1 and H give 0.
- **T3, interface conditions.** NOT EVALUABLE for all four, as fixed before the numbers. None of the codes has
  velocities, a front history, lambda or P. LFS1's neutrality (`closure_2026_11_10/LFS1_leafwise_flux_supply/RESULT.md:78-80`)
  applies to every one of them alike. The diagnostics below are reported, not graded. They use the advective sign
  1 - N_in / N_out for an outward-growing front around a standing interior.
  - **XJ1.** N_in / N_out < 0.999 (the front would need outflow) on 38 to 87 rows per cell. This reproduces the Codex
    counts (`REVIEW.md:94-110`) at canonical z 0 k 3 (38 of 240), canonical z 3 k 3 (80 of 129) and alt z 3 k 3
    (78 of 139). At alt z 0 k 3 it gives 45 against Codex's 48: grid one-sided slopes against Codex's refined ones.
  - **BJ1 over branch.** N_in / N_out > 1.001 on every row, so a growing front is compatible with infall.
  - **BJ1 under branch.** N_out = 0 at R_set, so a growing R_set needs a surface reservoir.
  - So the diagnostics do not favour one junction across the board either.
- **U, uniqueness.** H passes T1, T2a and T2k on every row of both footings and differs from XJ1 on 1541 / 1594 rows.
  No draw choice is singled out, so nothing can be SELECTED.

## 4. Step 3: is BJ1 the only charge-conserving layout, and does its forest failure depend on the choice?

**BJ1 is not the only charge-conserving layout.** FZS1, XJ1, H and BJ1 all hold the total, and a conserved advective
path from the reference reaches any profile with the same total (`TRANSPORT_PATH.md:25-36`). The non-advective flux is
1e-6 of the advective one (CSD1 P1c), so each layout needs a flow history, and the action, as the record has it, gives
none:
- the clock's own flow delivers only 1 to 12 % (CSD1);
- the reference is an NFW layout, not a flow of the action.

**Its forest failure depends on the choice.**
- BJ1's flux-level failure comes from the over branch: BJ1 RESULT, note of 2026-11-14 20:44, gives 12.7 / 14.8 against
  a gate of 4, independent of k.
- In those same rows BJ1 keeps the reference's charge inside the equal-charge radius and stretches the law out to
  1 to 35 R_k.
- XJ1 makes the other choice in those rows. It keeps the law inside R_k and pushes the excess out over R_k to r_ta.
  Its forest grades are HOLDS, FRAGILE.
- Both conserve the total, so on the record the forest verdict follows the draw choice, which the action does not fix.

**Heavy run: designed, not run.**
- **What it would grade:** H2 and H3, the hybrid with the draw confined to R_k to R_zv, at flux level.
- **Harness:** BJ1's build-B harness (`run_b.sh`, `bj1b_run.py`, `bj1b_grade.py`), with `budget_fn` replaced by this
  lane's `row_h` layout.
- **Seeds and bins:** 4 seeds in all 12 bins, plus the bracket stage.
- **Cost, from `logs/run_b_a.log`:** 192 parts at 75 to 100 s each, peak RSS 10.7 GB, one part per process. BJ1's
  four-field run took 2 h 24 min of wall time (16:29 to 18:53 EST), so expect about 2 to 2.5 h for two cases.
- **What it would and would not show:** whether the caustic rule's forest hold survives a more local draw. It would not
  decide which junction the action selects, because a forest grade tests data, not the action.

## 5. Known answers and MUTATE

All four known answers pass (`jnc1_account.out`):
- **KA1, FZS1.** R_set at z 2.2 is 0.0545 / 0.1209 Mpc/h and R_set / r_ta 0.114 / 0.115, as printed in
  `fzs1_hm.out:6`.
- **KA2, XJ1.** At Ec3, canonical z 2.2: n 151, t [0.9237840662, 1.0384520172], s [0.5185247702, 1.6984448000]. These
  equal `xj1_ka_tables3.out:1` to 1e-9.
- **KA3, BJ1.** At B3, alt z 4.4: under 96 / over 12, D_k 0.486 to 1.101, over R_set / R_k 27.819 to 34.919.
- **KA4.** This lane's FZS1 formula equals FWN1R's `split_fn` node by node: max rel 0.

Both MUTATE twins bite:
- **MU1** drops the static balance (T2 tolerance set to infinity). FZS1 goes from EXCLUDED BY T2 to NOT DECIDED, and
  BJ1's caustic-rule column goes from EXCLUDED BY T2k to NOT DECIDED. The lane word stays the same.
- **MU2** demands 1.01 times the gathered total. All four become EXCLUDED BY T1, and the lane word becomes NONE ALLOWED.

The rerun output is identical apart from the wall line. Compute: about 10 s per run, four runs, nice 19, one thread.

## 6. Limits

- C_B is FRZ1's mode B: the law's phantom, capped at the share, plus a remainder term. It is taken as the law and not
  re-derived here.
- C_R is the NFW reference, which is N-body calibrated and LCDM-like. Every dQ number carries that assumption.
- R_k and R_zv come from FLD1's reflecting-centre shell device (XJ1's runs). The action does not derive them.
- Everything here is a static, spherical snapshot with no neighbours. T3 is not graded. LFS1 (ILL-POSED) and COL1
  (BREAKS DOWN) remain against every junction alike.
- The FZS1 exclusion assumes the region inside R_set is a standing clock. If the rescaled interior is read instead as
  dust shaped like the law, it is not "the law's layout" at all.
- No forest, no data and no new grade of any row.

Files: `FROZEN_CRITERIA.md`, `FROZEN_SHA256.txt`, `jnc1_account.py`, `jnc1_account.out/.json`, `run_main.txt`,
`jnc1_account_MUTATE_MU1/MU2.out/.json`, `run_MUTATE_MU1/MU2.txt`, `jnc1_summary.py/.out`, `time_main.txt`.

Adopts nothing. kappa = 1/2 FITTED; not theory closed.
