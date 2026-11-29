# EFR1 RESULT: NO EXTERNAL-FIELD RULE FIXES ROW 36 (both footings)

2026-11-19. Criteria `FROZEN_CRITERIA.md`, written before the script. TEST lane, not blind (the author had read RB2, RB2R,
NH2, X1, U1, DSB1, EFC1 and X19). Every rule is a **candidate, NOT ADOPTED**. Relabels no lane, changes no scorecard
word. kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle.
Footings canonical / alt, never pooled. Run: `OMP_NUM_THREADS=1 python3 -I -B efr1.py` (and `--mutate`).

## Closure statement

**Row 36 cannot be fixed by any external-field rule.** Two of its four rows are out of reach of every field rule and
the other two are reached only by rules that break row 35 or row 37:

1. **NGC 147** sits 0.170 dex below Newton on its baryons (within 2s of Newton, +0.055 / +0.052). An exact AQUAL + EFE
   solve needs a host field of 5.6 a0 to bring it within 2s; M31 gives it 0.118 / 0.107 a0 (about 50 times short).
2. **IC 1613** is a field dwarf with an actual field of 0.013 / 0.012 a0. The EFE solve needs 0.45 / 0.50 a0 (35 to 40
   times). Cetus has the same field (0.013) and sits on the law (+0.04); so does most of the LG field control
   (median +0.04 / +0.01). No function of the external field separates IC 1613 from its peers.
3. **DF2 and DF4** are less field-dominated than the dwarfs that need no field. With D = x_e / g_iso(r_W): DF2 1.07,
   DF4 0.45. Every MW ultra-faint (31 / 31), 88 % of bright M31 dwarfs and every Coma UDG (D 5 to 12) sit at or above
   DF4's D; with D_y = x_e / g_N the shares are 100 % / 96 % / 100 %. So any switch monotone in field dominance that
   turns the field on for DF2 / DF4 turns it on for row 35 and row 37 too (R8, tuned on purpose, shows it).
4. **Even the full field does not reach DF2 / DF4 with form B's own NGC 1052** (1e11 Msun of baryons under the law, at
   the projected distance, the strongest case): E + 2u = -0.31 / -0.39 (DF2) and -0.53 / -0.62 (DF4). The field would
   need x_e >= 0.256 / 0.257 (DF2) and 0.265 / 0.267 (DF4), i.e. NGC 1052 holding 1.08e12 / 1.31e12 Msun inside 79 kpc
   (1.5 / 1.7 times B's own) and 4.9e12 / 5.9e12 inside 165 kpc (3.5 / 3.9 times). NH2's ceilings allow both; nothing on
   disk measures them.

The only rule that rescues DF2 / DF4 and breaks nothing is not an external-field rule: **R5, rule 5 read with a
formation tag** (a body formed from gas separated from its charge brought no charge and is Newtonian). Row 36 then
reads PARTIAL: NGC 147 and IC 1613 stay LOW, so row 36 still FAILS.

## Rules x rows (canonical / alt identical in every cell unless marked)

| rule (numbers canonical) | tag | 36: DF2 / DF4 | 36: NGC 147 / IC 1613 | 35 (UFD, bright M31; DSB1 budget) | 37 (Coma; MW classical) | LG field control | 30 (MW, actual field) | 38 (DR4, read only) |
|---|---|---|---|---|---|---|---|---|
| R0 form B | baseline | LOW / LOW | LOW / LOW | NO POWER (holds) | holds / holds | holds | unchanged | 1.000 |
| R1 full AQUAL/QUMOND EFE | FORCED by the action's static limit (form A) | LOW / LOW | LOW / LOW | **BREAKS** (UFD +1.31 [+0.69, +1.91]; M31 +0.51 [+0.09, +0.95]) | **BREAKS** Coma (+1.12) / holds | holds | unchanged | 1.000 screened; 1.137 (registered MG target) if unscreened |
| R2 field-dominance switch | AD HOC | DF2 LOW (EFE on) / DF4 LOW (off) | LOW / LOW | **BREAKS** | **BREAKS** Coma / holds | holds | unchanged | as R1 |
| R3 host slower than v* (rule 6) | RECORD RULE | LOW / LOW | LOW / LOW | **BREAKS** | holds / holds | holds | unchanged | as R1 |
| R4 field-held phantom (U1's capture law, T3) | FORCED by the action's dust equation | LOW / LOW | LOW / LOW | **BREAKS** (UFD +2.05; M31 +1.18) | **BREAKS** Coma (+1.41) / holds | holds | unchanged (r_h 785 / 862 kpc) | 1.000 |
| R5 rule 5 + formation tag | RECORD RULE + INPUT | **rescued / rescued** (+0.30 / -0.24 ln) | LOW / LOW | holds | holds / holds | holds | unchanged | 1.000 |
| R6 literal single-stream hold (U1 D6) | FORCED (literal reading) | **rescued / rescued** | NGC 147 rescued (Newton) / IC 1613 LOW | **BREAKS** (UFD +2.09) | **BREAKS** Coma / **BREAKS** classical (+1.10) | holds | unchanged | 1.000 |
| R7 host field >= a0 | AD HOC | LOW / LOW | LOW / LOW | holds | canonical: Coma at the gate on RB2's main widths (1 of 9 UDGs on, lower end +0.022), DSB1 holds; alt holds | holds | unchanged | as R1 |
| R8 / R8y tuned monotone switch | AD HOC (tuned) | LOW / LOW | LOW / LOW | **BREAKS** | **BREAKS** Coma / holds | holds | unchanged | as R1 |
| R9 EFE beyond r_J only | AD HOC | = R0 (r_J / r_1/2 3.5, 8.7) | = R0 (NGC 147 10.5; IC 1613 no edge) | = R0 | = R0 | = R0 | unchanged | 1.000 |

"holds" means the row keeps its present word (row 35's NO POWER, row 37's consistent / NO POWER). Row 35 and row 37
shifts are the rule's class-median change on measurement-only statistics added to DSB1's amended interval (and RB2's
main-width Coma interval); per-row values are X1's exact columns or, for R4 / R6, central-value shifts.

## Best candidate (NOT ADOPTED)

**R5: rule 5 applied to systems with a published tidal or collisional origin.** It fixes DF2 and DF4 (Newton:
+0.30 / -0.24 ln against u 0.54 / 0.79, as U1 found), touches no other graded row, keeps the DR4 prediction at 1.000
and agrees in direction with the record's TDG reading (U1: TDGs Newtonian, +0.055 +- 0.114). It is not an external-field
rule and it is not derived from the action: it uses form B's own rule 5 plus an external classification (the 2022
collision-trail reading of DF2 / DF4, which is contested; PROVISIONAL, not re-read here). It leaves row 36 FAILING
on NGC 147 (below Newton: a data-side question for RT36) and IC 1613 (a field dwarf: no environment rule applies).

**What the action forces.** The action's static limit is AQUAL-type, so the EFE is automatic there (R1); U1's theorem
T3 makes held dust weightless in a host (R4, R6). Form B removed both by declaring the halo to be counted charge,
cut only by tides (PAPER72: "There is no external field effect"). Putting either back is what the action says, and
both break row 35 by 0.7 to 1.5 dex and Coma by 0.8 to 1.1 dex. So form B's lack of an EFE is not an omission: it is
what keeps rows 35 and 37 open, and the price is row 36.

## Known answers and mutations

- KA1 X1's iso class medians vs RB2's B: 0.0057 / 0.0034 dex. PASS.
- KA2 D10 isolated point field vs the analytic simple law at DF2 / DF4's r_1/2: 0.0004 dex. PASS.
- KA3 RB2's DF2 / DF4 E_iso: -1.7099 / -2.1710 (1.1e-4). PASS.
- KA4 R4 limits (x_e 0 -> R0 exactly; x_e 1e9 -> Newton exactly). PASS.
- KA5 R1 - R0 on IC 1613: 0.0004 dex. PASS.
- KA6 D10 central-y Wolf ratio vs X1's exact EFE column (NGC 147, IC 1613): <= 0.0002 dex. PASS.
- MU1 (x_e and y swapped in R2): row-35 shift 0.000 against R2's +0.735. Bites.
- MU2 (x_e = 10 a0 everywhere): R1 reads FIXES ROW 36 on both footings (DF2 +0.23, DF4 -0.31 ln) and breaks rows 35, 37 and the LG field control. Bites: the gate sees a rescue when the field is large enough.

## Hand estimate against result

R1 does not rescue DF2 at NGC 1052's law field: HIT (it moves DF2 by 0.139 / 0.141 dex in g of 0.743 / 0.781; estimate 0.15).
No field rule reaches NGC 147 or IC 1613: HIT. R1 / R2 / R4 / R6 break rows 35 and 37: HIT (R2 too).
R5 fixes DF2 / DF4 only and breaks nothing: HIT. No rule passes: HIT.

## Limits

- Not blind. Class shifts are added to DSB1's interval as a shift: the budget is assumed unchanged by the rule.
- Coma under partial switches is scaled linearly by the fraction of UDGs switched (R7 canonical: 1 of 9; at the gate).
- DF2 / DF4: projected distance and B's own NGC 1052 (strongest field the record supports); the 3D distance weakens it.
- R6's speeds: every hosted row's Newtonian escape speed at r_W is below 72 km/s (MW / M31 satellites below 14 km/s)
  against record speeds near 190 km/s. The frozen 50 km/s floor binds only for NGC 205 (71 km/s, kept on R0; not a graded row).
- Rows not regraded: SPARC (field galaxies' actual fields are 0.01 to 0.02 a0; not recomputed), X-COP and groups (fast
  systems or gas, no member-galaxy statistic), lenses (internal fields far above a0).
- TDGs, U1's +0.055, are quoted, not recomputed.

## Files

`FROZEN_CRITERIA.md`, `efr1.py`, `efr1.out`, `efr1.json`, `efr1_MUTATE.out`, `efr1_MUTATE.json`.

kappa = 1/2 FITTED; not theory closed. Candidates NOT ADOPTED.
