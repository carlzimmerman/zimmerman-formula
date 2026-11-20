# CAG3 candidates and grading rules, frozen after the diagnosis (cag3_diag.out) and before any candidate was run

Lane CAG3, 2026-11-19. Not blind. kappa = 1/2 and X FITTED. Cold dark energy is a gravitating field component, never a particle.
Not theory closed. Every candidate is a candidate, NOT ADOPTED. Nothing here says the data favour the framework over LCDM.

## What the diagnosis found (read before freezing; it chose the candidates, it grades nothing)
- Form B's cluster path is Newtonian lensing of baryons plus the cold dark energy share (route E, no law force). At 0.5-1.4 Mpc the
  stacked Delta Sigma is 87 % cold dark energy inside the fair-share R2, and that piece is X_nat M_b(< R2), X_nat = 5.2715 (native).
- So the level is set by the catalogue gas inside R2 times X. The clusters' catalogue f_gas500 has median 0.079 (0.089 for the 41
  M3-range), half the cosmic 1/(1 + X) = 0.159. The 59.5 galaxy cap never binds (60.5 M_b is 5-7 times the LCDM mass).
- The standing-clock law's charge on the same baryons is below the layout inside about 1.2 Mpc and 1.5-2.2 times above it at 2-3 Mpc.
- The patch charge (1 + X) M_b,tot is 1.03 (all) / 1.25 (M3-range) of LCDM's mass inside 3 Mpc: the budget exists, the layout puts it
  beyond 3 Mpc (r_ta median 7.4 Mpc).

## Candidates (no free constant; each acts only on the record's cluster-path cold function zn1_fn, code in cag3_rules.py)
| id | rule | principle |
|---|---|---|
| K1 X541 | the record's layout with X = 5.41 (the stated charge per baryon) in place of the native 5.2715, in the R2 condition, f_c and the patch total | rule 2 / 5 constant as stated; 5.364 (grid ratio) lies between and is bounded by K1 |
| K2 ZOOMTOT | cold = f_c x the record's collisionless zoom profile (ZN3 shapes), normalised so that its mass at r_ta is the whole patch charge X M_b,tot; R2 is the zoom halo's own 200c radius | the charge is collisionless (rule 5, Bullet): it is counted on all baryons that fell in, and does not follow gas that left the centre |
| K3 LAWUP | cold(< r) = min(max(record layout, C_law(r)), X M_b,tot), C_law = M_b (nu - 1), simple mu, a0 per footing, made monotone | rule 5's galaxy wording: the charge follows the law until it is used up; the share layout is kept as a floor |
| K4 GAL1 | cold(< r) = min(C_law(r), 59.5 M_b,tot): the galaxy branch on clusters (one rule for all), the 59.5 cap on all patch baryons | rule 5's galaxy branch with the 59.5 cap evaluated on all baryons in the patch |
| K5 ZOOMLAW | K2's layout as the floor, the law above it, capped at X M_b,tot (K2 union K3) | K2 and K3 together |

MUTATE for each: the candidate's change from the record applied with the opposite sign, max(2 f - g, 0), monotone.

## Keys, both f* (0.034, 0.0615), both h (0.672, 0.686), both footings (canonical a0 9.3603e-11, alt 1.1312e-10), never pooled
1. HSC (ESH1's frozen statistic and word, via ESH1's grader definitions, read only): H-Z combined LEVEL L_out (1.9-3.05 Mpc), the anchor
   LEVEL L_anc (0.5-1.4 Mpc, same word rule), SHAPE A; also H-A all 63 as the cross-check. Base: L_out +0.225 to +0.252.
2. KiDS, the record's grader (SHP20 / OTA1 driver: ZN4 text, M3A1 patches, gas +0.005): all 15 keys, |Z| <= 2 pass in both h;
   row 20 is G-OUT-M3; the MID band is G-MID-T1, T2, T3, b.
3. X-COP: |mean| <= 0.05 and rms <= 0.10 (SHP20's xok).
4. Groups: |Z| <= 2 in the grader; SPARC: grader output identical to base. Rows 35 / 37 (dwarfs) and SPARC sit on the galaxy path,
   which no candidate touches; the SPARC identity is the check.

## Words per candidate and footing
- **CLOSES**: HSC H-Z combined L_out and L_anc both PASSES in all four cells, and no key that passes in the base fails.
- **PARTLY**: no base-passing key fails; the HSC H-Z combined L_out falls by >= 0.05 dex in every cell, but not CLOSES.
- **BREAKS <keys>**: a base-passing key fails (any KiDS key, X-COP, groups, HSC shape, or HSC level turned FAILS LOW).
- **NO VERDICT**: a check fails (KA1, KA2, KA3 below) or MUTATE does not bite (moves HSC L_out by less than half the candidate's move,
  or in the same direction), or cells disagree on CLOSES vs PARTLY.
- Otherwise **STILL FAILS** (moves less than 0.05 dex).
- **FRAGILE**: the HSC level word flips under ESH1's gas x 10^{+-0.04} bracket, or H-A disagrees with H-Z combined.

## Checks
- KA1: base HSC reproduced: H-Z combined L_out per cell equal to esh1_results.json within 1e-6.
- KA2: base KiDS reproduced: G-OUT-M3 +4.408 / +4.074 (f* 0.034) and +4.130 / +3.809 (0.0615), X-COP mean +0.013 / +0.005 (SHP20 KA1).
- KA3: mode "off" through the hook gives arrays identical to the unhooked predictor.
- Budget: K3 / K4 / K5 must not exceed the patch charge at r_ta (K4 at its 59.5 cap) - reported.
