# WBM18: a reading of the wide pairs that needs no orbit shapes

Written 2026-12-25, committed alone, before this sum was formed for any real pair. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. Why

Every reading so far hangs on how round the widest orbits are (WBM1 to WBM17): the middle speed of round orbits is up to 20 per cent higher than that of long ones, more than the law's boost. Published and measured shapes moved the answer by 0.4 of the boost. There is a sum over the motions that does not know the shapes.

## 2. The sum

s = separation on the sky, u_r and u_t = relative motion along and across the line between the stars, N(s) = number of pairs per unit of s. For bound pairs in steady state, seen from everywhere, with any mixture of shapes and any central pull g(r), the time average of d/dt [G(s) s.u] is zero for every function G. That gives, at each s,

    mean[ u_t^2 + k u_r^2 ] = mean[ s^2 g(r) / r ],     k = - dlnN/dlns - dln(mean u_r^2)/dlns .

For Newton's pull k = 1 - dlnN/dlns, and the right side is (GM/s) C with C = mean[(s/r)^3]. Both follow from N(s) alone, that is from counts. **k and C are fixed to Newton's values once and for all**; what the law's own orbits give for the same sum is computed.

    y = (u_t^2 + k u_r^2 - errors) / (C GM/s),   mean y = 1 for Newton, about 1.2 to 1.4 below a0 for the law.

- N(s): WBM8's law of orbit sizes a^-x, x = 1.48, 1.83, 1.99 (under 5, 5 to 15, over 15 thousand au), up to 200 thousand au.
- "errors": Gaia's errors of both parts of the motion, squared, times 1.17 (what the parallaxes ask for, WBM11).
- The law: speed boost of the registered form, 1 + (g - 1) yE/(yE + gN/a0) with g = 1.1614 / 1.1917; the pull is boosted by its square. Orbits are drawn exactly in that force.

## 3. Pairs

1. **old**: the 20,472 wide pairs of WBM8's list (2 to 30 thousand au, under 500 pc) and its close pairs (0.3 to 2 thousand au). Read many times before: a new way of reading, **not new evidence**.
2. **solved**: WBM17's pairs with a solved star, expected error under 0.10, any orbital period under 1,500 days, 0.3 to 30 thousand au.
3. **new**: WBM7's pairs that no other lane reads, expected error under 0.10, wide and close.

The three sets share no star pair. They share Gaia, the masses and the hidden stars' model.

## 4. The fit

Only pairs slower than 1.7 times circular (after the mass scale) enter: no bound pair is faster under either law. By weighted least squares, pair by pair,

    mean y = A (1 + m ln(M/1.4)) L (1 + beta B) + F S H / (1 - F (1 - S)),    F = f (s/2 kAU)^c

- **beta**: share of the boost, 0 = Newton, 1 = the law. B from the law's orbits; L is what Newton's own orbits give (0.975 to 1.004: k and C are smoothed).
- A: scale of the masses, one per group (near and far pairs of the old set are two groups). m: slope with mass.
- f: share of pairs with a hidden star, one per group. H: how much higher the sum is with a hidden star, S: the share of such pairs that stays under the cut; both from made-up kicks (WBM8's engine), once on Newton's orbits and once on the law's, mixed by beta. c: how that share runs with separation, held by the count of pairs between 1.9 and 2.6 times circular, where only hidden stars bring a pair, and by c = 0 +- 0.25 from outside.
- The close and the strong pairs, where both laws agree, hold A, m and f.
- Two kinds of kicks: the published mixture, and only slow hidden stars (periods over 30 years). **beta is the mean of the two.**

## 5. Error

In quadrature: scatter of beta on 32 made-up skies or more; half the difference between the two kinds of kicks; half the difference between steeper and flatter N(s) (one error each way); half of errors squared times 1.68 against 1.00; half of the cut at 1.5 against 2.0; half the range over four families of shapes in B; the largest miss on the known answers; and a floor of 0.05 for the form of the law and the masses.

## 6. Checks

- **G1** Made-up skies with beta = 0 and 1 come back within 0.12. (A miss of more: no word.)
- **G2** The fit describes the pairs: means by seven bins of pull and by group, chi-square chance over 0.003 for one of the two kinds of kicks.
- **G3** Pairs over 6 a0: the third with the largest and the third with the smallest expected errors leave the same mean, within 2.5 errors.
- **G4** Near and far pairs give the same beta within 2.5 errors.
- The number of fast pairs (1.9 to 2.6) that the fitted f foretells is printed beside the number seen. No gate: it hangs on the kind of kick.

If a check fails in a set, that set's word is CANNOT TELL and the failed check is named.

## 7. Words (WBM1's)

**FAVOURS NEWTON / FAVOURS THE BOOST**: within 2 errors of one and 3 or more from the other, on both footings. **LEANS**: 2 to 3. **CANNOT TELL**: else. **FRAGILE** if a row gives another word.

**Rows:** B with published, round and long shapes; N(s) of WBM3, steeper, flatter; errors squared times 1.00 and 1.68 (2.71 shown, no vote); cut at 1.5 and 2.0; near only; far only; expected error under 0.05; RUWE under 1.1; heavy half; light half; close pairs over 1 thousand au only; without 1 to 6 a0; separation under 15 thousand au; no slope with mass; c = 0; each kind of kick alone.

The word of the **old** set is this lane's main word. The other two get their own. A joint number of the three is printed (own errors independent, systematic pieces shared), with no word of its own unless all three pass their checks.

## 8. A second program

Written from this page alone, by a helper who has not seen the first program or its numbers, reads the same pairs. The main word is final only if both agree; if not, it is CANNOT TELL.

## 9. Seen before writing this

All speeds of the old pairs, by many earlier programs (shares 0.02 to 0.35 by fits, 0.55 to 0.85 against matched pairs); WBM7 and WBM17. For this sum: made-up skies only (`wbm18_theorem_*.out`, `wbm18_hidden_*.out`, `wbm18_tables.out`, `known_*.out`). Two faults were found and mended there: comparison tables from too few orbits, and one orbit with an impossible speed from rounding.

## 10. What can still fool it

- **Hidden stars.** One in five pairs would imitate a fifth of the boost if left out. The fit takes them from the strong pairs and carries them to the weak ones with a model of their kicks.
- A hidden share that grows with separation: c is only held to about its counting error.
- N(s) the same for all masses. Orbits not in steady state. A mass error that runs with separation.

## 11. My guess

Share 0.3 +- 0.2 on both, LEANS NEWTON (0.4), CANNOT TELL (0.35), FAVOURS NEWTON (0.15), other (0.1).
