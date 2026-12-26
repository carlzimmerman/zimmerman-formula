# WBM19: wide companions of resolved pairs, stars no reading of ours has used

Written 2026-12-25, committed alone, before the motion of any outer star was looked at and before WBM20's reading. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it.

## 1. Question

All lanes threw out systems of three stars seen as three. Yet where Gaia sees the inner two apart, the motion of their centre of mass follows from their two motions and masses, and the third star, 1 to 30 thousand au away, orbits that centre. What does its motion say: Newton (0) or the law (1), in shares of the law's boost?

## 2. Systems

From the star table of the far list (parallax over 1.75 mas), stars with G < 18.5, parallax over error 20 or more, |b| > 12 degrees (`wbm19_find.py`):

- **Inner pair:** 1 arcsec or more apart, under 2 thousand au, parallaxes agreeing, relative motion bound for 5 solar masses.
- **Outer star:** parallax agreeing within 3 errors, motion against the inner centre under the bound limit for 5 solar masses (as in the pair finder), separation at least 5 times the inner one.
- RUWE under 1.4 for all three; outer star with one image (the inner two may see each other's light); parallax 1 in 40; under 550 pc; |b| > 15 degrees; dust A_V under 0.5; no fourth star up to 60 thousand au, no star in two systems; **no star in any list a wide-pair lane of ours has read**.
- Expected error of the relative motion under 0.15 of the circular speed, 1 to 30 thousand au.

**Counts** (`wbm19_table.out`): about 840 systems, about 310 of them under a0. Companions by chance: about 1 per 200 beyond 10 thousand au (four searches around places moved by 1 and 2 degrees), neglected.

Error of the centre's motion: Gaia's errors, plus 7 per cent on the inner mass ratio times the inner pair's own measured motion (0.026 of the circular speed in the middle, all errors 0.058).

## 3. Method

The sum of [WBM18](../WBM18_a_reading_without_orbit_shapes/README.md), used by [WBM20](../WBM20_companion_census/FROZEN_CRITERIA.md), which needs no orbit shapes: nobody knows the shapes of these outer orbits, and the triples of WBM17 had other shapes than ordinary pairs.

- N(s) of the outer orbits is measured from their own separations, positions only (`wbm19_sizes.py`): a^-x with x = 1.04 +- 0.18, 0.73 +- 0.17, 1.81 +- 0.14 (ordinary pairs 1.48, 1.83, 1.99). k, C, the law's B and the kicks H are made anew with it.
- Fit as in WBM18 with one group. The set is too small to hold everything, so three things are told from outside: the slope with mass m = 0 +- 0.10; the mass scale A = what WBM20's main fit finds for the ordinary old pairs (mean of near and far, footing by footing, whatever it is), +- 0.05; the share with a further hidden star f = 0.25 +- 0.15 (WBM20's census: 0.18 to 0.27 for ordinary pairs, if a quarter of the tight companions are left). No trend of f with separation.
- beta is the mean of the two kinds of kicks.
- Error in quadrature: scatter on 100 or more made-up skies a truth, or the fit's own error, whichever is larger; half the difference of the two kinds of kicks; half of steeper against flatter N(s); half of errors squared times 1.68 against 1.00; half of the cut at 1.5 against 2.0; half the range over the four shapes; largest miss on known answers; floor 0.05.

## 4. Checks

- G1: made-up skies with 0 and 1 come back within 0.15.
- G2: residuals in 5 bins of pull (0.4, 1, 2.5, 6 a0): chi-square chance over 0.003.
- G3: systems with inner pairs under and over 2 arcsec give the same beta within 2.5 errors (light of one inner star spoiling the other's place would show here).
- G4: mass scale A, left free, between 0.8 and 1.3.

A failed check: CANNOT TELL.

## 5. Words

WBM1's: **FAVOURS** (within 2 errors of one, 3 or more from the other, both footings), **LEANS** (2 to 3), **CANNOT TELL**; **FRAGILE** if a row differs. Rows: each kind of kick; N(s) steeper, flatter; four shapes; errors squared 1.00, 1.68; cut 1.5, 2.0; expected error under 0.10; inner pair over 2 arcsec; inner under a tenth of outer; f told as 0.1 and as 0.4; A free; under 15 thousand au.

**No word stronger than LEANS if the law and Newton lie under 3.5 errors apart.** Expected from made-up skies: an error of about 0.4, so CANNOT TELL is likely. These are new stars all the same, and the number stands beside the others.

## 6. Seen before writing this

Counts, separations, distances, errors; made-up skies (`known.out`: over 150 a truth 0 comes back as 0.13 / 0.05 and 1 as 1.03 / 1.04, canonical / alt). The search used the motions only to keep bound systems; none was printed. Ordinary pairs' readings (WBM1 to WBM17). WBM20's reading will be known when this one is made; the rules here do not change with it, and a second program is asked for only if this one gives a word other than CANNOT TELL.

## 7. My guess

Share 0.4 +- 0.35, CANNOT TELL (0.7), LEANS NEWTON (0.2), LEANS TO THE BOOST (0.1).
