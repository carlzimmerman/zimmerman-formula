# CIG2 frozen criteria: does the law, fed with stars weighed by their motions and the known gas, give the light that lone galaxies bend?

2026-12-24. Committed alone, before any program of this lane. **TEST lane. Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded separately, never pooled. "Cold" means cold dark energy, never a particle.

## 1. Why
CIG1 (`../../closure_2026_12_23/CIG1_light_a0_by_colour/`) found that the a0 of bent light hangs on whose star masses are used, above all for blue galaxies. Motions inside a galaxy weigh its stars without any model of starlight. RBC1 set weighed stars against companions' speeds. Nobody here has set them against light. This is no rerun of RBC1's closed question.

## 2. Known beforehand (this is not a blind question)
- CIG1: with FastSpecFit masses ("old") and gas the light asks for a0 0.82 (blue) and 1.40 (red); with CIGALE ("new") 1.51 and 1.44, in 1e-10.
- KND1 and RBC1: weighed stars are about 2.0 (red) and 1.4 to 1.6 (blue) times the old mass, the law's pull taken off. CIG1's page, after the fact: weighed over old is alike in both colours, weighed over new is 0.19 dex higher for blue.
- So by hand: light over law about 0.8 for both colours on canonical, a little less on alt. No program has read it, and errors were not worked out. Counts were read: with both catalogue masses, own redshift, Qual 1 or better, old mass 10.6 to 11.7: 86 blue, 393 red.
- Expected words. Canonical: BETWEEN 0.45, MEETS 0.35, FAILS LOW 0.20. Alt: FAILS LOW 0.45, BETWEEN 0.35, MEETS 0.20. Colours: ONE STORY 0.8.

## 3. Weighed stars
- MaNGA DR17, DynPop's JAM table (`_external_data/lam1_dynpop_2026_11_03/SDSSDR17_MaNGA_JAM_v2.fits`): one row per mangaid (the first), Qual >= 1; matched to the DESI group catalogue within 1.5 arcsec and 0.002 in redshift, own redshift (flag 0), an old and a new mass, old mass 10.4 to 11.8. Colour: the catalogue's QUIESCENT.
- M_t = 10^log_Mt_rhalf and r = rhalf_arcsec x DA (HDU 4: cylindrical, stars plus NFW). g = G M_t / r^2. Ordinary matter inside r by the law: M_t g / (g + a0), with the footing's a0.
- Less gas inside r: blue 0.25 of the galaxy's cold gas (section 4, from the new mass); red none. **M_w = twice what is left** = the whole star mass if stars weigh alike everywhere.
- All masses on H0 70, matter 0.3. CIG1's shift is applied to the old mass.
- Per colour a straight-line fit of log M_w on (old - 11) and (new - 11), galaxies equal, those beyond 4 robust errors (1.48 x median deviation) dropped once. It gives every lens of that colour its weighed mass from its own old and new mass. 500 bootstrap draws of the galaxies.

## 4. Lenses, gas, light
- Lenses, sums, rings (seven, 60 to 300 kpc), calibration, random points, patches and redraws: CIG1's main reading, both skies, lenses with a new mass (20,229 blue, 50,070 red).
- Matter of a lens: weighed stars plus gas as in CIG1 (blue cold gas, red hot gas), **the gas worked out from the new mass as catalogued**, because those relations were measured against masses from light.
- The law's light as in CIG1 (extra pull counted to 1 Mpc), a0 of the footing.
- **A = light over law**, one number per colour, least squares over all rings of both skies, weights as in CIG1's fit.

## 5. Errors of log A (dex)
Added in quadrature: (1) light: the larger of jackknife and bootstrap; (2) weighing: spread of A over the 500 draws; (3) calibration of shear, 0.013; (4) absolute scale of the motions, 0.03 in mass; (5) go-between, per colour: in mass the larger of 0.04 and half the full spread of the mean log M_w of the lenses over three go-betweens: old mass alone, new mass alone, Wisconsin's mass alone (fit on MaNGA galaxies with a Wisconsin mass, read on lenses with one, compared with the main masses on those same lenses). (4) and (5) become light by moving the masses and reading A again. For the difference of the colours (3) and (4) drop out.

## 6. Words
**Q1, per footing.** s = error of log A.
| word | rule |
|---|---|
| CANNOT TELL | s > 0.08 for either colour |
| FAILS LOW | log A < -3 s in either colour: the law bends more light than is seen |
| FAILS HIGH | log A > 3 s in either colour |
| MEETS | both colours within 2 s |
| BETWEEN | anything else |

**Q2, per footing.** D = log A(red) - log A(blue), s_D: ONE STORY (within 2 s_D and s_D <= 0.08), RED BENDS MORE (D > 3 s_D), RED BENDS LESS (D < -3 s_D), else CANNOT TELL.
**Numbers without a word.** The a0 at which light and motions agree (weighing and light with the same a0, solved together), per colour, with its error. Mean log(M_w / catalogue mass) of the lenses per colour, for old and new, and its red less blue difference: which catalogue treats the colours as the motions do.
Shape: chi-square of the seven rings per sky with A free, p < 0.01 in a colour: DOES NOT FIT, no word.
A word stands only if both programs give it; else OPEN BETWEEN PROGRAMS with both numbers.

## 7. Rows (counted; a row that changes a word makes it FRAGILE; a row with s above 0.08 has NO POWER and cannot)
1 old mass alone as go-between; 2 new mass alone; 3 JAM table HDU 5 (spherical); 4 HDU 2 (mass follows light; log_Mt_rhalf there); 5 MaNGA above redshift 0.05; 6 centrals only (P_SAT < 0.5); 7 **only the inner half heavy: M_w = half the weighed mass plus half the new mass**; 8 no gas inside r; 9 half the cold gas inside r; 10 no gas in the light; 11 gas worked out from the weighed mass; 12 without the innermost ring; 13 without 190 to 300 kpc; 14 extra pull cut at 300 kpc; 15 KiDS alone; 16 DECADE alone.

## 8. Checks before the reading
(a) Planted: stars of known mass under the law with 0.15 dex of noise come back within 0.01 dex; light planted from them gives A = 1 within 0.005 dex and the joint a0 within 0.01 dex. (b) Cross shear against the same templates: |A| within 2.5 errors of zero. (c) The old mass alone, canonical, no gas inside, galaxies of 10.8 to 11.4: mean factor against KND1 and RBC1 (red 2.08, blue 1.42 and 1.56), within 0.06 dex. (d) Sabotage: weighed masses times 1.6 lower log A by more than 0.08; weighing red lenses with the blue fit and the reverse moves D (number shown).
A failed check stays failed and is told; (a) or (b) failing stops the reading.

## 9. What may be said
- **MEETS is no win.** An ordinary halo fits the same light (LSP1, WFI20), and beyond 300 kpc the law's light fails on lone galaxies (WLS1).
- **FAILS LOW counts against the law on that footing** with weighed stars and known gas, unless row 7 or the gas rows undo it; then the page says which.
- Nothing here chooses a0 or a catalogue by a word.
- Shared weak points: nearby galaxies (z about 0.05) weigh lenses at 0.18; only the inner half is weighed; 86 blue galaxies.

## 10. Order
This page alone; then the first program with checks (a) to (d), and a second program by someone who has this page, the data and CIG1's blind modules only; both committed; then the reading.

Termination line: CIG2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
