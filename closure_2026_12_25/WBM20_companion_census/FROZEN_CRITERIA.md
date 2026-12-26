# WBM20: wide pairs read with their hidden companions taken from a census

Written 2026-12-25, committed before the sum of section 3 was formed for any real pair. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. "The law" is the form without form B's screening; form B predicts Newton for wide pairs, so Newton is no win for it. This lane takes in WBM18, which was written but never read: its sum is used here, its own hidden stars are a row.

## 1. Why

Every reading of the wide pairs hangs on two things nobody had measured: how round the widest orbits are, and what companions Gaia does not show. WBM18's sum does not need the first. Tests on made-up skies showed that most of its error comes from the second: how many pairs have a hidden companion and how that runs with separation. Near us Gaia shows many of these companions as stars of their own. They can be counted.

## 2. The catalogue and the census (positions and brightness only)

- 57,249 pairs of Gaia DR4, 2 to 30 thousand au, both stars brighter than 17, nothing thrown out; every star of the full table (to magnitude 23) within 2 thousand au of either star at the same distance and with the motion of a bound star: 7,737 stars around 7,673 of them, about 200 of which are the partner itself at just under 2 thousand au (left out of the census). At places moved by one degree: 2.
- **Graded table**: each star of these pairs and of the reading's own pairs, 223,192 in all, is CONFIRMED (companion seen, or orbit solved by Gaia), STRONG, WEAK or CLEAN by the signs in `wbm20_grade.py`: 11,361 / 5,147 / 19,316 / 187,368. Stars with a strong sign are candidates, not discoveries; no list is published.
- **What is left to read with:** pairs under a0 (canonical / alt): 4,147 / 4,941. On neither star any sign: 3,379 / 4,047. With a companion that is known: 261 / 292.
- **Population** fitted to 2,261 companions of 79,746 stars (`wbm20_fit.py`): 0.295 (m/0.6)^0.21 companions a star; log10 of the period in days normal, middle 5.06, width 1.35; mass ratios q^-0.9 from 0.1 to 1 plus 3 % near twins; orbits under a fifth of the pair's separation; seen as a star of its own if fainter by less than 5.26 + 1.66 log2(angle in arcsec) magnitudes, softened by 0.61. The share runs with separation as s^(0.10 +- 0.03) for companions at 100 to 300 au and s^(-0.04 +- 0.05) at 50 to 200 au (`wbm20_rate.py`): **0.05 +- 0.08 is used.**
- **What is left in the lists**: a companion not seen as its own star, image not double (0.15 arcsec, 4 mag), RUWE under 1.4, and for orbits of 3 to 100 au only a share KEEP. Tight companions are missing from the lists, more than our model of Gaia explains, but **the signs do not agree on how many are left**, and all of them are shown (`wbm20_left_*.out`, `wbm20_checks.out`):
  - motions that changed from DR3 to DR4, at 3, 4 and 5 errors: 0.12, 0.06, 0 (near) and 0.10, 0, 0 (far), each +- 0.03; with longer hidden orbits up to 0.30;
  - paths that bend visit by visit (near; WBM15's second program, orbits of about 3 to 30 au, record's population): 0.35, 0.19, 0.13, 0.15, 0.20 at D over 13.8, 20, 30, 60, 100; with its other two populations 0.07 to 0.54;
  - pairs faster than 1.2, 1.5 and 1.9 times circular (WBM6's record): 0.2 to 0.3 near, about 0.4 far, a little less if the law holds.

  **KEEP = 0.25 is used, 0.10 and 0.40 are its error.** The size of the hidden share is not taken from the census: the fast pairs set it (section 3).
- An earlier version of this page had KEEP = 0.11 and a good forecast of the fast pairs. That forecast used a rough speed limit; with the catalogue's own limit it fell short (0.026 against 0.037 near, 0.032 against 0.051 far). It was changed before any real sum was formed.

## 3. The sum and the fit

WBM18's: for bound pairs in steady state, any orbit shapes,

    y = (u_t^2 + k u_r^2 - 1.17 errors^2) / (C GM/s),   mean y = 1 for Newton, about 1.2 to 1.4 below a0 for the law,

k and C fixed from the counts of pairs by separation. Pairs under 1.7 times circular enter. Weighted least squares over all pairs at once:

    mean y = A (1 + m ln(M/1.4)) L (1 + beta B) + F S H / (1 - F (1 - S)),   F = fs F0 (s/2 thousand au)^c

- **beta**: share of the law's boost: 0 Newton, 1 the law.
- F0: the census's share of pairs with a hidden star, pair by pair (mass, distance, separation, the catalogue's cuts); H, S: what one adds, and the share of such pairs that stays under the cut, on Newton's orbits and on the law's, mixed by beta.
- fs, one a group: set by the count of pairs between 1.9 and 2.6 times circular, where no bound pair can be (error: the count, and 35 % for the mix of orbits), and by the sum. c = 0 +- 0.08, sharpened by the same fast pairs.
- A, one a group; m: slope of the masses. Groups: old near, old far, solved, new.

Pairs: **old** (20,472 wide by the list, 20,492 and 24,970 with this lane's cuts; read many times before, a new way of reading but **not new evidence**), **solved** (WBM17's, 7,698), **new** (WBM7's, 29,831). No pair is in two sets; two stars are in both `old` or `solved` and `new`.

## 4. Error

In quadrature: scatter of beta on 24 made-up skies of all sets for each truth; half the difference between KEEP 0.10 and 0.40; between shorter and longer hidden orbits; between mass ratios over 0.3 and under 0.4; between stability limits 0.35 and 0.10; between steeper and flatter counts; between errors squared times 1.68 and 1.00; between cuts at 1.5 and 2.0; half the range over four families of orbit shapes; the largest miss on the known answers; 0.05 for the form of the law and the masses.

## 5. Checks

- **G1** made-up skies with 0 and 1 come back within 0.12. **G2** the fit describes the pairs (means by seven bins of pull and by group, chance over 0.003). **G3** pairs over 6 a0 with small and with large errors leave the same mean, within 2.5 errors. **G4** near and far pairs (250 pc) agree within 2.5 errors. **G5** the three sets agree (chance over 0.003).
- A failed check: CANNOT TELL, and the check is named.
- Printed, no gate: fs, that is hidden stars over what the census says; 1 would mean that the census alone foretells them.

## 6. Words (WBM1's)

**FAVOURS NEWTON / FAVOURS THE BOOST**: within 2 errors of one and 3 or more from the other, on both footings. **LEANS**: 2 to 3. **CANNOT TELL**: else. **FRAGILE** if a row gives another word. The word belongs to the joint fit of all three sets.

**Rows:** each of the nine mixes of hidden stars; orbit shapes published, round, long; counts of WBM3, steeper, flatter; errors squared times 1.00, 1.68 (2.71 shown, no vote); cut at 1.5, 2.0; **no sign of a companion on either star**; no strong or confirmed sign; near; far; error under 0.05; RUWE under 1.1; heavy half; light half; without 1 to 6 a0; under 15 thousand au; close pairs over 1 thousand au only; each set alone; without the old set; no slope with mass; c = 0 +- 0.25; fs from the sum alone; WBM18's own hidden stars. For rows with fewer pairs the error is widened by what the fit states.

## 7. A second program

Written from this page and plain tables alone by a helper who has not seen the first program's numbers. The word is final only if both agree; if not, CANNOT TELL.

## 8. Seen before writing this

All speeds of the old pairs, by many earlier programs (shares 0.02 to 0.35 by fits, 0.55 to 0.85 against matched pairs); WBM7 and WBM17. The shares of fast pairs of section 2 are on record since WBM6 and were looked at while this model was made. For the sum of section 3: made-up skies only (`known20.out`). On 24 of them for each truth Newton comes back as -0.04 / -0.03 (canonical / alt) and the law as 0.97 / 0.96; one sky scatters by 0.19 / 0.17. The other mixes and cases are being run and go into the result page whatever they say.

## 9. What can still fool it

- Companions at 100 to 300 au too faint to be seen: the census counts them only through its law of mass ratios.
- Why so many tight companions are missing from the lists is not known (Gaia gives many blended stars no parallax). KEEP is one number for all sizes, masses and distances, and near and far pairs ask for different ones.
- Chance pairs among the fast ones would be taken for hidden stars. A mass error that runs with separation. Orbits not in steady state.

## 10. My guess

Share 0.25 +- 0.2 on both: LEANS NEWTON (0.35), FAVOURS NEWTON (0.25), CANNOT TELL (0.3), other (0.1).
