UPHELD WITH CORRECTIONS. The numbers come back from a second program and both words stand, but only for the published version with a flat prior added; the principle as the frozen page words it has no best kappa at all, and the page says too much in four places.

2026-12-22. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED. Footings are never pooled.

## The second program

`second.py` was written from the paper (hep-th/0702115, text read) and from `PLAN.md`. The main case ran before `cep.py`, `cep.out` or `RESULT.md` was opened, and has not changed since. One bug of mine, in the old Hopkins-Beacom fit after today, was mended afterwards, so that line is not blind.

| main case | canonical: CEP | second | alt: CEP | second |
|---|---|---|---|---|
| median | 0.368 | 0.368 | 0.154 | 0.155 |
| 68 per cent | 0.137 to 1.11 | 0.137 to 1.11 | 0.076 to 0.355 | 0.076 to 0.355 |
| 95 per cent | 0.055 to 4.5 | 0.055 to 4.5 | 0.035 to 1.18 | 0.035 to 1.19 |
| ours or more | 41.8 % | 42.2 % | 14.5 % | 14.6 % |
| 2-error window | 17.6 % | 17.9 % | 11.3 % | 11.4 % |

The paper's own medians come back at 1.08 and 1.12 times the printed ones (CEP: 1.08, 1.16). A rerun of `cep.py` gives `cep.out` exactly.

## The seven attacks

1. **Diamond: right.** Lower cone from the big bang (the paper does this in place of reheating), upper cone the event horizon, comoving volume. Largest volume 11.55 t_L at 0.231 t_L; four-volume goes as t_L^2. Putting radiation back moves the median by 2 per cent (0.352 to 0.346, without the halo factor).
2. **Change of variable and prior: right.** Weight per ln(rho) is rho dS; medians and ranges do not care which variable is used. The most likely value does: 0.342 per ln(kappa), 0.121 per unit of kappa. The upper end does not hang on star formation after today (4.4 against 4.0 if it stops now).
3. **Alt: a fair reading, but it answers another question.** See correction 3.
4. **Closed form: right to 2 per cent.** The true condition is the peak of rho times V_c, not of V_c. For stars all at one time it lies at 0.235 t_L, factor 12.3 in place of 12.5. It is luck that it falls so near the edge. The peak is flat: 90 per cent of its height from 0.22 to 0.40 t_L.
5. **"a0 does not matter to the entropy": right for a larger a0 only.** See correction 5.
6. **Word:** PROBABLE RANGE follows the rule set in `PLAN.md`, and OBS used it the same way. It needs correction 1.
7. **A version with a0 free: it exists, and it does not rescue kappa.** See correction 6.

## Corrections, with the wording wanted

1. **First line.** Replace by: "CEP: PROBABLE RANGE (canonical), PROBABLE RANGE (alt), for the published version, which adds a flat prior. The principle as our frozen page words it, most entropy and nothing else, gives NO SELECTION: the entropy only grows as the vacuum energy falls to zero. If regions are weighted by the entropy made in them, our vacuum density is ordinary. Kappa only repeats this, because a0 is put in."
   Drop "explains the vacuum's density": a range a factor of 66 wide in density (68 per cent), with a chosen prior, makes it unsurprising and explains no value.

2. **Say that a0 drops out.** Add under the table: "On canonical the chance of a kappa above ours is just the chance of a vacuum energy below ours. Any other a0 would do equally well." OBS says this; CEP does not.

3. **Alt.** Add: "On alt a constant a0 means that kappa changes with time inside one region, so this column mixes where we are with when we look. In our own region half of the entropy is made before 5.0 Gyr, when kappa is 0.18, and only 3 per cent after today. Read at a fixed 13.8 Gyr, alt gives the canonical chance again (42 per cent), because it is the same ranking. If observers come 3, 5 or 8 Gyr after the entropy, the chance is 21, 27 or 38 per cent." The named case stays the main one, since it was named first, and every reading keeps ours inside 95 per cent. (The three delay figures are without the halo factor; with no delay that gives 14.1.)
   The same 3 per cent belongs on canonical as a caveat: "our kappa is ordinary, our date is not." With a delay of 5 Gyr it is 14 per cent.

4. **A wrong number.** "The galaxy law's time c/a0 is about ten times the time of the stars" is wrong. It is 111/4.07 = 27 times. Write: "kappa = 1 would mean that c/a0 is 12.5 times the time of the stars; as measured it is 27 times." Add to the closed form: "exact factor for one sharp star time 12.3; the peak is flat."

5. **"Nothing picks a0."** The page's own table has a shallow top near ten times our a0 (1.05), and a fall below ours that `RESULT.md` leaves out: 0.78 at a tenth, 0.40 at a hundredth. Write: "Small a0 is mildly disfavoured. Large a0 is not cut off, so no range for a0 follows: NO SELECTION, with a soft lower limit." OBS found the same.

6. **The version left out.** Add to (c): "Stars could follow the turning time of a disc in the law, N V/a0, instead of its collapse. With the density held, the entropy then has a top in a0. For 1e11 Msun it falls at the measured a0 if N is 26 to 51, depending on the shape of the star history. The usual gas-use rate (N about 59) gives kappa 0.55 to 1.4 on canonical. This is no hit: N is measured in galaxies, the mass is chosen (kappa goes as M^(1/3)), and the shape moves the answer by a factor of 2.5. As a0 grows without limit 30 to 46 per cent of the top remains, so a prior flat in ln(a0) gives no range." The last point holds for posit S too (CEP: 29 per cent) and is the real reason why no version of this kind can fix a0: a burst at the very start still leaves long-lived stars that shine through the diamond.

7. **The geometry is a choice as strong as the prior.** Add: "Without the lower cone (the causal patch) the median is 0.90 on canonical, chance 67 per cent; alt 0.16, 16 per cent. Counting observers per unit of matter gives 0.09." So canonical runs over a factor of 10 with the way of counting, and "the diamond does not make us rare" is a property of that choice. The numbers stand already in `cep_ALTERED.out`.

8. **Not checked.** Replace "No independent second program" by a pointer to this folder.

## What stands without change
The table of the answer; part (a); "that is no hit"; "0.460 looks striking and is not"; posit S (collapse constant 2.10 found again; top at 0.20 t_L on a coarse grid against 0.22); all gate grades P0 to P7. No word becomes better than PROBABLE RANGE.

## Not checked by me
The two OBS-based cases (stars in the law's or usual wells) and the black hole lines were read, not recomputed. The gas-use rate of 0.017 per radian of turning (Kennicutt 1998) and the Madau and Dickinson fit are from memory. The other objections in the literature were not read.

Values of kappa made here: the main case and seven variants (four of them also CEP's), two old histories, eight readings under attack 1 to 3, four for the closed form, and fifteen for a0 free, good and bad. None is offered as a result.

Files: `second.py`, `second.out`, `attack.py`, `attack.out` (about 2 minutes on a loaded machine), `late.py`, `late.out`.
