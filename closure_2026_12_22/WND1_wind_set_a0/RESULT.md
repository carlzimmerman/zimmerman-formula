# WND1: is a0 set by winds from young stars? BREAKS on gas-rich galaxies. kappa stays FITTED

2026-12-22. Criteria `FROZEN_CRITERIA.md` (94f18d23df, committed alone before any script). Not blind: the outcome was guessed beforehand (BREAKS 0.85). No independent review yet.
Information only; adopts nothing; no gate word moves. Footings are never pooled.

## Verdict

**BREAKS (M, G) on both footings.** This was the one ordinary reason for a0 at hand that is local and fast: gravity is Newton's, galaxies have normal cold halos, and winds from young stars carry gas away until a fixed share is left.
It does give an a0 that is nearly the same in galaxies of one star share, a0 = (10 alpha^4 H/f_b)(V + s Q), and of the right size. But it ties a0 to the share s of a galaxy's ordinary matter that is stars, and real galaxies show no such tie.

| row | result | word |
|---|---|---|
| N number | kappa 0.34 to 4.2 (canonical), 0.28 to 3.5 (alt): the winds' strength is known only within a factor 12. The measured mean needs Q = 219 / 218 km/s, kappa 1/2 needs 254 / 339 | SCALE ONLY |
| M galaxies | 123 SPARC galaxies: one constant a0 scatters by 0.256 dex, the wind model at its best (Q = 891 km/s) by 0.265. D = -9.04 against a line of -9 | WORSE, on the line |
| G gas share | log a0 against log star share at fixed speed: data -0.03 +- 0.13, model +0.77 | **EXCLUDED, 6.1 errors** |
| Z redshift | +0.13 dex from z 0 to 1, inside A0ZB3's range (graded NON-DIAGNOSTIC) | INSIDE |

**What carries the word is G.** It stays at 5.7 to 6.6 errors with other star weights, a stricter inclination cut, one halo shape, energy-driven winds and an added speed. M moves between D = +2.7 and -42 with the same choices, so M alone would decide nothing.
Weak point of G: star share and speed go together in this sample. Only 5 star-rich galaxies (share above 0.6) turn below 130 km/s, so the slope at fixed speed leans on a straight-line fit.

## What is left of the idea

- If winds are counted per mass of ordinary matter kept, gas included, the tie to the star share goes away (D = -8.2: no better than a constant, which has as many free numbers). But then galaxies that made few stars must have lost as much gas as galaxies that made many. No reason for that is known here; gas kept from ever falling in would be one.
- The push of young stars as a direct source of a0 (Grudic and others 2020, https://arxiv.org/abs/1910.06345) gives kappa of at least 2.1 / 1.8 from their own 4e-10 m/s^2, four times too much. Their paper calls the estimate rough and gives only the weak-pull limit.
- **Corrected here:** stars forming with efficiency g/(g + g_c) look like form B, b = g^2/(g + a0). That holds only if gas is all the mass at the start. With a cold part kept it is not form B for any first gas share below 1 (Lean, `toy_not_formB`).

A break here says nothing in favour of kappa = 1/2. It says that the tight galaxy law, gas-rich dwarfs included, does not follow from winds in this plain form.

## Checks

- Mock galaxies: model A is found again (Q 299 for 300 km/s, D +187), a constant a0 is told apart (D -199). The altered run (star shares shuffled) loses it and exits 1, as wanted.
- Lean: 4 theorems (the budget, growth with star share, how near to constant, the toy), 4 wrong copies proved false, standard axioms only. They certify the algebra, not the premises. `bash compile.sh`.
- `python3 wnd1.py` repeats every number. Inputs: SPARC table 1 (Lelli and others 2016), halo shapes of Dutton and Maccio 2014, wind strengths as listed in the criteria (rounded, from the literature as known before; the 1000 to 3000 km/s for supernovae was not looked up again).

Departures: none in the rules. Beside the word, the median comparison at 50 to 130 km/s was added after the numbers were seen (36 gas-rich against 5 star-rich: -9.89 and -9.80; the model wants -9.97 and -9.70).

Register row K869.
