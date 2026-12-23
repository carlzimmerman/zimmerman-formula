# OLR1, second program: the repair with places of your own

Read first: `../FROZEN_CRITERIA.md`. **Do not open** any other file of the parent folder (`olr1_*`, RESULT, DEPARTURES), the folders `new`, `plain`, `run`, `log` of `_external_data/olr1/`, the files `places_*` there, or the git log. If you see one of my numbers by accident, say so.

## What you repair

The two blind programs that made their own lens lists and their own shear sums, with places of your own making:

1. **CLF5's blind program**, `closure_2026_12_22/CLF5_lone_galaxies_weigh_the_clock/blind/` (KiDS; sums in `_external_data/clf5_blind/`).
2. **KWH2's blind program**, `closure_2026_12_22/KWH2B_blind_light_on_a_second_sky/` (DECADE with KiDS; sums in `_external_data/kwh2b/`; for KiDS it reads CLF5's sums in `_external_data/clf5/sums.npz`, whose random points need the repair as well).

A complete copy of the tree is ready for you: `_external_data/olr1/second/` (copy-on-write clones, so nothing you write there touches an original). Its programs find their data inside the copy. Work and write only there and in this folder. Never change anything in the real lane folders or the real `_external_data/clf5`, `clf5_blind`, `kwh2`, `kwh2b`.

## Steps

1. Run both programs in the copy as they are. The stored scores must come back (criteria, check a). `CLF5/blind`: `b_fit.py real`. `KWH2B`: `kwh2b_fit.py real`. Read them first to see which files they need.
2. Write your own place finder. For each lens as many empty places as that program had random points per lens, 0.4 to 1.2 degrees away, on that program's own usable sky, with at least 20 DESI targets within 0.25 degrees. A place is kept if **no DESI target of unknown redshift, down to one magnitude fainter than the lens, lies within 300 kpc of it on the sky at the lens's redshift**. Take the rule from the blind programs' own lens code, not from me. Check that your copy of the rule keeps the lenses themselves. Each place must keep its lens's patch of sky, so that the errors work as before.
3. Print the light and the cross shear round the places per bin and ring, with errors, before you read any repaired score.
4. Put the new random sums in place of the old ones in the copy, in the same format (halves of the random points stay halves), and run the programs unchanged.
5. The same once more with plain places (all of the above but no rule), to see how much the scores move from the choice of points alone.
6. After CLF5's blind scores are out, put them into the lane's joint step by hand or by `clf5_joint.py` in the copy: it takes the milder of two programs. Report your program's own words and scores; do not report the lane's.

## Report

Write `RESULT_SECOND.md` here (short) and keep your programs and outputs here. In under 400 words tell me: light round your places by sky and ring group; for CLF5's blind program words, windows and lowest joint score, old and repaired, both footings; for KWH2B the ordinary halos' chi-square, the scores by stiffness at theta 0.5 (both skies, weakest and main row), the sum and what it would read, old and repaired, both footings; how far plain places move the scores; anything that looks wrong.

Working rules: no commits, no push, no downloads, no edits of README files; at most 4 processes or threads at a time, `nice -n 5`, `OPENBLAS_NUM_THREADS=1`, steps of about a minute each, `python3 -W ignore -B`. No home paths, personal names or chat words in files here. Canonical and alt are never pooled. "Cold" means cold dark energy, never a particle.
