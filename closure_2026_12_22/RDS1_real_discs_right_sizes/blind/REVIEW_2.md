# RDS1: review of the sharper test's words (addendum A3)

Written after `REVIEW_1.md`, with the outputs on disk at about 19:20 on 2026-12-22. The word files are from 19:05; attack runs were still being added.

## Do the words follow from the rules?

| | the lane's word | follows? | would I sign? |
|---|---|---|---|
| A, canonical | STRAINED, FRAGILE (3.9 errors, power 3.5) | yes | yes, as the second test's word |
| A, alt | STRAINED (4.1, power 4.0) | not yet: none of the three FRAGILE attacks was joined | only with FRAGILE: strongest 1 per cent out, live 2, reading S gives 2.5 at power 3.2, NOT DECIDED |
| B (TTG1), canonical | NO POWER (kindest amount c5: 2.6, power 2.2) | yes | yes |
| B (TTG1), alt | NO POWER (c5: 2.1, power 1.9) | yes | yes |

**Headline: NO POWER, in all four.** Addenda A2 and A3 say the milder of the two tests is the headline, and the first test says NO POWER everywhere. "STRAINED" may stand beside it, never in its place. Alt c1 reads RULED OUT (5.3 at power 5.1): I would not quote that alone, by finding 1 of `REVIEW_1.md`.

All shares of no-bend skies below the real one lie between 0.12 and 0.85, so no run I read is unusable (planted controls aside, where 0 is expected). The planted bends behave: none is called ruled out, and all sit within 2.1 errors of the skies with the whole bend.

## Found in the outputs

1. **A fault in the smooth stand-in for the bends, first live halo only. (Too kind; sets no main word.)** It is the exponential of a quadratic, and for a few discs it runs away. In one sky it gives a disc a shape of 72 where the lane's own exact program gives 3e-7.
   - Seen in the outputs: canonical c5, live 1, errors x 1.5 has a mean T of -4e13. Canonical table, live 1, errors x 1.5 has a scatter of 144. Canonical table, live 1, height 0.1 is 1.0 error from the full bend where its neighbours say 8 to 10.
   - In my trial skies, canonical: with errors x 1.5 it hits 1 disc per sky (table) and 4 (c5); with the normal errors 0.02 and 0.17. The second live halo is clean in every trial.
   - All twelve main words are set by live 2, so they stand. **The quoted attack "table errors x 1.5: 0.3 errors (live 1)" is not valid.** FRAGILE survives without it: live 2 has power 0.9 there.
   - Mend: cap the stand-in at the range of the exact bends, or use exact bends for such discs, and run the live 1 cases again.
   - `REVIEW_1.md` says the attack on the stand-in failed. That rested on 2 draws and is wrong for live 1.
2. **The check did not pass as A3 froze it.** Two of five lines say FAIL (0.84 and 0.85 against 0.85 to 1.15), and A3 says it "must pass before a word is used". The words rest on DEPARTURES 8 instead. The file times bear out that this was written before the first real run (18:30 against 18:40). The page must say it openly.
3. **The label is wrong.** "0.55 of the bend" is 0.45 in every made-up sky (0.55 x 0.82).
4. **Power is 1.9 to 5.1 in the twelve cases that set the words.** The distances from the bend follow the power, as finding 1 of `REVIEW_1.md` expects. The words measure how sharp the test is more than what the sky says. What the sky says is the same everywhere: it looks like a sky without a bend.
5. **MUTATE:** no output of the swapped run was on disk. It should be run before the page is final.

## Against my own numbers

Canonical, table's halo, live, reading S: mine 5.1 errors from a bend of 0.45, power 4.6; the lane 4.4 (live 1) and 3.9 (live 2), power 4.4 and 3.5. From the full bend: mine 9.0; the lane 8.7 and 7.2, with its full bend lowered to 0.82. The two agree within what 60 skies can tell. Mine is a little sharper; I did not trace why.

## What I would write

> The measured discs look like discs without a bend. If the errors of the tables are as assumed and none is common to all discs, the full forecast bend is 6 to 9 errors away with the table's halos, and the smallest bend we would accept is about 4 errors away. The test frozen first had no power, so no word is claimed. With table errors 1.5 times larger the second test has no power either.

**Not checked:** the runs that came in after 19:20, the counted halos and alt with my own program, the first test's fits, and the pulls dA themselves.
