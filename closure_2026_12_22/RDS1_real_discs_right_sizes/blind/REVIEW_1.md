# RDS1: review of the sharper test's method (addendum A3)

Written before any real-sky output of `rds1_sharp2.py` was opened. Read for it: the frozen rules, addenda 1 to 3, DEPARTURES, the programs, the `check` outputs, the second factor and the first test's words. My own check below reads the real sky with my own program.

**In one line: the inference is sound and leans slightly to the theory's side, but it can hardly tell "ruled out" from "strained". At the least allowed bend its power is about 5, so the word at the line of 5 is close to a coin toss.**

## Findings, heaviest first

1. **The line of 5 sits on the power of the test. (Word unstable, either way.)** The real sky looks like a sky without a bend, so its z is about the power, give or take one. In my program the power at the least allowed bend (0.45) is 3.8 to 5.4. A perfect no-bend sky then lands above or below 5 by luck. In addition, 60 skies give the scatter to 9 per cent, so z = 5 is 5 +- 0.5. "No sky of 60" only shows a chance below about 5 per cent. A 5 here is a Gaussian extrapolation and must be called that.
2. **Errors common to all discs are left out. (Too harsh, unless 0.55 is meant to hold them.)** All errors are drawn disc by disc. A common error (mass scale, share of missing neighbours, TH50/R_d, stiffness, the halo recipe) does not average out. With one common 0.15 dex error of all pulls my z falls from 5.1 to 3.1 at bend 0.45 and from 9.0 to 3.9 at bend 1. If 0.55 is already the allowance for such errors, this counts them twice; the page must say which it is.
3. **Own mass also changes the pull, and A3 leaves that out. (Too harsh, modest.)** In reading S the light discs that carry the test get about 0.19 dex more mass. A heavier disc feels less extra pull from its neighbours: my estimate from the two-body formula is mass to the -0.1 to -0.35. With -0.3 my z at 0.45 goes from 5.1 to 4.2; at 0.55 it stays at 6.2 to 6.3.
4. **The loss factor 0.82. (Too kind, up to 18 per cent of the bend.)** It is a correction for a loss whose cause was not found, taken at its least favourable end, and it is laid on the skies in reading P as well. It is defensible as caution. The program still prints "0.55 of the bend" where the skies carry 0.45: fix the label.
5. **The live halo with a round disc. (Too kind.)** My 2-D check with a flat disc gives live/rigid 6 to 13 per cent higher in most converged discs, and the rigid bend 0 to 14 per cent higher too.
6. **Few discs matter. (Either way.)** Weighted by forecast squared, the effective number of discs is 6, and one disc alone holds 41 per cent in my bends. The likelihood caps such a disc, so the test itself rests on more, but the "strongest 1 per cent out" attack is essential and must be read with the word.
7. **Not blind, and reworked three times.** A2 was unusable after its real T was seen, the slope was mended, the factor was added. No sign of tuning toward a word: the last two changes were made before real skies were run with this program, and the factor favours the theory. But by the lane's own rule the milder word is the headline, and the first test says NO POWER.

## The questions one by one

- **a. True pull given the table's pull: right in form.** The errors were measured with the tables as truth, whose spread is too wide; if errors scale with the pull, the slope should be sb/(sb^2 + k), not (1 - k)/sb. That gives 0.69 / 0.79 / 0.79 in place of 0.71 / 0.75 / 0.74 for the upper three quarters: **0 to 6 per cent too kind**. The lowest quarter (0.31 against 0.59) carries no weight. The strongest tenth of the pulls does not regress more: lane 0.79, mine 0.81. Donors of similar size: fine. Errors shared inside a group (428 discs share one) are drawn apart; sharing them left my z the same within its noise.
- **b. S against P: right, and S is the correct reading** for a measured mass and size. P is too harsh, as the lane says. The shrinkage 0.61 / 0.85 comes back in my program. Taking the kinder of the two is safe.
- **c. Halo mass and scale as scatter about a relation: right**, since they are forecast from the star mass and not measured. The halo follows the shrunk own mass, as it should.
- **d. Made-up skies: exact sign flips are right**, and make the no-bend share a true rank. The skies' bends come from the same distribution as the forecasts, so z measures chance only, not a wrong model (finding 2).
- **e. 60 skies, larger of two scatters: fine for 3, too few for 5.** I would ask for 200 or more skies, and for z above 5 by more than its own error.
- **One attack that failed:** the smooth stand-in for the bends is used outside the range it was made in. Against the lane's own exact program at 2 draws of reading S it is good: within 3 per cent for 90 per cent of discs, the same weighted mean, no weight more than 20 per cent off.

## My own check (canonical, my live halo, the table's halo)

Own bends, own likelihood, 100 forecasts per disc, 3,892 discs. Pull error log-normal, 0.3 dex, pulled toward the sample's average (part kept 0.77), plus a draw of the depths. Bends are put on sign-flipped real shapes, with no loss factor. z is counted as in A3.

| scheme (skies of each kind) | z against 0.45 | z against 0.55 | z against 1 | no-bend skies below the real one (T at 0.55 / at 1) | power at 0.45 / 0.55 |
|---|---|---|---|---|---|
| **reading S, main (120)** | **5.1** | **6.3** | **9.0** | **0.66 / 0.63** | 4.6 / 5.8 |
| reading P (60) | 5.6 | 5.9 | 8.1 | 0.53 / 0.52 | 5.4 / 5.7 |
| S, the lane's slope and left-over (60) | 5.3 | 5.5 | 8.7 | 0.70 / 0.65 | 4.6 / 4.9 |
| S, pull falls with own mass (60) | 4.2 | 6.2 | 7.3 | 0.68 / 0.65 | 3.8 / 5.7 |
| S, errors shared in a group (60) | 6.0 | 5.5 | 9.4 | 0.77 / 0.70 | 5.2 / 4.9 |
| S, common scale error 0.15 dex (60) | 3.1 | 3.2 | 3.9 | 0.83 / 0.75 | 2.7 / 2.9 |

(z against 0.45 and 0.55 use T at 0.55; z against 1 uses T at 1.) No sky with a bend of 0.45 or more reached the real T in any row. That z against 0.45 comes out above z against 0.55 in the "shared" row shows how noisy a z from 60 skies is.

**My reading:** the full bend is excluded by a wide margin if there is no common scale error. The least allowed bend is disfavoured at 4 to 6 errors; I would write "strained, at about 5".

**A weakness of my own check:** my smooth stand-in for the bends is poor for a few very light discs, among them the one with 41 per cent of the squared weight (off by a factor 0.4 in one draw). Truth and forecast share it, so the made-up skies are consistent, but the forecasts for the real sky are wrong for those few.

**Not checked:** alt; the counted halos; heights 0.1 and 0.3; slope 1; i band; strongest discs out; neighbours that move; the stored pulls dA themselves; whether the lane's error sizes (0.3 dex, 30 per cent missing) are right.

**Added after part 2:** the line "one attack that failed" (the stand-in for the bends) is wrong for the lane's first live halo; see `REVIEW_2.md`, fault 1. The 0.83 / 0.75 in the last table row was filled in at the same time, from my own output.
