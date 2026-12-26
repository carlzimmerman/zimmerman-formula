# WKS1, second program: rules, written before any real reading

2026-12-25. Written blind to the first program. From its lane only `FROZEN_CRITERIA.md` was opened. Known before: that page, and the published results of WOG1, DSP1 and CGS1. Information only; adopts nothing.

## The question
With what does the weight w of gas in the law's extra pull run: PLACE (length, time, ordinary density), GALAXY (speed, whole mass), PULL, nothing, or can no single one do it?

## The method: a likelihood, disc by disc, ring by ring, companion by companion
Speed squared = Newton's pull of all matter + [law(stars + w gas) less Newton(stars + w gas)].

**Shape of w.** A smooth step, not the page's ramp: w = 1 / (1 + exp(-L)), L a straight line in log X. The two free numbers of each kind are L at the low and at the high end of the range of X (2nd to 98th per cent of the witnesses' own places, no speed used). 939 pairs are tried for each kind: gentle runs and constants (23 x 23 values of L from -12 to 12), and steps at 41 places with 5 steepnesses, both signs. A constant has one free number. X uses the ordinary mass inside r, for "mass" the whole disc's.

**What is compared.** Each number's miss less what a weight predicts for that very disc, ring or companion. Listed star masses carry a random error (0.12 dex; curves 0.10 to 0.15); every prediction is the mean over the true masses that can lie behind the listed ones.

| witness | what is free, without a price | own errors |
|---|---|---|
| FASHI 8,824 and ALFALFA 3,634 widths | a level and a slope with mass for each survey and 0.25 dex of ordinary mass | spread read from the discs in each of 6 mass steps; far discs count less (cut at 1.5 spreads) |
| measured curves, 403 discs, 2,937 rings | a level for each survey, 4 mass steps and 5 places; slopes with mass and with the ordinary pull in each mass step and place | one disc's rings hang together: own level 0.045, tilt, warp 0.03, slow waves 0.03, 0.014 a ring, star and gas mass, distance; then scaled to the spread seen |
| companions, 10,446 of 6,893 hosts | a level for each 0.2 dex of host mass, inside and outside 150 kpc, slopes with mass and distance inside these; the share of strangers in 36 cells | a Gaussian on a flat floor, 25 km/s of error; blown up to the spread between hosts or 40 Mpc cubes |

So only what goes with gas share at one mass and place speaks. Rings start at 0.25 of the last radius and at 0.8 disc lengths. Companions pass through CGS1's reading line (read = 0.908 true + 0.0115 x gas share).

**Common errors** are 32 extra terms, each with its own size: stars heavier 0.10; their slope with mass 0.03; star masses leaning on gas share 0.07 (all three shared by all witnesses); size of the star error; hydrogen flux 0.06; gas of the curves 0.04; distances 0.02; ring 0.05; leans of ring, gas and star layout; slope of each survey's width rule; its lean; a lean of 0.015 for each survey in each of 6 mass steps, because the surveys disagree about the shape; companions 0.012 together, 0.010 inside less outside, 0.025 in their hosts' gas; and bends (gas share squared): star masses 0.10, each survey's widths 0.03.

All of this is made straight at a fit with free slopes, so chi-square is a plain sum. Differences in chi-square between weights are what counts; its height means nothing.

## Words, each footing by itself, never pooled
Score = lowest chi-square + 2 for each free number (4 for a kind, 2 for a constant). A group's score is its best kind's. "Left" = within 4 of the best group.

**"Misses by more than 3 errors":** take the best of all (kinds and constant). Beside it give every one of 36 cells (2 surveys x 6 mass steps; 4 mass steps x 5 places; companions 2 mass steps x inside / outside 150 kpc) a free slope on gas share. The drop in chi-square is set against 36 less the free numbers of the best, and turned into errors as a two-sided chance of a Gaussian.

First that holds:
1. **NO SINGLE SCALE MAKES THIS RUN**: the miss is above 3 errors.
2. **NO SCALE CALLED FOR**: the constant's score is within 4 of the best kind's.
3. **IT RUNS WITH THE PLACE / GALAXY / PULL**: one group left.
4. **LEFT: x OR y**: two left. **CANNOT TELL**: all three.

## Counted rows (19), FRAGILE if one changes the word
FASHI's widths out; ALFALFA's out; all widths out; curves out; companions out; SPARC's curves alone; discs below 10^9 out; width discs above 10^11 out; rings inside 0.6 of the last out; hosts with nothing big within 1,000 kpc; companions beyond 4 arcmin; red discs out of FASHI; all stars 0.2 dex heavier; weight from -1 to 3; weight on all the gas's pull; star masses lean twice as much; no gap between the surveys; twice the gap; only the 36 straight slopes on gas share speak, as on the page.

## Shown, no vote
Chi-square of each kind; w at both ends; ordinary halos by star mass (Moster, lensing, Behroozi) with no free number; the best q in r ~ M^q; each witness alone.

## Made-up skies
Planted with the page's straight ramp, not this program's step, and with every common error drawn from its size; bad discs and strangers put in (`wks1b_power.out`). Canonical, 40 skies of each; alt with 20 agrees.

| truth | word, in 100 skies | true group within 4 of the best |
|---|---|---|
| sharp step in length, time, density | PLACE 98 to 100 | 100 |
| sharp step in speed, mass | GALAXY 98 to 100 | 100 |
| sharp step in pull | PULL 98 | 100 |
| gentle ramp in length | PLACE 42, PLACE OR GALAXY 35, PLACE OR PULL 12 | 98 |
| gentle ramp in speed, mass | GALAXY 60 to 68, PLACE OR GALAXY 22 to 30, NO SCALE 2 to 10 | 100 |
| gentle ramp in pull | PULL 52, PLACE OR PULL 20, NO SCALE 18 | 95 |
| constant 0.3 / constant 1 | NO SCALE CALLED FOR 92 / 82 | |
| **ordinary halos, Moster** | PLACE OR GALAXY 58, NO SINGLE SCALE 25, GALAXY 10, PLACE 8 | |
| **ordinary halos, lensing** | PLACE OR GALAXY 60, PLACE 28, NO SINGLE SCALE 5 | |

- Planted scales come back. Masses, gas and distances drawn one by one for each disc give the same (40 skies, 8 of each, with a constant or a sharp step in length, mass or pull: every constant read as such within 0.1 in the mean, every step's own kind best).
- A true constant is called something else in 8 to 18 of 100: a step has many places to sit, and the price of 2 does not pay for all.
- **Ordinary halos, which have no weight in them, nearly always look like a scale.** So a scale named here is no proof of one. Beside halos the best scale is then worse by 70 to 80 in chi-square, and with a true scale halos are worse by 75 to 200. So the two can be told apart, though much of that rests on bends in gas share, not on the straight slope; the last counted row shows the straight slopes alone.
- A miss above 3 errors comes by chance in 0 to 3 of 100.

WKS1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
