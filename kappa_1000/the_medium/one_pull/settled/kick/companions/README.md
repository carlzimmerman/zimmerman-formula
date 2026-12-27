# Do the companions of small galaxies feel the kick? (26 December 2026)

**NARROWED. The kick of 150 km/s survives its companions, but not in every form. Two of the four ways I tried to write it build a wall round small galaxies that no companion could cross, and real companions are there: those two are OUT, in two programs. If companions feel the whole kick, their speeds CANNOT TELL at 150 km/s (FRAGILE). By the clock's own energy they should not: a galaxy that brings its own settled zone ends up with no kick. A larger kick felt in full does badly; that was seen afterwards and has no vote.**

Rule, forecasts and lines first: [LINE_COMPANIONS.md](LINE_COMPANIONS.md) (5fe5b42ba9, before the speeds were read). No second reader. Information only; adopts nothing; no gate word moves; kappa = 1/2 and 5.41 FITTED; footings never pooled.

## Correction to the page before

[The kick's page](../README.md) said that anything falling into a small galaxy's zone should move at 150 km/s or more inside. Wrong for galaxies, too strong for the rest.

- **A companion with its own settled zone gains nothing in the end.** The energy counts the volume of all settled zones, and that goes with the mass inside them. The companion cashed this in when it settled itself. Falling in, it gives up its own zone and makes the host's larger by as much. Checked by two sums ([own_zone.out](own_zone.out), [second_zone.out](second_zone.out)).
- **Loose matter, gas for instance, gets the full kick.**
- **Seen from here the full kick is a modest effect.** The speeds of companions of the smallest hosts read 1.6 instead of 1.2 to 1.3, not twice as fast: the kick points at the galaxy, we see one direction of three, and it is lost again on the way out.

## Result

About 7,000 companions inside the zones of lone galaxies of 10^9 to 10^11.1 Msun (some 1,000 of them round hosts below 10^10.2), DESI and SDSS speeds.

| way to write the kick, 150 km/s | what it does to a settled companion | canonical | alt | program two |
|---|---|---|---|---|
| tide = its middle value | wall | **OUT** | **OUT** | OUT |
| tide = mean of largest and middle | wall for small galaxies | **OUT** | **OUT** | OUT |
| three quarters largest | a little faster near the edge | ALLOWED | ALLOWED | not run |
| largest | faster near the edge, nothing left inside | ALLOWED | ALLOWED | not run |
| full kick on everything | up to half faster | ALLOWED, 1.8 errors off | STRAINED, 2.2 | ALLOWED on both |
| no kick at all | | ALLOWED | ALLOWED | ALLOWED |

- **The walls:** companions per area are 5.6 +- 0.3 times as many at 0.25 to 0.75 of the zone as at 1.5 to 2.5 (program two 5.4). The walls ask for less than about 1.2.
- **The speeds,** level read (1 = the no-kick tables; strangers push it up):

| hosts, log mass | 9-10.2 | 10.2-10.7 | 10.7-11.1 |
|---|---|---|---|
| no kick should read | 1.27 | 1.19 | 1.19 |
| full kick should read | 1.62 | 1.39 | 1.38 |
| **the sky, canonical / alt** | **1.30 / 1.25** | **1.30 / 1.25** | **1.25 / 1.20** |

Share of the full kick the companions feel: **+0.19 +- 0.45 / +0.01 +- 0.45** ([read.out](read.out)). Program two, own pull, tracers, list and number: +1.3 +- 0.7 / +1.0 +- 0.7 ([second_sum.out](second_sum.out)). The two agree within 1.4 errors, and neither can tell.

- **FRAGILE by the letter:** the word for the full kick changes in 12 of 24 rows. Many of those rows were unfair: I had set a cut sample beside the forecast for the uncut one. Done again like for like ([like.out](like.out), after the reading) the share is +0.1 to +0.7 / -0.1 to +0.6, full kick ALLOWED or STRAINED, never OUT.

## Larger kicks (no vote, canonical)

The page before liked 200 to 300 km/s, because it serves every normally gathered galaxy and leaves clusters alone.

| kick, km/s | felt in full by companions | on the second program's list | own zone, largest / three quarters |
|---|---|---|---|
| 150 | 1.7 errors off | 0.9 | fine |
| 200 | 2.6 | 1.7 | fine |
| 300 | **3.7** | 2.9 | fine (chi-square 5.5 / 1.0 for 3) |

So a kick of 300 needs the companions to be spared, as the energy says they are. ([faster.out](faster.out))

## What it does and does not say

- The kick is not ruled out by companions. It is no longer free either: near the edge the tide must be read mostly by its largest value. The place between the mean and three quarters was not searched.
- **No evidence for the kick.** No kick at all fits as well (0.9 / 0.5 for 3).
- Most matter reaches a galaxy in lumps that have settled zones of their own. My runs gave the kick to all of it, so they had too much of it. The light also fits with no kick ([settled](../../README.md)), so that word should not hang on this. Not run.
- What would test the full kick is loose matter falling into small galaxies: gas would hit at 150 km/s and heat. Not looked into.

## Weak spots

- **The levels lean on simulated strangers.** Three boxes (TNG100, TNG300, EAGLE) say how much galaxies falling in from outside widen the speeds. Their lightest galaxies are heavier than most real companions.
- Round tracers, no braking, no breaking up. I took companions of 3 per cent of the host; they weigh perhaps 1 to 30.
- Companions of the heavier hosts were known from CGS1 and CSL1 to be about as fast as the law says.
- Program two's list gives levels 0.05 to 0.1 higher than program one's ([cross.out](cross.out)); its number feels strangers more. It shares the boxes' pair lists with program one.
- My first runs for 200 and 300 km/s had silently run 150 again (the script lost its argument). Seen because every digit agreed; mended, run again. The 150 runs were right.

## Files

`own_zone.py [table]` (what a companion gains), `fields.py [v_k [footing]]` (the pull over time from `../kick.c`), `tracers.c`, `sky.py` (the companions), `companions.py tables|forecast|power|read`, `made_skies.py <box>`, after the reading `like.py`, `cross.py`; `second_companions.py zone|sky|fields|tracers|made|sum`. Runs outside git in `_external_data/kick_companions`.
