# PRH1 result: do halos have pressure?

**Word by the frozen rules: CANNOT TELL.** Read once, 2026-12-23. All four frozen checks passed.
Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. No footing enters.

## What was read

The same DESI hosts were weighed twice: by bent light (KiDS and DECADE) and by the speeds of their companions. Cold matter gives the same pull both ways, S' = 1, after dividing by what the same program reads in two simulated universes.

| log star mass of the host | hosts | companions | S on the sky | S0 (UniverseMachine / TNG300) | S' = S / S0 |
|---|---|---|---|---|---|
| 10.6 to 10.9 | 45,465 | 1,387 | 5.8 +- 6.0 | 1.36 / 1.14 | no use |
| 10.9 to 11.2 | 41,654 | 6,779 | 2.00 +- 0.37 | 1.44 / 1.19 | 1.53 +- 0.29 |
| 11.2 to 11.5 | 17,742 | 11,943 | 1.82 +- 0.20 | 1.39 / 1.19 | 1.42 +- 0.17 |
| 11.5 to 11.8 | 2,539 | 5,402 | 1.64 +- 0.24 | 1.34 / 1.19 | 1.30 +- 0.20 |
| 11.8 to 12.6 | 106 | 513 | 1.85 +- 1.10 | 1.11 / 1.37 | 1.50 +- 0.91 |

**Joint: S' = 1.42 +- 0.18** (ln S' = +0.348 +- 0.085 chance +- 0.096 common), that is 2.7 errors from 1. Companions feel about 40 per cent more pull than light does.
KiDS alone ln S' +0.454 +- 0.106, DECADE alone +0.295 +- 0.100 (chance only). No trend with halo mass (-0.19 +- 0.21 per dex). Every variant keeps the sign (+0.27 to +0.50).

**A gap in the frozen rule decides the word, and it must be said with it.** The rule was written in w, and w runs away as S' nears 2: here w = +0.48 +- 0.41. The page does not say where the error E is taken. Both programs were written before the reading to take it at the measured S', which gives CANNOT TELL. Taken at S' = 1, E would be 0.09 and the word would have been PRESSURE SEEN. Neither word is a good summary. The plain statement is: **light and motion differ, by 2.7 errors here and 4.2 in the blind program, and the zero point is too weak to call it pressure.**

**Check 6, named as the page asks: the sky's hosts are not like the boxes' hosts.** At equal star mass and redshift they have 0.55 to 0.65 (10.9 to 11.2), 0.42 to 0.55 (11.2 to 11.5) and 0.32 to 0.40 (11.5 to 11.8) times the companions of UniverseMachine's, and 0.21 to 0.54 times TNG300's (`prh1_check6.out`). Part is missing redshifts. Their halos also weigh 0.15 to 0.35 dex less by light, while the companions' speeds are ordinary.

## After the fact, no vote: a plain cause that would do

If star mass is a looser guide to the halo than the boxes assume, more hosts are not the true centres and light halos are mixed with heavy ones. Both push S' up. The boxes contain this, but only as much as their star-mass noise (0.12 dex) makes.

It can be measured without light: how far the host sits from the median speed of its own companions, in units of their spread (systems of 5 or more; boxes thinned to the sky's number of companions, `prh1_after3.py`).

| class | sky | UniverseMachine, noise 0.12 / 0.2 / 0.3 / 0.4 dex | TNG300, same |
|---|---|---|---|
| 11.2 to 11.5 | 0.80 +- 0.06 | 0.71 / 0.74 / 0.76 / 0.87 | 0.62 / 0.64 / 0.64 / 0.70 |
| 11.5 to 11.8 | 0.62 +- 0.05 | 0.52 / 0.55 / 0.65 / 0.72 | 0.47 / 0.43 / 0.46 / 0.48 |

The sky's hosts swing more than the boxes' do: 1.5 and 2.1 errors against UniverseMachine at 0.12, about 3 against TNG300. Where UniverseMachine swings as much as the sky, its own S0 is 1.84 and 1.47, and S' becomes 0.99 +- 0.19 and 1.12 +- 0.17: nothing left over. More noise also brings the number of companions, the weight by light and the flat light profile towards the sky's, all in the same direction.

**Likely, not proven.** TNG300 never swings as much as the sky. A noise of 0.3 to 0.4 dex is large for star masses alone. False centres by themselves would not do: at 0.4 dex they hold 0.23 to 0.32 of UniverseMachine's companions, and the blind program's straight-line estimate asks for about 0.6; the rest comes from true centres, whose S0 also rises (1.23 to 1.56 in the class 11.2 to 11.5). Splitting the sky's hosts into still and moving ones is too noisy to settle it (`prh1_after2.out`).

## What it means

- **Not evidence of pressure, and not a measurement of zero.** Light and motion do differ on the same halos, by more than these simulated universes make on their own.
- The earlier hint in our record (WFI16: 1.41 +- 0.27 for lone galaxies, light at 0.7 of motion) comes back at the same size with several times the companions: 1.42 +- 0.18. The two share part of their sky and method, so this is not an independent proof. It is what a loose tie between star mass and halo would make.
- **A simulated universe where nothing is wrong reads S = 1.1 to 1.4 with this method.** A ratio of speeds to light must never be quoted without such a zero point.
- On the side that matters for form B: dark energy that kept its push inside halos would make S' smaller than 1. With UniverseMachine's zero point at the sky's own swing, S' stays above 0.79 at 2 errors, so stuff that still pushes makes up less than about 12 per cent of these halos' weight (after the fact, no vote). Form B already says its cold share has lost its push; ordinary cold dark matter says the same, so this chooses nothing between them.

## What would settle it

Centres that do not lean on the heaviest galaxy: X-ray centres (eROSITA groups and clusters), or a zero point from boxes made to have the sky's companions, light and swing at once. More sky of the same kind will not help: the common error is already the larger one.

## Traps found

- TNG lists a central galaxy's velocity as the mean of its whole halo; companions then look 15 to 25 per cent too light. Centres must move as their cores do (known from TNG1; it nearly caught this lane too).
- Check 2 as frozen would have failed by chance with 5 random points per host (AMENDMENT_A1.md, before the reading).

## Blind second program

Written by another worker from the frozen page alone, own stacking, light fit, Jeans step and speeds (`blind_repeat/BLIND_RESULT.md`).

| | this program | blind |
|---|---|---|
| joint ln S' | +0.348 +- 0.085 +- 0.096 | +0.438 +- 0.068 +- 0.080 |
| S' | 1.42 | 1.55 |
| KiDS / DECADE alone | +0.454 / +0.295 | +0.301 / +0.480 |
| word | CANNOT TELL | CANNOT TELL |

**AGREES** by the frozen line (difference 0.09, line 0.12, same word). It found the gap in the rule and named check 6 before we did. Its S0 is lower (1.15 to 1.27) because it leaves out companions heavier than the host at all speeds. The two programs rank the two skies the other way round, so nothing should be read into KiDS against DECADE. It had seen our S0 (printed in the frozen page) and one commit title, no sky number.

Files: `prh1_hosts.py`, `prh1_box.py`, `prh1_shear.py`, `prh1_fit.py`, `prh1_forecast.py`, `prh1_read.py` (frozen), `prh1_after*.py` (after the fact). Frozen criteria committed alone as 8f86f6a066.
