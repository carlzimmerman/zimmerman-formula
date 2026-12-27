# WLR1: what the full WALLABY survey has made public, and what it holds for the gas-lag test

26 December 2026. A count. INFORMATION ONLY: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Footings never pooled. **No speed was set beside the law here.**

## Word
**The sky maps are public. The list of galaxies and the rotation curves are not.** So no new disc can be read from the full survey today without making the curves ourselves. **57 curves of the old pilot survey, on disk already, have never been read by gas share.**

## What is public (asked of the archives on 26 December)

| | public? |
|---|---|
| Full survey, hydrogen maps (30 arcsec, 16 hours a tile) | **yes:** 120 tiles, 102 with both halves, the last on 7 December 2026; 60 of the 102 were completed in 2026 |
| Full survey, list of hydrogen galaxies | **no.** The CSIRO archive holds the pilot's five tables only; the Canadian archive has not changed since September 2024 |
| Full survey, rotation curves | **no.** The team's newsletter 24 tells of about 800 (pilot included) and more than 8,000 sources, for team members, with a first public part still to be timed |
| Pilot, both phases | yes, since 2022 and 2024: 2,419 sources, 236 curves |

The newsletter was read through a search engine's extracts; the team's site could not be reached from here. One map is about 550 GB. Cutting out single galaxies is possible, but the archive asks for a login (an OPAL account).

## What the public tiles should hold (`wlr1_count.py`, `wlr1_rich.py`, `wlr1_cover.py`)
An older survey, HIPASS, lists the bright hydrogen galaxies in these tiles. The pilot shows what share of such galaxies gave a curve this test can use (tilt 30 to 85 degrees, three rings or more, a good fit): 79 of 146, and 1.71 fainter discs for each of those.

| public tiles, both halves, off the Milky Way | HIPASS galaxies | usable discs expected, HIPASS list alone | with the fainter ones | with star pictures too |
|---|---|---|---|---|
| inner 4 x 4 degrees, full depth (1,633 sq deg) | 216 | 109 | 295 | **about 280** |
| with the rims, half depth in places (2,944 sq deg) | 396 | 201 | 544 | about 510, at most |

- **Gas-rich:** in the pilot 42 in 100 of the discs weighed hold more gas than stars; in these tiles, by atlas light, 44 in 100. The heavy discs left out of that count are poorer in gas, so a third to two fifths: **about 100 gas-rich discs**.
- Below 10^9 suns only about 5 to 8 in 100: some 15 to 20 discs. The smallest discs stay few.
- Hardly any was used before: three discs of the older lanes were found in these tiles. 83 of 497 names could not be placed with the lists on disk, so a few more are possible.
- **What it could do:** SMD2 had an error of 0.026 from 93 discs. 280 like them would give about 0.015: a lag of 0.065 would stand out at about 4 errors, one of 0.045 at 3. Scaled by numbers alone, not tried on made-up skies. Faults they share (star masses, tilt) do not shrink.

The number of fainter discs is the weak point: the pilot looked at crowded fields. The 109 does not lean on it.

## 57 pilot curves never read by gas share (`wlr1_left.py`)
The gas-share lanes took 56 WALLABY discs that the galaxy atlas holds, and SMD1 took 56 with gas below 5 x 10^9 suns. Off the Milky Way 169 are usable. **The other 57 all hold more gas than SMD1's limit, and 53 of them are missing from the atlas** (`wlr1_why.py`). Four are in it (UGC 8153, UGC 8204, NGC 4527, NGC 4666); why the older store dropped them was not looked up, and must be before they are read. The 57 are public, on disk, and all have star pictures.

- Distances 40 to 111 Mpc (middle two thirds), so the fault SMD2 mended hardly touches them.
- They are none of the nearest dwarfs on which SMD2 leans.
- By rough light for 38 of them: mostly star-rich, 7 with more gas than stars, spread in gas share 0.67. (Tried on 34 discs weighed from pictures: 0.17 scatter.)
- By numbers alone they would give an error of about 0.03, nearly what SMD2 had, on discs it did not use.
- **Limits:** heavy discs only, so they say nothing on small ones. Few gas-rich. Half reach less than 3 beams. An older lane (CFG537) set 30 of them beside the law, by level and not by gas share, so they are fresh for the slope and not for the level.

**Added the same day, after the discs were read ([SMD3](../SMD3_the_pilot_discs_left/RESULT.md)).** The error of 0.03 was too hopeful: on made-up speeds it is 0.041, and the readings gave 0.053 and 0.041. The spread in gas share is 0.35 with weighed pictures, not 0.67, and at like mass 0.25. The four atlas discs were dropped by the older store only because the atlas has no sound light for them. 54 were used; alone they CANNOT TELL.

## Next, if wanted
1. Read the 57: 57 small pictures from the Legacy Surveys, the recipe and rules of SMD1 and SMD2, frozen first, and a blind second program.
2. The full survey: wait for the team's first public part, or make our own curves from cut-outs (login needed; our ring program must first give back the pilot's curves).

Sources: CSIRO ASKAP Science Data Archive and Canadian Astronomy Data Centre (queries in `wlr1_ask.py`); WALLABY newsletter 24; HIPASS (Meyer and others 2004, Wong and others 2006); Siena Galaxy Atlas 2020; Legacy Surveys DR10; WALLABY pilot releases (Westmeier and others 2022, Deg and others 2022, Murugeshan and others 2024).
