# WCP1 result: our own program GIVES THE CURVES BACK on 23 pilot galaxies of WALLABY; one curve goes badly wrong at its edge, and low tilts read fast

27 December 2026. First step of a fresh test of the gas-share lag on the full WALLABY survey, on Carl's request. Rules and programs were committed before any curve of ours was set beside a published one (commit 41a413887b). Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L\* are FITTED. **Nothing here is set beside the law, and no gas share is used.**

## Word: GIVES THE CURVES BACK
32 galaxies with a raw cube on disk and a published curve: 28 fitted, 23 usable by the rules, 4 too small to fit.

| speed at the last common ring, ours over theirs | found | allowed |
|---|---|---|
| middle | -0.006 dex | 0.02 |
| scatter from the median miss | 0.025 | 0.05 |
| before the tilt: middle, scatter | -0.002, 0.014 | 0.015, 0.04 |
| off by more than 0.15 dex | 1 of 23 | 10 per cent |

## What the word hides (`wcp1_after.out`; after the fact, no words)
- **The scatter used by the rule is blind to outliers.** The plain root mean square is 0.081, and 0.048 without the worst.
- **The worst, J125548+041805, is our fault:** at a factor of two too fast at the edge. Its outer rings fall to 16 km/s and then leap to 199, which no disc does. The rule for the last good ring looks at gas only and let it pass. The lag test reads just that ring, so this must be mended first.
- **Tilts below 45 degrees:** 6 galaxies, ours faster by 0.053 in the middle. Ours are the more face-on there; which program is right is not known. From 45 degrees up the middle is -0.006 and the scatter 0.016.
- Our curves reach 0.82 as far as theirs in the middle, and never past 24 rings.
- Agreement is between two programs on the same cubes; it does not prove either right.

## What it means for the full survey
`wcp1_targets.csv` lists 216 HIPASS galaxies in the public tiles, not in the pilot; cut-outs of about 2.5 GB. They need an OPAL login, which only Carl can make. The four-ring rule is stricter than WLR1's three, so fewer than its 109 may be usable. The fainter galaxies in WLR1's count of 280 are not listed yet.

## Owed before any new speed is read
1. A guard against an edge that runs away, tried on made-up galaxies and checked on pilot cubes **not used here** (public, small, not on disk).
2. A rule for tilts below 45 degrees.
3. The lag test's own rules and its power on made-up speeds, frozen alone.

Files: `FROZEN_CRITERIA.md`, `wcp1_fit.py`, `wcp1_fake*.py`, `fake_*.jsonl`, `wcp1_pilot.py`, `wcp1_pilot.out`, `pilot_*.json`, `wcp1_after.out`, `wcp1_targets.*`. Data: WALLABY pilot releases (Westmeier and others 2022, Deg and others 2022, Murugeshan and others 2024), HIPASS.

**Added the same night:** the edge was mended and tried on 30 unseen pilot galaxies in [WCP2](../WCP2_wallaby_edge_guard/RESULT.md): DOES NOT HOLD. The full survey is not to be read with either program.
