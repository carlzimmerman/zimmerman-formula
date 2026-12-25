# Page for the writer of the second program (SUR1)

## 0. What you may not open
Nothing in the folder above but `../FROZEN_CRITERIA.md` (not `sur1_lib.py` or any other program there: write your own). No other `closure_*` folder but your own `second_program/` folders of SND2, RFS1 and ALS1 in `closure_2026_12_23/`. No RESULT.md, no memory folder, no git command. Write only in this folder. If you meet a number for these slopes by accident, say it on the first line.

## 1. Question
Does a0 follow the local expansion rate, the local total density, or the depth of the well a galaxy sits in? The criteria hold the rules, the variables, the errors, the words and the rows.

## 2. Do
1. Your own map and discs. From the map's light overdensity dl (4 Mpc/h): dm = dl x 0.43 / 0.516, never below -0.9. E = log10 of (1 + 0.258 (1 - (1 + dm)^(2/3))), the bracket never below 0.3. T = 0.5 log10(0.3 (1 + dm) + 0.7). Depth: solve for the potential whose slope is the map's velocity; P = 87.3 x (flow potential in km/s x Mpc/h, outside flow . place included) / 10^6. Sign check: P must be larger in rich superclusters than in voids. sigma: slope on 0.5 log10(1 + dm).
2. One joint robust fit (no pulling in of misses beforehand). Before any real reading: misses dealt out again give 0; each rule planted into the RAW line widths (a change of log speed of 0.22 x change of log a0, carried back through your own rule from width to speed) comes back; say what share.
3. Slopes, four errors, total errors, words, both footings; the rows; sigma.
4. Attacks of your own: what could hide a rule of this size?
5. **Beside this:** plant 0.1 dex x (cosine to Zhou's direction) and 0.045 x (speed / 600)^2 into the raw widths and run your ALS1 and RFS1 programs on them as they were: what share comes back? One line each.

## 3. Report
`REPORT.md`, at most 45 lines, plain English, answer first; programs `s_*.py` with outputs; slow steps about a minute; no home paths, names or e-mail addresses; files over 1 MB to `_external_data/sur1b/`.
