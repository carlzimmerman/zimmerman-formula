# DFE1, second program: report

2026-12-25. Written blind to the first program. Rules: `RULES_B.md`, sealed 17:05 in `SEAL.json`, before any width seen was set beside a width the law asks for. Reading: `dfe1b.out`, `dfe1b.json`. Attack: `attack_b.out`.

## The word
**CANNOT TELL, FRAGILE, on both footings.** One voting row turns it, the same on both: with no allowance for lines too wide to be found, it is TWO PUZZLES.

| log10 of speed seen over the law's | canonical | alt |
|---|---|---|
| **1. gas share:** listed U (94) | -0.183 +- 0.064 | -0.165 +- 0.082 |
| line of the 2,211 others at U's place | -0.038 +- 0.007 | -0.065 +- 0.007 |
| gap (0.03 in the error) | -0.145 +- 0.071, CANNOT TELL | -0.100 +- 0.087, CANNOT TELL |
| **2. with spread of stars:** listed U (82) | -0.144 +- 0.093 | -0.180 +- 0.091 |
| plane of the 955 others at U's place | -0.020 +- 0.011 | -0.043 +- 0.010 |
| gap | -0.124 +- 0.099, CANNOT TELL | -0.138 +- 0.096, CANNOT TELL |

Slopes of the others, canonical / alt:
- gas share, per tenfold: -0.057 +- 0.009 / -0.058 +- 0.009
- mass, per tenfold: -0.003 +- 0.017 / +0.003 +- 0.017
- with spread of stars beside them: gas share -0.062 +- 0.014 / -0.065 +- 0.014; mass -0.028 +- 0.023 / -0.029 +- 0.022; spread of stars +0.004 +- 0.004 / +0.003 +- 0.004 per mag

## Why it cannot tell
Not for want of a gap, but because the listed ones may spread more widely in speed. Half of them sit so near the noise that a line 1.8 times wider would be lost. A group with a wide spread shows only its narrow lines. My rules leave that spread free for each group (to 0.25 dex), and the listed ones like 0.13 to 0.16 where the others have 0.08.
- One spread for all, 0.085, 0.11 or 0.14 dex: **TWO PUZZLES** each time on both footings, gaps -0.16 to -0.21, 2.9 to 4.2 errors. The others do not like 0.11 or 0.14.
- The listed ones do sit on the others' line if their spread is 0.17 to 0.20 dex, twice the others'. That fits a little worse, not much, and loses about two lines for each one found, against 1.3 as fitted.

**Same line and same spread is ruled out at about 4 errors.** Which of the two differs, my program cannot say.

## The attack
- **Twins** (each listed one beside its 8 nearest others in gas share, mass, axis ratio and distance, so the same tilts by shape and the same loss of wide lines): the listed lines are narrower by 0.166 +- 0.026 dex, 0.03 for what cannot cancel not in it; 52 of 64 are slower than their twins. 30 of the 94 have no near twins.
- **Others as diffuse as the listed ones** (178; 24.3 mag up, 1.5 kpc up): on the law, -0.004 +- 0.010 canonical, -0.021 +- 0.010 alt, and on the line of the not diffuse (+0.006, +0.002, +- 0.033). Those of them with the listed ones' gas share (65): -0.029 and -0.043 +- 0.017. **So spread of stars by itself slows nobody.** They are flatter in the pictures (0.49 against 0.65).
- **No axis ratios at all.** Listed against all others: widths -0.270 +- 0.022 dex, tilts not allowed for. All diffuse, listed or not, against the not diffuse (mean axis ratio 0.53 on both sides): -0.061 +- 0.020. Unlisted diffuse alone: +0.005 +- 0.016. So the diffuse as one group are at most a little slow; the slowness sits in the listed ones.
- **Slow tail of the others?** In part. 38 of 94 fall in the slowest fifth of what the others' line allows, 59 in the slowest two fifths; the fast end is not empty (14 in the fastest fifth). Among others of like mass and gas share 31 are in the slowest tenth, beside 22 listed. Put back among the others, the listed ones move the line by 0.003 canonical and 0.013 alt.
- **Tilts.** The listed ones would be on the line if their middle sin(tilt) were about 0.70 (44 degrees; read between two runs). The random-tilt value is 0.87 and gives a gap of -0.145 +- 0.049 (canonical), -0.155 +- 0.049 (alt).
- **Thin discs (0.2)** cut the gap to -0.08 and -0.07; the pictures of the listed ones ask for thick ones (0.5, near the edge of what I allow).
- Star masses on McGaugh's scale, own pictures for the listed ones, spread of stars moved by 0.5 mag: no change of word.
- **Pictures.** 68 of the 94 listed ones have SDSS pictures that Durbala et al. flag as poor; none of my others do. The 318 others with poor pictures sit lower (-0.085 +- 0.016 canonical, -0.104 alt, against -0.044 and -0.057). Set beside those alone the gap falls to -0.08 and -0.09.

## Weak points
- **My power table in `RULES_B.md` is too rosy.** Its made-up listed galaxies had more signal, so more room for wide lines, than the real ones. With real-like signals (24 skies each, made after the reading) a true 0.17 low is called BELOW THE LINE in 12 and CANNOT TELL in 12, never ON; a true line in gas share is called ON in 19, CANNOT TELL in 5, never BELOW. So CANNOT TELL here says little against two puzzles.
- The fit asks only for even places in ten bins; a full likelihood should hold the spread better than mine does.
- The others are not fitted well (evenness 24 and 33 canonical, 16 and 32 alt, where 8 is good), so their small errors are too small. The 0.03 covers that for the gap, not for the slopes.
- The skies use my own line builder and do not test it.
- The chain is short: the same fit gives the listed level between -0.16 and -0.20 with errors of 0.06 to 0.08. Rows with errors above 0.15 carry no news.
- Star masses and sizes of the listed ones come from RAW10's images, those of the others from SDSS and the atlas.
- Zhou et al.'s galaxies were taken out and not read.

## Slips and how they were found
1. A fit ran off its table in the first 45 skies (one error of 0.8). Repaired before the seal; new skies made.
2. The too-good signals above. Found after the reading, when the real errors came out twice the made-up ones. The program and the word were not touched.
3. In the attack I first put signal and distance both in the others' line. With mass they give the width itself (slopes of -1.5 and -2.6 gave it away). Marked VOID; distance alone changes nothing (alt).
4. In the attack a cut at signal 9 was first read with the loss still set at 6.5. Marked VOID and done again.

## The rules page, where I read it otherwise
- It names fourteen voting rows, not fifteen, as I count them.
- "Star masses from the same pictures" does not hold for the listed ones: Durbala et al. give a Taylor mass for 31 of the 115. With the McGaugh mass as stand-in I get the page's 92; with their own light 94. "The same faults sit on both sides" is weaker for the same reason.
- Counts: 94, 2,211 and 955 against 92, 2,440 and 889. With the stand-in the others are 2,523. The rest I could not explain. As diffuse as the listed: 178 against some 150.
- On the Taylor scale the listed ones hold 18 times more gas than stars, not ten.
- Its power table should be checked for my slip 2: do its made-up listed galaxies sit as near to signal 6.5 as the real ones? The room for wider lines, (signal / 6.5) squared, has quartiles 1.3, 1.8, 2.7.

DFE1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
