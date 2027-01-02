# TSD1 result: the action's threshold as a surface density of stars DOES NOT SORT lit bodies from unlit ones, on both footings, not fragile. By the letter one check (K1) fails, on a line set too tight; no word depends on it

**In plain words.** FCR1 left one step set by hand: which gas-rich bodies got their gas without its charge. This lane tried the action's own threshold (g = 0.08 a0) in its place, read as the central surface density of a body's stars: 10.33 Msun/pc^2 on alt, 8.55 on canonical, nothing fitted. A body above the line should hold its patch's charge and sit on the law. A body below should hold only FCR1's 5.41 times its stars. It almost works on the two samples it was built from: every SPARC disc is above the line, and 9 of the 12 slow gas-rich ultra-diffuse galaxies are below it (alt). **It breaks on McQuinn 2022's faint rotators.** DDO 125, DDO 183, DDO 53 and DDO 181 have dense stars (15 to 34 Msun/pc^2) and turn at only 0.43 to 0.69 of the law's speed. Three SPARC discs are also slow with dense stars. No line can fix it: at three times the action's value the sort only half works, and SPARC's discs below that line then break.

| | T1: the sort | seen-lit called lit | seen-unlit called unlit | T2: one rule against the law |
|---|---|---|---|---|
| alt | **DOES NOT SORT** | 123 of 123 | 12 of 25 | **ONE RULE HOLDS, FRAGILE** |
| canonical | **DOES NOT SORT** | 126 of 126 | 8 of 22 | **ONE RULE BREAKS ON H, FRAGILE** |

Seen lit: at least 0.80 of the law's speed at the measured radius.

- **By sample (alt, no vote):**
  - SPARC: 118 of 118 lit called lit; 0 of 3 slow ones called unlit (KK98-251, UGC 7125, UGC 9992, at 26 to 52 Msun/pc^2).
  - Ultra-diffuse: 9 of 12 slow ones called unlit. AGC 248945 and AGC 239039 are above the line and slow.
  - Faint rotators: 3 of 10 slow ones called unlit.
- **T1 is not fragile:** every row gives DOES NOT SORT (M/L 0.35 and 0.65, HRC1's stars halved and doubled, seen-lit line 0.70 and 0.90, the faint rotators left out). Even without them, only 0.60 (alt) and 0.54 (canonical) of the slow bodies are called unlit.
- **T2 (chi-square, alt):**
  - SPARC: rule 180.7, the law 180.7.
  - Ultra-diffuse: rule 51.4, law 120.7, Newton 43.8.
  - Faint rotators: rule 78.3, law 114.0.
  - On canonical AGC 114905 (9.91) lies above the line, is called lit, and the ultra-diffuse sample fails (59.7 against 108.9 / 2). The word turns with M/L 0.35 on alt (SPARC) and with HRC1's stars doubled (ultra-diffuse): FRAGILE.
- **Sabotage X1** (three times the line, 31.0 and 25.7 Msun/pc^2): T1 turns to HALF SORTS on both footings (0.96 and 0.80 on alt), and T2 breaks on SPARC. The word turns, so it bites. It also shows that a line set by hand sorts better than the action's line, but only by giving SPARC's dense discs too little charge.

## Checks

K2 and K3 pass. **K1 fails by the letter.** The page asked the SI value and the program's to agree to 1e-6. They agree to 2.5e-4, because the record's a0 of 3490.5 (km/s)^2/kpc is rounded. No body lies within 1 per cent of the line (DEPARTURES.md, 1). The Lean file builds with no sorry: D0/(1 - D0) = 0.08 exactly, the line is positive and scales with a0, a body unlit under the line stays unlit under X1, and being lit is monotone in Sigma0\*.

## What it means for FCR1

- **The step stays set by hand.** The threshold read from stars does not mark which bodies kept their charge. The slow bodies are not one kind by star density: some are diffuse (most ultra-diffuse galaxies), some dense (McQuinn's DDO 125, 183, 53).
- **What the slow bodies share, and the lit ones of the same mass do not, is still unknown.** McQuinn's slow ones are measured only out to 1 to 2 kpc, on rising curves. FCR1's amount (5.41 times the stars) still fits the slow ones better than the law does, where it is applied.
- **What is left to try:** a measured marker that does not come from the stars' density. The gas's oxygen (FMZ1, 3 of 5 galaxies so far, 0.19 dex low) is the one with the right sign.

## Files

FROZEN_CRITERIA.md (committed alone first), tsd1.py, tsd1.out, tsd1_X1.out, DEPARTURES.md, TSD1.lean, build.sh, build.out (empty: no error).

Not blind. At rest. One program. Stellar masses from two methods; the rows stand for that. Satellites are not tested.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
