# CEIL1 RESULT: is the law a ceiling?

Frozen word (CRITERIA.md, committed before the run): SUPPORTED on both footings.
Red team, after the word: the support is ONE galaxy. Read as NOT DECIDED, leaning against a hard ceiling.

| footing | N | gamma | null 2.5% | up >3 sigma | down >3 sigma | intrinsic scatter |
|---|---|---|---|---|---|---|
| a0 = 0.94e-10 | 99 | -0.660 | -0.474 | 5 | 7 | 0.129 dex |
| a0 = 1.13e-10 | 105 | -0.696 | -0.462 | 5 | 8 | 0.123 dex |

Power check bites (one-sided 0.15 dex deficits give median gamma -0.51).

Red team (ceil1_redteam.py, ceil1_redteam.out):
- Drop CamB alone: gamma -0.21 / -0.28, inside the null (-0.48 / -0.46). The lean is CamB.
- Deepest points only (gN < 0.05 a0, 48 / 62 galaxies): gamma -0.15 / -0.19, no lean.
- Against the law itself (not the median): 6 / 4 galaxies sit ABOVE it by more than 3 sigma,
  where Gaussian errors expect 0.13. A hard ceiling at the law is broken by NGC 2915, UGC 6667,
  NGC 24, UGC 8286, F571-8 unless the catalogue errors are too small by about 1.5 to 2.
- At a0 = 0.94e-10 the tails are even: 12 galaxies above the law by >0.2 dex, 12 below.

Reading. The scatter about the law is two-sided (0.12 to 0.13 dex beyond the errors). The data
do not show a ceiling. A cold field with a ceiling on its core surface density is not supported
by SPARC, and the law is not the ceiling. If the ceiling exists it sits above the law, and then
the law is an average, not the state galaxies reach.
Information only; adopts nothing.
