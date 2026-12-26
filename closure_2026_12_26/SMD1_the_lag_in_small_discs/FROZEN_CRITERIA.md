# SMD1: do gas-rich small discs turn slower at their edge, in discs not read before?

Frozen and committed alone on 26 December 2026, before any speed of these discs is set beside the law or beside gas share. Carl asked for the download and the run.

**The question.** The law of record says that discs of equal ordinary mass turn equally fast, whatever share of it is gas. In measured disc edges the gas-rich ones have come out slower, by about 0.045 dex (10 per cent) for each tenfold rise in gas over stars (SWI2, DSP1; fragile). WKS1 found that this lag seems to be missing in the smallest discs, on 49 curves, and asked for "more discs below 5 x 10^9 suns with measured curves and a wide spread of gas share". This lane reads such discs.

**The discs.** `smd1_discs.csv` (made by `smd1_list.py`, `smd1_fetch.py`, `smd1_light.py`, `smd1_tables.py`, `smd1_store.py`), none of them in the ring store of the earlier gas-share lanes:

| set | discs in the list | curves from | star mass from |
|---|---|---|---|
| W, WALLABY second release | 53 | hydrogen, 30 arcsec beam | DR10 images of the Legacy Surveys, weighed here |
| S, WHISP dwarfs | 17 | Swaters and others 2009 | red light, put on SPARC's scale with 34 dwarfs in both |
| L, LITTLE THINGS | 18 | Oh and others 2015 | as listed there |
| K, LVHIS | 6 | Kirby and others 2012, as filed in PROBES II | H light |
| T, Trachternach and others 2009 | 2 | as filed in PROBES II | as listed there |
| A, Apertif dwarfs | 11 | Siljeg and others 2024 | as listed there |

Of 56 WALLABY images three were set aside by eye, before any speed: two galaxies touching, one under a very bright star, one with a very bright star on its rim. For ten images the disc's outline was taken by the second of two ways, also by eye on the pictures alone.

**What is read.** For each disc, one number: log measured speed at the last ring less log speed the law asks for there, from the stars and the gas (1.33 times hydrogen), with the full field equation's small step. Then one robust line through all discs: one level per group of surveys (W; S; L, K and T; A), one slope with ordinary mass, one slope with log gas over stars. The last is the reading. Made-up discs with the law true, and with a lag of -0.045 true, seen with every listed error, are read by the same line 1,000 times each; their own scatter is matched to the real one. The error quoted is their scatter times 1.15, because whole readings of made-up skies scatter that much more.

**Which discs count.**
- **Q1, the question:** ordinary mass 10^8 to 5 x 10^9 suns, tilt 30 to 85 degrees, last ring at 2 disc lengths or more: 64 discs.
- **Q2:** the same without the upper mass: 95 discs. Is the lag there at all in discs not read before?
- **J:** Q1's discs with the 147 small discs read before. Not fresh, and never quoted as if it were.

**Words**, for each of Q1, Q2 and J and each footing (canonical, alt, never pooled):
- **LAG SHOWS:** 2 errors or more below the law, and within 2 of the lag.
- **LAG ABSENT:** 2 errors or more above the lag, and within 2 of the law.
- **CANNOT TELL:** within 2 of both. **NEITHER:** outside both.

**FRAGILE** if one of the counted ways in `rows()` changes the word: each group of surveys left out; tilt from 40; last ring from 3 disc lengths, or from 3 beams; image and gas tilt within 15 degrees; one level for all; every disc counting the same; the law's simple form; all stars 0.15 dex lighter or heavier. Two more lines (below and above 10^9 suns) are shown and not counted.

**What each word would mean.** Q1 LAG SHOWS: the smallest discs are not spared, WKS1's gap is not repeated, and the law misses in small discs too. Q1 LAG ABSENT: the gap stands on fresh discs; chance, a second scale, and ordinary halos tied to stars all stay possible. Q2 LAG SHOWS or ABSENT: the lag repeats, or does not, in fresh discs of all masses. No word here proves or refutes a theory.

**What it can do, seen beforehand** (`smd1_power.out`, `smd1_alarm.out`, made-up speeds only). Q1 is weak: if the law is true it says CANNOT TELL about 8 times in 10, and the wrong word 1 time in 100; if the lag is true it finds it 2 times in 10. Q2 tells the two apart about half the time. J has an error of about 0.014.

**Known before.**
- An older lane set 14 of the WALLABY discs, and another a wider list, beside the law, by mass and not by gas share (CFG537, CFG584). The words are fresh for gas share, not for level.
- While I looked for column titles, one page of the WHISP table with the speeds of a few discs was on the screen, among them UGC 2023, 2034, 2053, 2455 and 3137. Nothing was computed from it.
- Most small discs are gas-rich. Star-rich ones that are measured far out stay few.
- The tilt of nearly round discs is poorly known; that is in the errors and in one counted way.

**Second program.** Another hand writes its own program from this page and the tables, without mine and without my numbers, before it is told the result. It says its words by these rules. If the two disagree on a word, both are given and the word is not used.

One reading. No rerun on these discs. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
