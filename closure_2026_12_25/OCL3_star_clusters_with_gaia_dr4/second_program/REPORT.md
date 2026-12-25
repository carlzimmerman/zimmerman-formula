# OCL3, second program: report
**Seen by accident:** the memory index and commit titles shown to me at the start say that earlier tests (OCL1, OCL2) found small star clusters slower than the law, one of them "fragile through the masses", with log chances -4.1 / -4.8. No number of OCL3 was seen. I did not lean on them; my lines were fixed before I opened a motion (`LINES.txt`).

## Answer
**The FRESH small clusters move well below the law and somewhat above Newton, but by the frozen words I CANNOT rule the law out with them: one of my two guards against dropped fast stars fails.** The SEEN small ones pass both guards: RULED OUT, with a doubt about that pass (below). The two footings give the same words.

| | clusters / stars | A canonical (e) | A alt (e) | shape | slope with mass | with size | with distance |
|---|---|---|---|---|---|---|---|
| FRESH small | 723 / 30,491 | **0.415 (0.098)** | **0.393 (0.097)** | 2.83 +- 0.03 | +0.18 +- 0.03 | **-0.09 +- 0.05** | +0.03 +- 0.07 |
| SEEN small | 235 / 18,115 | **0.486 (0.088)** | **0.469 (0.087)** | 2.73 +- 0.05 | +0.19 +- 0.07 | -0.54 +- 0.07 | +0.06 +- 0.08 |

Typical width 0.33 km/s (FRESH), 0.32 (SEEN). For a middling cluster (314 suns, 3 pc) Newton asks 0.21, the law 0.68. The mass scale makes up most of e. Fits settle to about 0.01 in A.

## Words
1. **FRESH: CANNOT TELL, both footings.** A lies 5.5 e / 5.7 e below 0.95, and shape passes (my line 2.55, the first program's 2.40), but the size slope fails: it had to be 2 errors below -0.10. **SEEN: RULED OUT, both footings** (5.3 e / 5.6 e, both guards pass). FRAGILE does not apply: no starred row comes under 2 e.
2. **YES, IN PART:** 1,622 clusters, middle log(new / old) -0.218 +- 0.003. This says the listed spreads shrank, not why; member lists changed too.
3. **SOMETHING EXTRA, OF ORDINARY SIZE,** both footings: FRESH 4.3 e / 4.0 e above 0, 2.9 e / 3.2 e below 0.7. SEEN the same.

## Made-up clusters (before the reading)
Newton gives A 0.01 to 0.07, halfway 0.53 to 0.58, the law 1.04 to 1.08, with other doubles or errors 1.3 times too big. Size slopes: Newton -0.45, halfway -0.23, law -0.02. Law clusters cut by the speed the catalogue sees, sharply or softly: A falls to 0.2 to 0.95, shape 2.07 to 2.50, no doubles left, size slope -0.04 to +0.02. So 2.40 is too low for my tool; I used 2.55. A cut made before doubles are added keeps the shape high; only the size slope catches it.

## Rows, FRESH small (A canonical / alt; e below 0.95)
errors under 0.05* 0.32 / 0.30 (5.7 / 6.0); under 0.10* 0.39 / 0.37 (5.5 / 5.8); nearer than 1.4 kpc* 0.43 / 0.41 (5.7 / 5.9); beyond* 0.39 / 0.37 (5.2 / 5.5); older than 100 Myr* 0.26 / 0.25 (6.5 / 6.7); **a quarter of the mass* 0.77 / 0.75 (3.2 / 3.6), the weakest;** membership above one half* 0.40 / 0.38 (5.6 / 5.9); brighter half* 0.41 / 0.39 (5.5 / 5.8); fainter* 0.42 / 0.40 (5.3 / 5.6).
Not starred: half the mass 0.61 / 0.59; inner and outer half both 0.41 / 0.40; along the motion 0.42 / 0.41; **younger than 30 Myr 0.80 / 0.77 (1.9 / 2.4).**

## Attacks (after the reading; no word rests on them)
- **Strongest doubt: the flat slope with size.** FRESH shows -0.09 where halfway clusters give -0.23. Sizes wrong by 0.11 dex only bring that to -0.21; my own sizes from the new members give 0.00. Law clusters with masses off by 0.2 dex would show +0.17 and -0.07, close to what FRESH shows. To reach A 0.4 they must have lost about 65 to 80 per cent of their stars, and the shape (2.83, doubles still there) speaks against a cut on seen speed. Not explained.
- **SEEN's pass rests on its young clusters.** Split by age, those older than 30 Myr have size slopes of -0.12, +0.10 and -0.02 (errors 0.10 to 0.17). I would not lean on SEEN's RULED OUT alone.
- **Age drives the extra.** FRESH A falls from 0.79 (under 30 Myr) to 0.46, 0.30 and 0.21 (over 300 Myr). With straight-line ordered motion (growth, turning) taken out: 0.55, 0.37, 0.21, 0.08; all FRESH 0.28, all SEEN 0.40. Neither the law nor Newton with settled clusters has an age in it; unsettled young clusters do. The extra need not be new gravity.
- More stars, lower A: FRESH with 20 to 30, 30 to 60, over 60 stars: 0.51, 0.39, 0.25. Big clusters: 0.17 (FRESH, 115), 0.32 (SEEN, 89; at most 400 stars each).
- Bright against faint, membership, along against across, errors: none moves A by more than 0.10. Another layout of stars: -0.02.
- Fair to the report? Partly: young clusters alone, or the old spreads (0.092 against 0.054 mas/yr now), look much more like the law. I have not read the report or used its masses.

## Notes
The page's formula pi G M/(96 R) is a slip: it gives 0.097 km/s. The page's own check, 0.1678, needs pi G M/(32 R), which I used. Counts agree with the page (about 720 and 235).
Tool: one space velocity per cluster (3 numbers, member radial velocities included), part across the path, width by likelihood with doubles and strays. Programs `s_*.py`, outputs beside them; the row and word 2 in `s_rows2` repeat `s_rows`. For some minutes two of my processes ran side by side.
