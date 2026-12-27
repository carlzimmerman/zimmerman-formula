# WBM27: how heavy are companions at 25 to 100 au, counted where Gaia DR4 shows them apart?

Written 2026-12-26, committed before any mass ratio or brightness difference of these companions was looked at. **Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED.** kappa = 1/2, 5.41 and L* are FITTED. Canonical and alt are never pooled. No motion of a wide pair is read in this lane.

## 1. Why

The largest error of our last wide-pair reading (WBM21 A1) is the weight of the hidden companions. Its old law, q^-0.9, was fitted beyond 100 au, and that slope sits on the edge the fit was allowed (-0.9), which was not noticed then. WBM23 measured 104 companions at 3 to 100 au in older surveys and found them heavier. But only 45 of the 104 are at 30 to 100 au, they lean lighter (-0.40 +- 0.27) than the close ones (+0.62), and WBM23 put ONE law on all separations. Near the Sun Gaia shows such companions as stars of their own, hundreds of them.

## 2. What is counted

- **Stars:** our local DR4 table, nearer than 70 pc, distance error under 2 per cent, MG 4 to 12 on the main sequence: 57,276.
- **Companions:** a fainter Gaia star at the same distance (6 errors + 10 per cent), 1.3 arcsec or more away, 25 to 1,000 au on the sky, less than 7 mag fainter. Counts: 68 at 25 to 50 au, 632 at 50 to 100, 1,229 at 100 to 200, 1,492 at 200 to 500, 877 at 500 to 1,000; at places moved by one degree 0, 0, 0, 3, 2. Given its separation, whether a companion is far enough on the sky depends on the star's distance only, not on its mass.
- **How well Gaia shows them** (`sight.out`), from 34,000 unrelated neighbours of 5 million stars: complete from 2 arcsec on to 7 mag; at 1.2 to 1.5 arcsec 0.6 +- 0.2 and 0.5 +- 0.2 for 4 to 6 mag. **Under 1.2 arcsec it cannot be measured this way:** there 10 to 100 times more neighbours at "another distance" are found than chance allows, which are companions with wrong distances. So nothing under 1.3 arcsec is used.
- **Mass ratio** q: both masses from MG with the reading's own relation, the companion at the star's distance. Smallest q counted for a star: the largest of 0.1, 0.08 suns over its mass, and the q that is 7 mag fainter.

## 3. The number

The reading's own form, q^g and a share t of near twins (over 0.9), fitted with WBM23's program (`wbm23_law.py`), in each step of separation. **S = share of companions (0.1 to 1) with over half their star's mass, for stars of 0.4 to 1.0 suns and separations of 25 to 100 au.** Foretold by the old law 0.35; by WBM23's one law 0.59; WBM23's own 30 to 100 au row 0.48 +- 0.06.

Error: the fit's, and half the range over these rows, in quadrature: 2 arcsec or more only; without companions whose colour looks like a white dwarf's; less than 5 mag fainter only; masses of the companions 10 per cent up and down.

## 4. Checks

- **K1** planted laws (g -0.9, -0.4, 0.1) come back within 0.03 in S on made-up samples with these stars' limits.
- **K2** the law describes the five bins of q in 25 to 100 au (chance over 0.01); if not, the counted share, corrected bin by bin for each star's limit, is used and said.
- **K3** stars under 40 pc and beyond agree in S within 2.5 errors (100 to 500 au, where both have many).
- A failed K1 or K3: CANNOT TELL.

## 5. Words

- **AS THE OLD LAW:** S within 2 errors of 0.35 and 3 or more from 0.59. **HEAVY, AS WBM23 SAID:** within 2 of 0.59 and 3 or more from 0.35. **BETWEEN:** 3 or more from both, and between them. Else **CANNOT TELL**.
- **FRAGILE** if a row changes the word. Rows: those of section 3; all masses; 0.2 to 0.4 suns; 50 to 100 au only.
- Beside it, no word: the run with separation, S(25 to 100) - S(100 to 500), in errors.

## 6. What it does to the reading (no real pair is read)

A law in three zones: under 30 au WBM23's 3 to 30 au row (g +0.62, t 0), 30 to 100 au this lane's 25 to 100 au fit, over 100 au this lane's 100 to 500 au fit, all for stars of 0.4 to 1.0 suns. Then WBM23's section again: 24 made-up skies for each truth and footing with this law, read with the old law and with the row "hidden stars heavy"; way 1 (between A1's own rows) and way 2 (the bias taken out). Error as in WBM23, with this law's error in place of WBM23's (half the step between the zones' slopes one error down and one error up, all together).

- It is an added line under A1, in place of WBM23's, **not a new vote**; the map's joint word does not change. Words by distance as in WBM23: LEANS NEWTON and so on. The line is quoted whatever it says.

## 7. What can still fool it

Unresolved doubles among the stars or their companions (a companion that is itself double looks heavier). White dwarfs, which weigh about 0.6 suns and look faint. The stars here are single or double by any chance; ours have a wide partner as well. Separation on the sky is not the size of the orbit.

## 8. A second program

Written from this page alone by a helper who has not seen the first program's numbers. If the two differ in S by more than one error, the word is CANNOT TELL.

## 9. My guess

S = 0.46 +- 0.04, BETWEEN. The reading moves back a little, to 0.31 / 0.26, LEANS NEWTON.
