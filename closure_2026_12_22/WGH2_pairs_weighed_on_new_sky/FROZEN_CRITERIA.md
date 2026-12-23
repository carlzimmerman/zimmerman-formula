# WGH2 frozen criteria: how heavy are lone pairs of galaxies, on a sky where nobody here has weighed them?

2026-12-22, 23:06 EST, on Carl's request for closure. Committed alone, before any program of this lane and before any shear round a pair was read on this sky by this session. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2) are graded apart, never pooled. Cold dark energy, never a particle. No download.

## 1. Why

The closing page (`../CLR1_closing_rule/RESULT.md`, 8a96a4fc7e) names one measurement that decides: the lensing weight of lone pairs. WGH1 has 0.876 +- 0.127 of the simulated halos on KiDS (blind 0.852 +- 0.112), but its old sky says 0.73 and its fresh sky 1.20. Near 1.1 or 1.2 two verdicts turn: the pairs' floor for one clock equally stiff everywhere (KTP1: above 1.08 canonical, 1.14 alt, at that error), and the strain on the clock that is soft where it is held (KWH1). By the closing rule either would turn the closing word into NOT CLOSED, ONE NAMED WINDOW.

## 2. Known before

- All of WGH1, KTP1, KWH1, OFC2 and the two tables of the closing page (what each weight would do).
- On DECADE, by other lanes: lone galaxies read 0.656 +- 0.064 of the simulation (WFI7), the near source bins lower than the far ones (0.50 +- 0.08, 0.77 +- 0.06); the same lenses read 0.88 +- 0.16 (crowded galaxies) and 0.90 +- 0.12 (single ones) of KiDS. So a weight below KiDS's is more likely than one above.
- Counted here, positions only: 2,814 pairs (349 near, 657 middle, 1,808 far) on 1,430 square degrees outside KiDS.
- SUP2 reads the same sky for another question (do pairs add up?). No number of this lane goes to it, or into a commit, before its own early reading is committed.

## 3. Data

- **Shapes:** the 375 blocks of DECADE that SUP2 had on disk at 23:02 (27.9 million shapes, names in `blocks.txt`), read only. Response, shear bias, source redshifts per bin (DES Y3's published distributions stretched to DECADE's means) and the sign of the second shape number exactly as WFI7 (its addendum A1, functions of `wfi7_new.py`). A bin counts if its mean redshift is more than 0.2 behind the lens.
- **Pairs:** WGH1's rules unchanged (MGP1's: log star mass 10.6 to 11.4, within 0.5 dex, 50 to 500 kpc, 1000 km/s, lone; groups z 0.02 to 0.13, to 0.20, to 0.30). Both members on usable DECADE sky, KiDS cells cut out, DESI targets in all eight directions round both within 0.25 degrees.
- **Model:** WGH1's stored signal of the simulated pairs, weighted to these pairs in distance and total star mass.

## 4. Measurement

- Shear round both members, 11 rings from 60 to 630 kpc, 20 random points per member in the same strip of sky; random signal taken off; divided by the pairs' own source weights.
- **Extra sources** (galaxies near the pair taken for background; WFI7's addendum A2): per group, bin and ring the shear sums are multiplied by C / H. C = sources round the pairs over random points, divided by the same in the ring 630 to 1000 kpc. H = the share of sources that a galaxy's own light leaves visible, from WFI7's light galaxies.
- **alpha** = sum of w y over sum of w T, w = T / variance from the cross shear, fixed before y is read.
- **Error:** the larger of a jackknife (20 strips) and a bootstrap over pairs; 3 per cent for calibration; half the range over three halo recipes; half of what the extra-source step does; half the difference between two shapes of the source redshifts. In quadrature.
- **Joined:** KiDS (0.876 +- 0.127) and DECADE, weighted by their errors; the part they share (halo recipes) is added in full afterwards. If they differ by more than 3 joint errors: NOT EVALUABLE.

## 5. Words, per footing, at the joined weight

- **W1, the clock soft where it is held** (lone galaxies' light with lone pairs, KWH1's stored runs and score, `clr1_weight.py`): least joint count below 3 **OPEN AGAIN**; 3 to 5 **ONLY STRAINED**; 5 or more **STAYS SHUT**.
- **W2, one clock equally stiff everywhere** (KTP1's stored runs and score at 2 per Mpc): 5 or more **FLOOR STANDS**; below 5 **FLOOR LOWERED**.
- **The closing word** is then given by `clr1_rule.py` with these two words in place of KWH1's and KTP1's.
- Printed beside, no vote: both with clusters, OFC2's joint count, DECADE alone.
- **Lane word:** **THE CLOSING WORD STAYS**, or **NOT CLOSED, ONE NAMED WINDOW** (which clock, which footing), or NOT EVALUABLE.
- **FRAGILE** if one of these rows turns a word, each joined with KiDS in the same way: two far source bins only; sources behind z + 0.3; no extra-source step; the other shape of source redshifts; each galaxy with its own mass as model; the blind weight of WGH1 for KiDS. Reported, not counted: near, middle, far; north, south; rings within 250 and beyond 160 kpc; pair distance below and above 200 kpc; both red, not both red; light and heavy half.

## 6. Checks before the signal is printed

(a) The model planted source by source comes back within 0.02. (b) Cross shear: 0 within 3 errors, chi-square p above 0.01. (c) The extra-source step changes the planted answer by less than 0.10. (d) MUTATE, random points in place of the pairs, separate output: 0 within 3 errors. (e) Known answer: the same program on KiDS with WGH1's pairs gives 0.876 back within 0.02. (f) Noise forecast printed. If (a), (b), (d) or (e) fails: NOT EVALUABLE until understood in the open.

## 7. Blind second program

Another agent gets this page, the raw blocks, the catalogue and WGH1's stored model, not this lane's programs or numbers. It writes its own pair finder, shear sums, random points and handling of extra sources. Joined with WGH1's blind weight (0.852 +- 0.112). If its words differ, the milder one counts (the one that shuts less) and the lane is FRAGILE.

## 8. What it cannot decide

- A fault shared by both surveys, such as source distances that are off in the same way (lane WFI17 is on it), moves both weights together. If WFI17 ends with a factor, this lane's words are printed again with it, as information.
- By the closing page's tables even a weight twice as exact hardly shuts the clock that is soft where it is held. This lane can open a door; it can hardly close one.
- A weight near 1 is what ordinary halos forecast. It is no evidence for form B.

## 9. Expected, written now

DECADE alone 0.6 to 1.05: 0.75; above 1.2: 0.07. Joined error about 0.09. W1 ONLY STRAINED on both footings 0.85, OPEN AGAIN on canonical 0.08. W2 FLOOR STANDS on both 0.85. The closing word stays 0.88.

Termination line: WGH2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
