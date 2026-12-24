# WBM4: how round are the orbits of the widest pairs?

Information only: adopts nothing, moves no gate word; the registered label stays UNDECIDED. kappa = 1/2, 5.41 and L* are FITTED. Footings are never pooled.
The aim is to break WBM2's shapes, not to defend them.

## Question

WBM2 reads from directions alone a share of eccentricities e^alpha with alpha = 1.40, 1.56, 1.02, 0.84 at 0.6, 2.5, 8, 20 thousand au ("ours"). Hwang, Ting and
Zakamska (arXiv:2111.01789, table 1, DR3) have 1.30, 1.32, 1.17 at 1.8, 5.6, 17.8 thousand au ("published"). Which holds for our pairs, and why do they differ?

## Pairs

- **Own:** `U_main`, `R_main` (2 to 30 thousand au) and the close pairs `cU`, `cR` (0.3 to 2), as in WBM2.
- **Fresh:** the DR3 catalogue of El-Badry, Rix and Heintz on disk, the one the published trend was measured on. Both stars on the main sequence, under 500 pc,
  0.3 to 30 thousand au, chance of being unrelated under 0.01, RUWE under 1.4, parallax known to 1 in 20, masses as in the own pairs, and the own pairs' cut on the error of the scaled speed. No star
  within 2 arcsec of a star of an own pair. Fresh for our curve, NOT for the published one.

## Method

1. **Full angle.** psi folded to 0 to 90 degrees, 9 bins, in WBM2's bins of separation. Made-up pairs: WBM2's engine with every cut, noise, hidden stars in 0.179 and WBM3's orbit
   sizes, stored with their eccentricity, so that any law of e can be put on by weights. Fit by likelihood: alpha(s) with WBM2's four corners. Then, in three ranges of separation (0.3 to 2, 2 to 4.5, 4.5 to 30),
   two more parts: nearly circular (e under 0.3) and very eccentric (e over 0.95). A gain of 11.8 or more in -2 ln L for the two parts in any range = "not one power law".
   Effect on the middle speed: Newton skies with the freed law beside the power law.
2. **Fakes,** each as a change of alpha at 8 and 20 thousand au: motion errors 1.2 and 1.5 times the quoted; plain instead of vector subtraction; chance pairs (1 per cent below and 5 per cent
   above 11 thousand au put in); hidden stars none, 0.373, slow only; no cut on fast pairs in the made-up skies; no cut on the parallax difference, and a tight one (1.5 errors) on the pairs; the Galaxy's
   tide (integrated orbits, 5 Gyr; a real change, not a fake).
   **Decisive splits** at fixed separation, 4.5 to 30 thousand au, each half against made-up pairs with the same split: motion error over orbital speed, size of the frame error, distance, galactic latitude, ecliptic
   latitude, line-of-sight speed known or not, RUWE, brightness, parallax difference. Nine splits: a difference of 3 errors or more counts as a fake found, 2 to 3 is named.
3. **The published recipe.** Our records hold the paper's table and a summary, not its list of cuts. So the copy has: plain subtraction, no noise model, no cuts in the made-up pairs, chance under 0.1, its bins, one
   alpha per bin. The one unknown that may matter, a cut on motion over its error, is tried at none, 3 and 5. Order of steps, fixed: published recipe on the whole DR3 catalogue; the same on our own pairs with DR3 motions;
   DR4 motions; vector subtraction; noise and cuts in the made-up pairs; full angle; our corners.
4. **Boosted law.** Orbits integrated in a central pull that is Newton's times gamma(y)^2, gamma the registered shape and target on each footing, with e and size from the turning points. (a) alpha read with Newton's
   orbits from boosted pairs. (b) Speeds of such pairs against the shortcut used so far (Newton's orbit, speed times gamma). (c) A pull that is not round (outside field of the Galaxy): does it, or the tide, wash the shapes toward
   alpha = 1 in a few Gyr?
5. **Speeds.** WBM3's skies and reading with the best shapes and their errors. Share of the law's boost = residual from Newton / distance of the two skies, error with the registered systematic errors, near, far, together, each footing. Rows:
   ours, the refit, own and fresh joined, freed law of e, published, boosted orbits integrated and shapes read with them.

## Words

D = -2 ln L of a curve minus that of the free four corners on the same pairs. A curve may move within its own errors (paid for as a Gaussian), with the shifts of the fakes found in part 2 added to the errors.

- **NEITHER:** on own or fresh pairs both curves have D of 9 or more; or "not one power law" and it moves gamma by 0.02 or more.
- **OUR SHAPES HOLD:** published curve on own pairs D of 9 or more, 4 or more in every row of part 2; on fresh pairs D(published) - D(ours) of 4 or more; no fake found.
- **THE PUBLISHED ONES HOLD:** published curve on own pairs D under 4 once a fake is mended, or on fresh pairs D(ours) - D(published) of 9 or more.
- **CANNOT TELL:** anything else.

## Checks first

- K1: planted alpha = (1.4, 1.5, 1.0, 0.85) and (1.3, 1.3, 1.3, 1.17) come back from made-up own and made-up fresh pairs within 2 errors of the mean of 24 skies, or within 0.03.
- K2: 0.1 of nearly circular and 0.1 of very eccentric orbits, put in, are found; none put in, the gain passes 11.8 in at most 1 of 24 skies.
- K3: the integrator returns Kepler's angles and speeds for gamma = 1, and WBM2's numbers for the power law.
- K4: noise 1.5 times the quoted, put into made-up pairs, shows in the split by motion error (size stated).

## Seen before writing this

WBM1 to WBM3 and their scripts, among them alpha with errors 1.2 times the quoted, and with other hidden stars. An old script (`hunt_2026/h41_wide_binary_eccentricity.py`) on the same DR3 catalogue, under 250 pc: mean cos^2 of the angle 0.511, 0.519, 0.518, 0.517 +- 0.007 and
0.490 +- 0.009 at 0.2 to 1, 1 to 2, 2 to 5, 5 to 10, 10 to 30 thousand au, and a boost from an older form of the law worth +0.2 to +0.3 in alpha beyond 2 thousand au. So fresh pairs are not wholly unseen.
No split of the real angles has been looked at.

My guess: CANNOT TELL between 3 and 10 thousand au, rounder than published beyond 10; random noise cannot give alpha under 1, it only pulls toward 1; a boost makes alpha look larger than it is.
