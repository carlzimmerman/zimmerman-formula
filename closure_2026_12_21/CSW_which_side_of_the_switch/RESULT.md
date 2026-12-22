# CSW RESULT: moving the light clusters to the law's side of the switch changes nothing the clusters can see (alt; NO VERDICT on canonical, where the control just misses)

2026-12-21. Criteria c8755525eb, addendum A1 471b503de1 (the clean-data headline), each committed alone first. TEST lane: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical / alt, never pooled. Cold dark energy, never a particle. Clusters are not solved by anything here.

**The question.** Rule 6 as adopted says a system slower than v*(z) keeps the law inside R_3. The joint cluster fit had put every cluster on the cluster rule, including those below v*.

## Words

| part | canonical | alt |
|---|---|---|
| 1. Rule 6 applied as adopted, 10 clean rows (headline) | **NO VERDICT** (control +9.0, line 10; reads NO CHANGE, chi-square -1.63 / -1.16) | **NO CHANGE** (-2.50 / -1.73) |
| 1. with LCDM-based masses, 17 rows | NO CHANGE (-1.13 / -0.71) | NO CHANGE (-2.77 / -2.02) |
| 2. How high may the switch go? 10 clean rows | **NO VERDICT** (same control; reads LIMIT AT 2 v\*) | **CLUSTERS LIMIT THE SWITCH AT 2 v\*** |
| 2. with LCDM-based masses, 17 rows (control bites) | CLUSTERS LIMIT THE SWITCH AT 2 v\* | CLUSTERS LIMIT THE SWITCH AT 2 v\* |
| 3. A step cluster by cluster (LCDM-based masses, never a headline) | NO POWER | NO POWER |

Pairs are h 0.672 / 0.686. Clean rows: KiDS shear 7, HSC shear 2, X-COP pressure 1.

## Numbers

Change of the joint chi-square from the unchanged cluster rule, clean rows:

| switch at | canonical | alt |
|---|---|---|
| 0.5 v* | -0.01 / -0.01 | -0.07 / -0.05 |
| 0.75 v* | -0.32 / -0.22 | -0.72 / -0.58 |
| v* (adopted) | -1.63 / -1.16 | -2.50 / -1.73 |
| 1.185 v* (capacity limit) | -2.47 / -1.48 | -2.80 / -1.48 |
| 1.5 v* | -1.48 / -0.21 | +2.67 / +3.98 |
| 2 v* | **+8.61 / +11.15** | **+27.1 / +29.9** |
| 3 v* | +103 / +103 | +89 / +92 |
| cooling ceiling, lowest (208 / 223 km/s) | 0.00 (no KiDS cluster lies below it) | 0.00 |
| cooling ceiling, median (353 / 372) | 0.00 / 0.00 (15 KiDS clusters below) | +0.01 / +0.01 |
| cooling ceiling, highest (617 / 656) | -1.41 / -0.97 | -1.47 / -1.05 |

- 185 / 284 of KiDS's 652 clusters lie below v*. Their rows move by +0.012 to +0.037 dex (alt up to +0.078), towards the data, but less than the errors.
- On alt, 1.5 v* stops 0.02 short of the line at h 0.686. A limit slightly above 1.5 v* is the fair reading there.
- Using the law at every radius for the clusters below v*, with no outside share, costs +5.1 / +8.2 on the 17 rows, nearly all of it from the light eFEDS
  group stack, whose masses carry a standard halo model. The KiDS rows were not run that way.

## What was learned
- The clusters neither need rule 6's switch nor object to it at v*. The small gain is not evidence for it.
- The cooling ceiling's median and lowest versions are allowed by the clusters because almost no cluster lies below them. That is no support for them.
- Together with FLP1: clusters refuse a switch above about 1.5 to 2 v* (alt; canonical only with the LCDM-based masses included), and the groups at R2500 refuse it at v* itself.

## Checks
KA1 (unchanged rule reproduces the stored rows and 22.30 / 20.42), KA2, KA3, KA4: pass. The control (every system on the law's side with a0 x 10) raises chi-square by +57 / +73 on the 17 rows and by +9.0 / +13.8
on the clean rows. The frozen line is 10, so on canonical the clean headline is NO VERDICT by the lane's own rule. The clean rows are not blind there, since 3 v* costs +103, but
the rule was set before the numbers and stands.

## Departures
1. HSC cluster redshifts are taken at the bin centres, as the stored rows do.
2. `csw_rule.py` and `csw_kids.py` gained a constant-speed switch and the control after the first grade, so that the cooling-ceiling rows and the control include KiDS. The f rows were not re-run and did not change.
3. In the first grade the control reached +5.1 / +9.1 on the clean rows, because the KiDS rows had not been run with it. With them it reads +9.0 / +13.8.

## Smaller borrowings that stay in the clean rows
Star masses from a published relation in catalogue M500, gas quoted inside catalogue R500, and catalogue M500 calibrated in standard cosmology. Form B's cold profile comes from the record's own zoom runs.

## My expectations
Part 1 NO CHANGE (75 %; 85 % on clean rows): right on alt, NO VERDICT on canonical. Part 2 no limit below 2 v* (60 %): right on alt. I did not expect the control to miss. Part 3 NO POWER (70 %): right.
