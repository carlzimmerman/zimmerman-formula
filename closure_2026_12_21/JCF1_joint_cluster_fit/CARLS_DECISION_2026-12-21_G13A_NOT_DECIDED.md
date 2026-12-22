# Carl's decision, 2026-12-21: gate G13a (outer cluster shear) reads NOT DECIDED

**Decision.** From 2026-12-21 the word of G13a is **NOT DECIDED** on both footings. Before, it read PASSES, FRAGILE.

**Card.** 10 PASS / 4 FAILS (G0b, G2, G10c, G11a) / 3 NOT DECIDED (G13a, G15, G16) on each footing; the footings are not pooled.

**Why neither other word stands** (local commits of this day, lanes in `closure_2026_12_21/`):

- **Not PASSES.** The pass of 2026-12-16 holds only under PRX1 addendum A4, signed 46.9 h after the number it grades. A4's raw-photon gas reads 0.130 +- 0.014 dex above
  Chandra / XMM gas on 11 clusters where that is known (GDC1, 95496f1958). With the KiDS team's own redshift and shear calibration the same cell reads +1.89 / +2.03 (h 0.672 / 0.686)
  against the line of 2 (LSC1, 61d65758c6).
- **Not FAILS.** With measured stars and the catalogue's gas the calibrated cell reads +2.41 / +2.42 (LSC1), but the row's error holds no gas, stellar or calibration error (M3A1). With
  those counted, all cluster samples together are consistent with the unchanged rule: p 0.17 / 0.25, and 0.13 / 0.19 with the record's tighter gas scale. That test is fragile and low on
  power, and HSC's shear, if it is the right one, brings p to 0.003 (JCF1, 8f5660ad76 and 9f9c8c9375). The reading registered on 2026-12-09, without A4, still reads +3.663 / +3.662.

**The reachable maximum on the adopted rules stays 13/17,** now made of the ten passes, G13a, G15 and G16. With the present theory, 12/17.

**What could decide it** (from the lanes, for information; this decision registers no new reading): a profile of these clusters measured by a survey team with its own calibration (PRX1's D13-B),
with the gas and stellar inputs fixed before it is opened.

**Scope.** `README.md` and `STANDING.md` change. Not edited: PRX1 and its addenda, the final closure file, the lane results that print the old word, the flagship paper and every deposit
kit (a deposited paper changes only by a new version, which needs its own dated decision). The public website is not synced.

This file is committed alone, before the edits. kappa = 1/2, 5.41 and L* FITTED; nothing here says the data favour the framework.
