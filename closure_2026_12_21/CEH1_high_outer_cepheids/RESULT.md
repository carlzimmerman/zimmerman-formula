# CEH1 RESULT: why the Cepheid speeds run high beyond 12 kpc

**Frozen word: DISTANCE CONTRIBUTES (FRAGILE).** Second stage (AMENDMENT_A1): **UNRESOLVED**. Information only; no gate word moves; adopts nothing.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Not blind (criteria section 0).

**In plain words.** From 12 to 18 kpc the Cepheids run 14.4 km/s above form B's canonical curve and 7.8 above alt (s = 1). The excess is the same on both sides of the Galaxy, for
long and short periods, and with or without radial velocities. A distance error could remove part of it, but the stars' own motions do not ask for one. In the clean central wedge, giants in the same
patches of disc read 10 km/s lower than the Cepheids (post hoc). One of the two tracers is not giving the circular speed, and this lane cannot say which.

## 1. Frozen tests
| test | read | rule |
|---|---|---|
| E, 12-18 kpc | +14.4 canonical, +7.8 alt; at 8-11 kpc -0.8 and -6.4 | |
| T1 distances | parallax wants d / 1.082 (+- 0.005 stat, +- 0.071 for a 0.010 mas zero point): E falls to +8.2, 43 % removed; 4 to 65 % across the zero point | CONTRIBUTES, FRAGILE |
| T2 same places | 47 cells, 524 Cepheids, 111,414 giants: G = +3.1 +- 3.7 (stat) +- 3.8 (syst), 0.6 sigma; inside 8-11 kpc -0.5 +- 0.9 (stat) | no gap **by the frozen rule; see section 3** |
| T3 direction | l < 180 minus l > 180: +0.2 +- 1.0 km/s | no |
| T4 streaming | mean radial speed -5.5 (Cepheids), -0.1 (giants); vertical +5.5, +1.5 km/s | information |
| T5 age, method | E = +12.9 / +14.5 (long / short period), +14.2 / +14.0 (with / without radial velocity) | information |
| T6 form B, over the top of the s band | canonical: Cepheids +9.0 +- 4.4, giants -1.2 +- 3.8. alt: Cepheids +2.3 +- 4.4, giants -7.9 +- 3.8 | FORM B LOW on neither footing: on canonical only the Cepheids lie above (2.0 sigma) |

Baryons needed at all radii to lift s = 1 to each tracer: canonical +27 % (Cepheids), +9 % (giants); alt +15 % and -2 %. The census band is +-10.5 %.

## 2. Distance error or parallax zero point (AMENDMENT_A1)
- Magellanic Cloud Cepheids: corrected parallax minus 1/D = +2.4 +- 3.0 (LMC) and +4.0 +- 3.0 (SMC) microarcsec. Their colours (BP-RP 0.7-0.8) are far bluer than the outer disc's (2.1).
- Two-parameter fit: scale 0.932 +- 0.004, offset +9.9 +- 0.9 microarcsec. It is not one clean model: the reddest third gives scale 0.46 and offset +55.
- **From motions alone, with no parallax: k = 1.020 +- 0.016** (399 Cepheids; halves 1.030 and 1.007). The motions do not want shorter distances. With k applied E is +15.7 canonical, +9.1 alt.
- Reading: UNRESOLVED (the zero-point rule asked for an LMC offset of at least 5). E is quoted as a range: **+8.2 to +15.7 canonical**.

## 3. POST HOC: the small same-place gap is a cancellation
Written after sections 1 and 2 were read; it carries no word.
| cells | G (km/s) |
|---|---|
| azimuth within 30 degrees (MWD1's own wedge), 264 Cepheids | **+10.0 +- 1.0 (stat) +- 3.1 (syst), 3.1 sigma** |
| azimuth 30 to 60 degrees, 260 Cepheids | -3.8 +- 6.8 +- 4.7 |
| all cells, giants with parallax S/N > 10 | +9.3 +- 3.4 +- 3.9 |

The gap is +8 to +12 in every 10 degree slice of the wedge and turns negative only beyond 40 degrees, where the giants' parallaxes are poorest. So T2's "no gap" must not be quoted as agreement.

What would close the wedge gap:
- **Cepheid distances:** no. x 0.92 leaves +7.7, x 0.88 leaves +6.3.
- **Giant distances shortened by 6 %:** no. The gap grows to +11.4.
- **The giants' drift correction:** yes, if their density falls much faster than assumed. The scale length is assumed to be 3 kpc, not measured here. 2 kpc leaves +6.1, 1.5 leaves +2.2, about 1.3 closes it.
  The giants would then sit 14 to 17 km/s above form B canonical and 8 to 11 above alt, next to the Cepheids.

So the giants' agreement with form B canonical rests on that assumed scale length. Measuring it, with the survey's selection modelled, is the test that decides between the tracers.

## 4. Checks
- KA1: MWD1's curve reproduced exactly (569,754 stars). KA2: failed on the first run (1.0 km/s, an extra far-star cut; AMENDMENT_A1), then reproduced exactly on OCR1C's own selection.
- KA3: giants in place of Cepheids give G = -0.6 +- 1.8. M1: +10 km/s planted returns +10.0. M2: d x 1.15 returns b x 1.142 (within 1 %).
- **M3 is empty in 12-18 kpc:** T3 found no difference there, so shuffling had nothing to remove (it gives -1.5 +- 0.9).
- A1 known answer: 1.08 planted returns 1.072, just inside its 1 % line.
- `CEH1_LEAN.lean` certifies the word arithmetic only; its false twin fails.

## 5. Limits
- Form B here is CFG553's sealed Milky Way curve, whose kernel differs slightly from g^2/(a0 + g) = g_N.
- Both tracers share the same solar motion and R0. An error there moves both and is not tested here.
- k assumes one rotation speed per radial bin. The outer Cepheids also stream inward by up to 12 km/s, so the disc is not in the simple steady state both estimators assume.
