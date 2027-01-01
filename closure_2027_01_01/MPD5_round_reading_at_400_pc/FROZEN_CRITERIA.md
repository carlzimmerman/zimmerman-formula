# MPD5 frozen criteria: do the round reading (RM-v) and the predicted halo pass the potential at 400 pc on the same star-and-gas counts that exclude ODF1's flattened shape?

2027-01-01. Committed alone, before any program of this lane is written and before any new model number of this lane is
computed. **INFORMATION ONLY.** The measurement is public and was seen by the project (MPD1, MPD2); this lane moves no
gate word and adopts nothing. It tests whether the option "drop the flattened shape from G16-P, keep the round reading"
is consistent with the measurement that excluded the flattened shape. G16 is graded only on blind data under G16-P.
kappa = 1/2, cold share 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt
(a0 = 1.1312e-10 m/s^2), every number printed on each, never pooled. Cold dark energy, never a particle.

## 0. Seen before this page (declared)

- MPD1's printed rival numbers (mpd1.out, C-own only): Phi400 of RM-v from DPS1's cold-mass table on the four census
  rows (canonical 249.8 / 261.3 / 317.6 / 327.0 for low / middle1 / middle2 / high; alt 251.7 / 263.6 / 320.0 / 329.8),
  RM-v of ODF1's own class on McMillan (333.7 canonical, 336.6 alt), the predicted halo on five rows and four M200
  (254.3 to 341.9, footing-free), baryons alone (233.7 to 308.5).
- MPD2's baryons-alone Phi400 on all 25 counts (Newton, f = 1; 209.3 to 308.0) and its words for ODF1.
- So on C-own the answer can be read now, and on the rescaled counts it can be guessed roughly (round part adds 16 to 35
  over baryons). No rival has been solved on any rescaled count. The lane is information only for that reason.

## 1. Quantity, measurements, counts (MPD2 unchanged)

Phi400 = Phi(R0, 400 pc) - Phi(R0, 0) = integral of -g_z from 0 to 0.4 kpc at R0 = 8.122 kpc (MPD2's `phi400`, 801
points), km^2/s^2. Measurements: **W-A** 301.8 +- 6.0 and **W-B** 312.9 +- 11.2 (Widmark et al. 2021, sec. 6, eqs. 29-31).
Widmark's own baryon count **C-W** 265.0 +- 16.0 (additive way only).
The 25 way-S counts per model are MPD2's: for each ODF1 row (McMillan 2017, low, middle1, middle2, high) the row's own
baryons (C-own) and the row rescaled to McKee 0.084 and to Holmberg-Flynn 0.095 Msun/pc^3 in the plane at (R0, 0), either
over the whole galaxy (glob) or in the solar annulus only (loc, Gaussian in R, 1 kpc). The rescaling function is imported
from mpd2.py unchanged.

## 2. The models on each count

Baryon field: Newton on ODF1's grid f = 1 (ODF1's solver, imported unchanged) for the count's baryons, as in MPD2's
baryons-alone numbers.

- **RM-v (form B's round reading), re-derived on each count.** ODF1's own RM-v class (odf1_table.RMv, as in MPD1's
  `rmv_odf1`): the round cold mass M_c(<r) = r v_law(r)^2 / G - M_b(<r), where v_law(r)^2 = r * law(g_N,R(r, 0), a0)
  with g_N,R the in-plane radial Newtonian pull of THE COUNT'S baryons and M_b(<r) the count's baryons enclosed in a
  sphere of radius r (cells wholly inside, interpolated). Total field = the count's Newton field + G M_c(<r) / r^2
  toward the centre. So a lighter count gets its own, re-derived round cold part. This is done on all five rows
  (for the four census rows too, where MPD1 used DPS1's stored table; DPS1's table is compared on C-own in K4).
  Each footing alone.
- **H (predicted LCDM halo), the like-for-like rival, footing-free.** For each row and each of LFL1's four M200
  (H_M085, H_M101, H_M117, H_M138, Cautun+20 contraction on that row's baryons, the record's tables via PSR1's loader):
  M_dm(<r) = -(g_R,H - g_R,N)(r, 0) r^2 / G from the row's own tables, as in MPD1. On a rescaled count the halo is HELD
  FIXED (the row's own contracted halo; contraction is not redone for the rescaled baryons) and the baryons are the
  count's. Total field = the count's Newton field + G M_dm(<r) / r^2 toward the centre.
- **N (baryons alone)**, printed beside (MPD2's numbers, recomputed here).

Way A (additive, information only, not in the words): the round part's own share dPhi_round(row, own) and the halo's
dPhi_H(row, M200) added to C-W (265.0 +- 16.0) and to each row's own baryons alone, as MPD2's way A.

## 3. Score, lines and words

n = (Phi_model - measured) / sqrt(sigma_meas^2 + sigma_model^2), sigma_model = 0 unless K6 adds one.
**Tension is two-sided here** (MPD2 could use the upper side only because ODF1 lay above): a case is **in tension** when
|n| > 3 against W-A AND |n| > 3 against W-B with the same sign. A case is **allowed** when |n| < 2 against W-A OR |n| < 2
against W-B (MPD2's line, with absolute values). The one-sided reading (n > 3 on both, MPD2's exact line) is printed beside.

Words for RM-v, per footing (25 cases: 5 rows x 5 counts):
- **ROUND READING PASSES**: allowed on the McMillan row's own count, AND on each of the five rows at least one of its
  five counts is allowed.
- **ROUND READING EXCLUDED**: all 25 cases in tension.
- **CANNOT TELL**: anything else.

Words for H (footing-free; 100 cases: 4 M200 x 5 rows x 5 counts): for each M200 the same test as RM-v's over its 25
cases; **HALO PASSES** if at least one M200 passes, **HALO EXCLUDED** if all 100 cases are in tension, **CANNOT TELL**
otherwise. Printed per M200.

Printed beside, information: the most and least generous case of each model (smallest and largest |n| against W-A),
with n against W-A and W-B; the number of allowed and in-tension cases; for every count whether RM-v and baryons alone
are both allowed there (and the halo); ODF1's MPD2 word quoted beside (not recomputed).

## 4. Known answers, convergence, sabotage

- **K1** RM-v of ODF1's class on McMillan's own count reproduces MPD1's 333.7 (canonical) and 336.6 (alt) to 1 %.
- **K2** H on each row's own count (Newton base from ODF1's solver, not the record's N table) reproduces MPD1's 20 values
  (mpd1.out) to 1 %.
- **K3** baryons alone on McMillan's own count reproduces MPD2's 308.0 to 0.5 %.
- **K4 (cross-program)** RM-v re-derived here on the four census rows' own counts against MPD1's DPS1-table values (page
  section 0), each footing: within 2 %. If K4 fails, the RM-v word is read with both constructions on C-own and stands
  only if both give the same word; otherwise CANNOT TELL.
- **K5** every rescaled baryon model hits its census value at (R0, 0) to 1e-6 (MPD2's K2, imported).
- **K6 convergence** the RM-v case with the smallest |n| against W-A and the RM-v McMillan own case, each footing, are
  re-solved on grid f = 2; a change above 3 % is added in quadrature as sigma_model to every RM-v case of that footing
  and the words read again.
- **Sabotages (must bite):** S1 a0 doubled in the round law (K1 must fail); S2 the halo pull left out (K2 must fail);
  S3 rescaling not applied (K5 must fail). One that does not bite makes the lane word NOT SOUND (numbers still printed).

## 5. Tags

COMPUTED (scripts + sha256), FITTED (kappa, 5.41, L*), quoted (W-A, W-B, C-W with places, as MPD2). No theorem is
claimed; no Lean file. Departures go in DEPARTURES.md; a line changed after a number is seen is POST_HOC and cannot turn
a word.
