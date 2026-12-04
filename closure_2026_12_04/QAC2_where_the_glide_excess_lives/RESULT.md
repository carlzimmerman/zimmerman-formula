# QAC2 RESULT: where does the excess of the DR4 quasar glide live?

**POST HOC. INFORMATION ONLY.** 2026-12-04. Criteria `FROZEN_CRITERIA.md` (ae09cad302, committed alone before any
code or new number), forecast and twins (928cd35d41, mocks only), run code (ce1a28c8b4), one run (`qac2_run.out` /
`.json`). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. The glide
does not depend on the footing. **QAC1's frozen labels stand** (form B EXCLUDED on both footings, LCDM's predicted
halo CONSISTENT, like for like PREDICTED HALO PREFERRED, A1 LEVEL); nothing here re-scores them.

## Word

**NO WORD.** Three frozen twins fail their pass lines (TW2 low-latitude injection, TW3b north / south sign flip, TWP
paired injection), so the frozen rule gives no word, for the splits and for the release test alike. The supplementary
joint-fit design J (DEPARTURES D3, fixed before its data values) also reads **NO WORD** for the same reason (its TW2
and TW3b target comparisons that have no power at 0.5e-10).

The reason is power, not a failed fit. On part of the sky the l = 1 glide is nearly degenerate with the l = 2, 3
terms the frozen model also fits. Only 4 of 17 frozen comparisons (and 5 of 16 in J) reach power 0.80 for a 0.5e-10
difference. The 0.5e-10 test is the brief's difference between the two sides of a split. The reproduction checks pass.
R1 gives g_R = 2.6685 +- 0.0490 with 2,150,225 kept. R2's replica reproduces l_max 3 to 6. So the tables below are
sound numbers with no word attached.

Plainly: in no comparison, powered or not, does any part of the sample differ from the rest by more than
1.84 sigma (0.00 after the look-elsewhere allowance). The powered comparisons all lie within 1.6 sigma. On the same
sources, DR4 sits above DR3 by +0.29 +- 0.15 (z = +1.93). Neither number crosses a threshold, and neither test had the
power the criteria required.

## Tables

### Frozen split comparisons (each side fitted alone, QAC1's code; z = (D - mock offset) / mock sd; z_K = 2.974)

| id | part | g_R part | g_R rest | D | mock offset | sd | z | power at 0.5 |
|---|---|---|---|---|---|---|---|---|
| H | \|b\| < 30 | 2.420 | 2.558 | -0.138 | -0.063 | 0.370 | -0.20 | 0.05 |
| G1 | \|b\| < 20 | 4.513 | 2.573 | +1.940 | -0.451 | 1.299 | +1.84 | 0.01 |
| G1 | 20-40 | 2.491 | 2.748 | -0.258 | -0.060 | 0.170 | -1.16 | 0.48 |
| G1 | \|b\| >= 40 | 2.622 | 2.463 | +0.159 | -0.097 | 0.200 | +1.28 | 0.32 |
| G2 | b > 0 | 0.635 | 2.269 | -1.634 | -5.363 | 4.406 | +0.85 | 0.00 |
| E1 | \|beta\| < 25 | 2.445 | 2.660 | -0.215 | +0.166 | 0.591 | -0.64 | 0.02 |
| E1 | 25-50 | 2.648 | 2.643 | +0.006 | +0.030 | 0.099 | -0.25 | **0.98** |
| E1 | \|beta\| >= 50 | 2.268 | 2.693 | -0.425 | -0.044 | 0.374 | -1.02 | 0.05 |
| E2 | beta > 0 | 2.063 | 3.250 | -1.187 | +2.112 | 2.734 | -1.21 | 0.00 |
| M | G < 19.84 | 2.704 | 2.502 | +0.202 | +0.010 | 0.127 | +1.51 | **0.83** |
| M | 19.84-20.38 | 2.507 | 2.692 | -0.186 | -0.010 | 0.141 | -1.24 | 0.71 |
| M | G >= 20.38 | 2.504 | 2.677 | -0.174 | -0.006 | 0.229 | -0.73 | 0.22 |
| Q | q < 0.90 | 2.626 | 2.638 | -0.013 | -0.066 | 0.109 | +0.49 | **0.95** |
| Q | 0.90-1.11 | 2.664 | 2.666 | -0.002 | +0.066 | 0.107 | -0.64 | **0.95** |
| Q | q >= 1.11 | 2.708 | 2.681 | +0.027 | +0.021 | 0.223 | +0.03 | 0.23 |
| R | in DR3 | 2.701 | 2.590 | +0.111 | -0.028 | 0.170 | +0.82 | 0.48 |
| U | unreliable_astrometry flagged (vs baseline) | 2.357 | 2.668 | -0.312 | -0.011 | 0.597 | -0.50 | 0.02 |

All values are g_R in units of 1e-10 m/s^2. q is the proper-motion error relative to the median at the same G. Mock sd
against formal error: ratios 0.93 to 1.12 (`qac2_forecast.out`). The offsets are the coupling of each part's l_max-3
fit to the real l <= 6 field; they reach -5.4 for north / south, which shows the masked-sky coupling.

**Second path (headline H):** cells and an independent polynomial basis give D2 = -0.101 (z -0.16), against D1 =
-0.138. The tolerance was 0.311 and both paths make the same threshold decision, so they **AGREE**.

### Supplementary joint fit J (DEPARTURES D3; information only)

In J the l = 2, 3 field and the spin are shared by the whole sky, and each part gets its own extra glide. The powered
comparisons are G1 20-40 (z -1.40), E1 25-50 (+0.20), M brightest (+0.06), Q q < 0.90 (+1.04) and Q middle (-0.51).
The rest have no power: H +0.37, G1 \|b\| < 20 +1.17, G1 >= 40 +0.94, G2 -0.02, E1 < 25 +0.39, E1 >= 50 -0.78,
E2 +0.16, M middle -0.38, M faint +0.52, Q high -0.85, R +0.92. Twins: TW1 9 of 10 (pass). TW2 and TW3b each read
0 of 10, although the injections were seen at z = 11 to 15: the pass rule counts only powered comparisons, and the two
target comparisons are unpowered at 0.5e-10. This is a design flaw in the frozen twin rules, stated here, not repaired.

Information only, not a word. In the TW2 twin, an excess big enough to raise the full-sample g_R by 0.5e-10, placed
entirely at |b| < 20, was seen in J at z of about 13. The data's J value for that band is offset-corrected
+0.19 +- 0.16. Read post hoc, the excess is not concentrated in the |b| < 20 band.

### l_max ladder (g_R, e-10 m/s^2)

| sample | l1 | l2 | l3 | l4 | l5 | l6 |
|---|---|---|---|---|---|---|
| full | 2.770 | 2.673 | 2.668 | 2.692 | 2.692 | 2.660 |
| \|b\| < 30 | 2.558 | 2.740 | 2.420 | 2.454 | -2.128 | -6.800 |
| \|b\| >= 30 | 2.859 | 2.578 | 2.558 | 2.675 | 2.649 | 1.913 |
| paired Delta (DR4 - DR3) | +0.297 | +0.397 | +0.286 | +0.359 | +0.349 | +0.267 |

The radial component does not move with l_max: every |g(l) - g(3)| for l 4..6 is within 1.7 mock sd, and the threshold
was 3. The |b| < 30 side becomes unstable at l_max >= 5 (its mock sd is 3.3 and 11.8). The full-sample ladder repeats
QAC1's.

### Paired release test (1,463,672 common sources; 1,463,438 kept)

- g_R(Delta) = **+0.286**, mock sd 0.148, **z_P = +1.93**. g_phi(Delta) = -0.132 and a_z(Delta) = -0.015;
  chi^2_3 = 4.48 (threshold 14.16). Power at 0.5e-10 is 0.647, below 0.80, so the test is NOT DECIDABLE even before
  the twin failure.
- The same sources fitted in each release alone: DR3 2.420 +- 0.149 (A 5.26) and DR4 2.701 +- 0.053 (A 5.89).
- Expected sigma of g_R(Delta): 0.130 if nested (C3 - C4), 0.140 from DR3 alone, 0.150 if independent (C3 + C4). The
  mock gives 0.148. chi^2/dof of the Delta residual is 1.24 under the nested form and 0.94 under independence. The
  two releases are less correlated than the ideal nested case; the scatter is closer to that of independent
  measurements. sigma_DR4 / sigma_DR3 has median 0.34 (pmra).

### Contamination forward model (information)

Every stellar reflex population, whether placed over the whole sample or only at |b| < 30, **lowers** g_R. The Sun
moves toward the Galactic centre relative to each population (U = +11.1 km/s), so the stars' reflex glide points away
from it. The shift per 1 % contamination runs from -0.006 (halo) to -0.23 (thin disk at |b| < 30). Most such stars are
clipped: 13,000 to 18,000 of every 21,502. No population of this kind **CAN** add +0.5e-10. The same populations push
g_phi negative (-0.10 to -0.27 per 1 %), the sign of the measured g_phi = -0.18 +- 0.05. Read alone, the g_phi
residual would allow about 1 % of surviving reflex contamination, which would lower g_R slightly.

## Two readings, at equal strength

**(i) The glide is a clean measurement and the excess is physical.** Nothing in the sample carries the excess
selectively. No powered split differs, magnitude and quality thirds agree to about 0.1e-10, and every ecliptic
comparison sits within 1.2 sigma. The obvious contaminants would lower g_R, not raise it. The DR4 amplitude matches the
Gaia Collaboration's own value (PROVISIONAL). On this reading, either the direct circular-speed values at the Sun
(2.08-2.21e-10 as V_c^2/R0) are low, or the Sun's acceleration has a radial non-axisymmetric part of about
0.45-0.6e-10. That is roughly 4 to 7 times the bar, spiral and LMC terms QAC1's red team quoted from memory.

**(ii) Part of the glide is a systematic of the quasar motions or of the sample.** A frame-wide systematic, for
example one tied to the scanning law at large angular scale, would put the same pattern into every split, so a
uniform-looking sample does not distinguish it from a physical acceleration. Four facts point this way:
- The same sources moved between releases by +0.29 +- 0.15 (1.9 sigma; DR3 2.42, DR4 2.70). That is about half the
  excess, in the direction of the excess.
- The DR4 - DR3 scatter is closer to that of independent measurements than nested ones.
- g_R depends on l_max at the 0.1 level (2.77 at l_max 1).
- The |b| < 30 headline and several low-power parts read lower (2.42 to 2.51), but none significantly.

With the power available, a systematic of about 0.5e-10 that lives in a part of the sky could hide in most splits.

## Caveats

- **No word.** All tables are information only. The lane was not blind: QAC1's |b| > 30, magnitude, DR3-membership and
  l_max numbers were known before the criteria and are disclosed there.
- Splitting the sky costs most of the power. Hemispheres, bands and the |b| < 30 headline cannot resolve a 0.5e-10
  difference with the frozen per-part fit (sd 0.37 to 4.4). The joint fit J helps (sd 0.09 to 0.42) but still leaves
  11 of 16 comparisons unpowered.
- Twin rules TW2 and TW3b count only powered comparisons. In J they fail even though the injections were seen at
  z of about 13, so the twin design is part of why the word is NO WORD.
- No colour or redshift column exists in the files; those splits were not done, because they would need a fetch.
- The mocks flip residual signs per source. That keeps each source's noise and tails but removes small-scale
  correlated errors (DR4's quoted small-scale RMS of 3.5 microarcsec/yr), so the mock sds could be slightly low.
- The truth sky (l_max 6) sets the mock offsets. A different truth degree would move them.
- Path 2 used the mock universe rather than all sources (DEPARTURES D1). The forecast's paired power used residuals
  about zero (D2); the run's mock sd (0.148) is close to the forecast's (0.150).
- The contamination model is a toy: three reflex populations, one distance law each, no intrinsic streaming of the
  stars beyond the solar motion. Literature velocities and densities are standard values quoted from memory.
- Never read as confirming, supporting, ruling out or closing anything. Nothing is adopted. No registered label
  changes.
