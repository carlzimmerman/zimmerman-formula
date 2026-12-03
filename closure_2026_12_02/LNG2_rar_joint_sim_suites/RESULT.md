# LNG2 RESULT (2026-12-03): joint RAR slope + scatter. LCDM reads TENSION (consistent), FRAGILE; z_joint 3.23 local against FIRE-2, 1.92 after look-elsewhere. NIHAO and EAGLE stay open escapes. Form B PASSES on both footings

Criteria FROZEN_CRITERIA.md: committed alone (local e56ffe670a, origin fed8b0856b) before any download.
Departures: DEPARTURES.md (D-LNG2-00 owner "m11 only"; D-01 outer-branch reading; D-02 the error model over-predicts
the scatter; D-03 the centring code fault, fixed before any FIRE score). kappa = 1/2 FITTED. Footings never pooled.
Adopts nothing.

## FIRE-2 (raw public snapshots, reduced here; m11 only)

Six m11 galaxies were matched to 88 SPARC galaxies (986 points). Counts: m11i 36, m11h 18, m11d 10, m11e 10, m11b 8,
m11q 6. Data on that subset: S = 0.605, R = 0.109.

| model | S | R | z_S | z_R | z_joint | word |
|---|---|---|---|---|---|---|
| LCDM FIRE-2 | 0.243 | 0.163 | -3.22 | +1.80 | 3.23 (z_glob 1.92) | TENSION (consistent) |
| form B canonical | 0.531 | 0.133 | -0.71 | +0.66 | 0.48 | PASSES |
| form B alt | 0.529 | 0.138 | -0.75 | +0.68 | 0.57 | PASSES |

FIRE-2's dwarf RAR is too shallow at low acceleration (0.24 against 0.60), by 3.2 sigma on the slope alone. Its scatter
is higher than the data's but within 1.8 sigma.

FIRE-2 variants (z_joint / z_glob):

| variant | z_joint | z_glob |
|---|---|---|
| V1 all gas | 2.93 | 1.48 |
| V2 radii 0.02-0.1 R200 | 4.10 | 3.11 (STRONG TENSION) |
| V3 threshold 5e-12 | 2.98 | 1.55 |
| V4 threshold 2e-11 | 2.73 | 1.16 |
| V5 Q <= 1 | 2.62 | 0.98 |
| V6 match on M_bar only | 3.34 | 2.08 (TENSION) |

The frozen word is therefore FRAGILE. Form B PASSES in every variant, z_joint <= 0.75.

**Controls.** All PASS:
- K1 (data 0.6046 / 0.0994);
- K3 (noiseless form B R = 0);
- T1 null twin (FIRE mock as data, z 0.68);
- T2 detection twin (form B mock as data, z 0.33).

The labelled information run with the longest monotone branch gives identical tracks and numbers.

**K2.**
- m11i M200c 6.11e10, against Mercado log M_vir 10.83 / 1.2 = 5.6e10: within 10 %.
- Baryon masses against Mercado Table 1, log M_bar(<0.1 r_vir), which counts all gas:
  - m11h 9.88 against 9.89;
  - m11d 9.74 against 9.81;
  - m11e 9.44 against 9.47.

## Published-fit suites (scatter only; slope not published)

- **NIHAO.** Predicted R per bin 0.192 / 0.135 / 0.142 against data 0.177 / 0.090 / 0.096, z 0.27 / 1.20 / 1.05. It
  passes the scatter.
- **EAGLE/APOSTLE.** z 0.13 / 1.81 / 1.55. It passes the scatter.

Both are OPEN ESCAPES: their slope is untested because neither publishes one.

## Red team, both sides

**Against the FIRE-2 tension (LCDM's side):**
- Only 6 halos; m11i carries 36 of the 88 galaxies.
- g_bar is spherical (G M/r^2), while SPARC's comes from thin-disc V_bar^2/r. For a gas-rich disc these differ by tens
  of per cent at a given radius, so the slope comparison is not exactly like for like.
- The tension rises to 4.1 sigma or falls to 2.6 sigma with radii and quality choices.
- Mercado et al. state that FIRE-2 reproduces the observed mean RAR. They give no number.

**Against the data (both sides):**
- SPARC's stated errors over-predict its own scatter (form B forward R minus data = +0.041 dex). The scatter axis
  therefore has little power for anyone.
- The slope axis carries the result.

## Verdict

No NO-GO. A published LCDM suite (FIRE-2) does not pass both axes: it fails the slope at 3.2 sigma. But after
look-elsewhere the frozen word is TENSION (consistent), and it is FRAGILE: one variant reaches STRONG TENSION. NIHAO and
EAGLE pass the scatter with their slopes unpublished, so they stay open escapes. Form B passes on both footings,
everywhere.
