# RKZ2 RESULT: form B's vertical bracket on halo-free baryons

2026-12-07. Criteria `RKZ2_CRITERIA.md` (committed alone), departure D1 (committed alone), stage 1 committed before
stage 2. kappa = 1/2 FITTED. Canonical / alt, never pooled. No data fetched. **Changes no gate word**: RKZ and G16
stay as they read; what G16 should read is the owner's decision. Adopts nothing.

## The result in four lines

1. **The bracket is not excluded.** Against the published K_z(1.1 kpc) = 66.4 +- 2.2 Msun/pc^2 the round reading
   (RM-v) holds the value inside its band on both footings: W1 reads **NO VERDICT for form B**, canonical and alt.
2. **The exact-field (disc-hugging) reading alone:** canonical 2.02 sigma above at its nearest census row (NO VERDICT,
   LEVEL); alt 3.91 sigma (**EXCLUDED (vertical)**, PREDICTED HALO PREFERRED). This is row RKZ's reading on halo-free
   baryons. On McMillan's halo-fitted baryons it sits +11.8 / +13.9 sigma (the frozen row's 92-97 reproduced: 92.39 /
   96.98).
3. **The record's own DR4 measurement (KZD1) decides nothing here:** 72.0 +- 14.1 at 1.1 kpc and 98.1 +- 43.1 at
   2.0 kpc; every word NO VERDICT / LEVEL / CANNOT PREFER.
4. **Pulsars, post-result information:** PSR1's values cannot tell the round reading from the halo (S 1.30 to 1.64,
   under PSR1's own line of 2). On the line from RM-v to the exact field the data sit 0.8 to 2.5 sigma from RM-v and
   1.9 to 4.8 sigma from the exact field. No model describes the pulsar data (chi2 per pulsar 32 to 37 for RM-v too).

So the fails recorded as RKZ and G16 are fails of the **exact-field reading**. Under the owner's decision 2026-11-24b
(vertical rows kill-only on the bracket) neither star motions nor pulsars exclude form B.

## Controls (stage 1, before any measured value was read): ALL PASS

| control | result | line |
|---|---|---|
| K1 exact field on McMillan baryons against KZD1's sealed PD | 92.39 / 96.98 against 90.05 / 94.78; max +2.61 % | 10 % |
| K2 halo M200 1.17e12 against KZD1's sealed halo, R 6-14 kpc, two heights | max 0.16 % | 5 % |
| K3 this lane's RM-v construction (CFG553's kernel) against the sealed RM-v | max 0.06 % | 3 % |
| K4 census density against the N table's Gauss flux, two annuli, five rows (D1) | max 0.09 % | 2 % |
| MUTATE (heights 0.11 / 0.20 kpc) | K2 fails at 72.8 %: BITES | must fail |

The record's law in place of CFG553's kernel moves RM-v by +1.0 to +1.5 %. Lean: `RKZ2.lean` exit 0 (words from the
integer tables, written from the JSON outputs by `rkz2_make_lean.py`); `RKZ2_MUTATE.lean` (planted: bracket excluded)
exit 1.

## K_z(R0, 1.1 kpc) / (2 pi G), Msun/pc^2, by census row

| row (stellar mass) | Newton | RM-v can / alt | exact field can / alt | predicted halo (4 masses) |
|---|---|---|---|---|
| low | 36.90 | 45.06 / 45.97 | 72.38 / 77.13 | 47.25-48.48 |
| middle lower | 41.34 | 50.80 / 51.95 | 70.84 / 75.00 | 53.62-54.98 |
| middle upper | 51.13 | 62.69 / 63.91 | 84.33 / 89.09 | 64.16-65.58 |
| high | 55.10 | 67.37 / 68.74 | 84.92 / 89.34 | 69.50-71.02 |
| McMillan (halo-fitted, information) | 61.97 | 74.78 / 76.22 | 92.39 / 96.98 | 77.15-78.72 |

Bands over the four halo-free rows: RM-v 45.06-67.37 / 45.97-68.74; exact field 70.84-84.92 / 75.00-89.34; halo
47.25-71.02. At 2.0 kpc: RM-v 49.57-79.79 / 51.19-82.20; exact field 70.87-91.66 / 75.62-96.57; halo 53.25-85.98.
Ratio K(2.0)/K(1.1): RM-v 1.100-1.184 / 1.114-1.196; exact field 0.979-1.079 / 0.981-1.081; halo 1.127-1.211. The
exact field's pull stops growing with height; the round readings' keeps growing. KZD1's ratio 1.362 +- 0.382 is
within 0.74 sigma of every band.

## Words against the published value 66.4 +- 2.2 (stage 2, run once)

| | canonical | alt |
|---|---|---|
| d: bracket / RM-v / exact field / halo | 0.00 / 0.00 / 2.02 / 0.00 | 0.00 / 0.00 / 3.91 / 0.00 |
| W1 kill-only on the bracket | NO VERDICT for form B | NO VERDICT for form B |
| W2 like for like, F = bracket | LEVEL, CANNOT PREFER | LEVEL, CANNOT PREFER |
| W3 RM-v alone | NO VERDICT; LEVEL, CANNOT PREFER | NO VERDICT; LEVEL, CANNOT PREFER |
| W3 exact field alone | NO VERDICT; LEVEL, CANNOT PREFER | EXCLUDED (vertical); PREDICTED HALO PREFERRED |
| W4 RM-v, z by row (low to high) | -9.70, -7.09, -1.69, +0.44 (2 of 4 beyond 3) | -9.28, -6.57, -1.13, +1.06 (2 of 4) |
| W4 exact field, z by row | +2.72, +2.02, +8.15, +8.42 (2 of 4) | +4.88, +3.91, +10.31, +10.43 (4 of 4) |

**Census dependence (W4), the second finding.** The round reading matches the measured vertical force only on the two
upper census rows; on the two lower rows it falls 6.6 to 9.7 sigma short. The predicted halo does the same (low row
-8.7 to -8.2, middle lower -5.8 to -5.2, middle upper -1.0 to -0.4, high +1.4 to +2.1). The exact field does the
opposite: nearest on the two lower rows, 8 to 10 sigma high on the upper two. So the local vertical force and the
baryon census are tied together: a round extra pull needs the larger local column, a disc-hugging one the smaller.
This lane does not pick a row. In-plane speeds at R0 on these rows (information): RM-v 155-218 / 160-223 km/s, exact
field 144-205 / 149-210, halo M117 170-230; the rotation curve is G12's row, not graded here.

## Pulsars (post-result information only; PSR1's frozen grade not re-run; no word)

Geometry control: this block reproduces PSR1's committed Newton predictions to 4.8e-18 m/s^2.

| quantity, over 4 rows x 2 footings | Moran et al. 2024 (27) | Donlon et al. 2024 (26) |
|---|---|---|
| S between RM-v and the halo (PSR1's line: 2) | 1.30-1.60 | 1.33-1.64 |
| S between RM-v and the exact field | 2.12-3.76 | 2.31-4.13 |
| chi2 per pulsar, RM-v, all pulsars | 31.7-37.5 | 8.3-12.3 |
| chi2_EF - chi2_RMv: all / no outliers / capped 3 sigma | +37.7 to +75.5 / +10.1 to +34.7 / +6.5 to +18.8 | +28.6 to +65.0 / +10.8 to +39.8 / +9.6 to +15.4 |
| chi2_H - chi2_RMv: all / no outliers / capped 3 sigma | -41.9 to -6.1 / -10.7 to -6.4 / -3.8 to +1.2 | -29.6 to -6.8 / -10.3 to -3.2 / -10.0 to -4.2 |
| line RM-v (0) to exact field (1): sigma from RM-v / from exact field | 0.8-2.1 / 1.9-3.9 | 0.9-2.5 / 2.3-4.8 |
| line RM-v (0) to halo M117 (1): sigma from RM-v / from halo | 1.7-2.6 / 0.8-1.9 | 1.3-2.7 / 0.3-1.8 |

Outliers as in PSR1 (B1913+16, J2129-5721 for Moran; B1913+16 for Donlon). Line errors are scaled by sqrt(chi2/dof).
The two "line" rows were added after this block's first run; the other rows did not change (checked).
Reading both ways at equal strength: the round reading is nearer the pulsar values than the exact field in every
case, and it is not excluded at 3 sigma; the halo (and Newton on baryons) is nearer still, by a margin the data cannot
resolve (S under 2).

## What the author expected, and what came out

Expected: bracket not excluded (yes); exact field alone excluded on most rows (canonical 2 of 4, alt 4 of 4); RM-v and
the halo not separable (yes). Not expected: RM-v and the halo both fall 5 to 10 sigma short of the measured force on
the two lower census rows (the by-hand range of 60 to 80 was too high for those rows).

## Limits

- **RM-phi was not built** (tables stop at |z| = 5.6 kpc). The bracket word does not depend on it here, because RM-v
  already holds the value.
- **The published value's source was not re-read.** 66.4 +- 2.2 is taken as the frozen row RKZ carries it
  (`closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates/TABLE.md:87`).
- KZD1's DR4 measurement is self-built, assumes a steady axisymmetric disc, and has errors of 14 and 43 Msun/pc^2.
- The pulsar rows are post-result and unblinded; they carry no word.
- Nothing here says which reading nature uses, and nothing is said for LCDM. Form B's open item 1 (no equation fixes
  the cold component's shape around a disc) stays open.

## Files

`rkz2.py` (stage1 / stage2 / pulsars), `rkz2_stage1.out|json`, `rkz2_stage1_MUTATE.out`, `rkz2_stage2.out|json`,
`rkz2_pulsars.out|json`, `rkz2_make_lean.py`, `RKZ2.lean`, `RKZ2_MUTATE.lean`, `rkz2_lean.out`,
`rkz2_lean_MUTATE.out`.
