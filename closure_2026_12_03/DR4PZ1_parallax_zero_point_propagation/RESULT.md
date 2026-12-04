# DR4PZ1 result: the DR4 parallax zero point propagated through the real wide-binary samples U and V

**POST HOC, not blind. Information only.** The mock-shell bracket and the near-far numbers were on record before this lane. The
registered DR4 wide-binary labels stay UNDECIDED on both footings, and the frozen chain is unchanged. Statistical errors only.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Nothing is adopted. Nothing here says data confirm,
support, rule out or close anything. Criteria: `FROZEN_CRITERIA.md`, committed alone first (eda2ff84b7). Three departures
(`DEPARTURES.md`).

## The word

**CARRIES PART** (variant A, membership fixed; the same on both footings, because r_b carries no a0). Twins passed: TPa 8/10, TPb
8/10, TPc 10/10. The second path passed.

**In plain words.** A DR4 parallax zero point of the size measured here (+0.036 mas against DR3) lowers the excess in both samples. It
lowers the far sample (V) more, so the near-far gap shrinks: from 5.3 sigma to 3.9 sigma at the Q1 value, and to 3.0 sigma at the
top of the allowed range. That is a 44 % fall of the gap at most. The gap goes to zero only at a shift of +0.205 +- 0.053 mas, about
six times the measured DR4-DR3 offset and outside the allowed range of -0.005 to +0.076 mas. Note also that at that shift the flat
excess of both samples is gone too (U level +0.001, V level -0.010 at +0.20 mas). The rise with separation hardly moves (changes
of 0.005 or less within the allowed range).

## Q1: DR4 minus DR3 parallax on disk (`pz1_q1.out`)

- 3,731,494 stars carry the same source_id in both extracts; 3,730,301 pass the G and position check; **1,038,463** pass the quality
  cuts (G < 17, RUWE < 1.4, ipd <= 2, |b| > 15 in both; DR4 S/N >= 40; DR3 parallax >= 4 mas) and the clipping.
- **M1: p_DR4 = s1 p_DR3 + c1, c1 = -35.23 +- 0.12 microarcsec, s1 = 0.99984 +- 0.00001** (HEALPix level-5 block bootstrap, 200
  resamples; star bootstrap +-0.06). The shift that brings DR4 onto DR3 is +0.0362 mas at U's median parallax (5.94 mas) and
  +0.0357 mas at V's (2.82 mas, extrapolated below the 4 mas floor of the extracts).
- The bootstrap error is far below the spread across magnitude and colour (information): bin means run from -28.6 (G 14-16) to -41.5
  (G 12-14) microarcsec, and from -38.5 (blue) to -29.0 (red). M2 gives +6.0 microarcsec per mag of bp_rp. With the DR3 parallax
  floor at 5 mas c1 is -35.9; on U's own member stars it is -35.3. These variations sit inside the DR3 bracket.
- **Allowed range** (Q1 +- 2 sigma, plus the symmetric DR3 scan of +-0.040 mas; no repository file gives a DR3 zero point for such
  stars): **[-0.0045, +0.0764] mas.**
- For comparison: OCR1's Cepheids gave -0.044 mas with a scale of 0.991 on a faint, distant population. Their parallax bins ran from
  -0.047 to -0.126 mas, so that relation is not a good guide for bright stars at 2-20 mas. The public value (about -48 against
  -21 microarcsec on quasars, so a 27 microarcsec DR4-DR3 shift) is PROVISIONAL (DR4LIT3 web summary) and is used only as a scanned
  value.

## Q2: the scan through U and V (variant A, membership fixed, Newton reference recomputed; `pz1_scan.out`)

| scan | shift | U level | V level | U rise | V rise | D = mid_V - mid_U | z |
|---|---|---|---|---|---|---|---|
| S0 as registered | 0 | +0.0419 | +0.0866 | +0.0154 | +0.0482 | +0.0553 +- 0.0109 | +5.07 |
| S1 Q1 alone | (p - c1)/s1, about +0.035 | +0.0349 | +0.0671 | +0.0180 | +0.0472 | +0.0432 +- 0.0111 | +3.88 |
| S2 Q1, DR3 -0.040 | about -0.005 | +0.0430 | +0.0858 | +0.0119 | +0.0509 | +0.0596 +- 0.0116 | +5.15 |
| S3 Q1, DR3 +0.040 | about +0.075 | +0.0267 | +0.0474 | +0.0114 | +0.0467 | +0.0354 +- 0.0110 | +3.24 |
| S4 OCR1 offset | +0.044 | +0.0333 | +0.0611 | +0.0168 | +0.0427 | +0.0381 +- 0.0108 | +3.51 |
| S5 PROVISIONAL public | +0.048 | +0.0314 | +0.0602 | +0.0161 | +0.0446 | +0.0393 +- 0.0111 | +3.54 |
| S6 OCR1 full relation | (p + 0.044)/0.991 | +0.0230 | +0.0502 | +0.0178 | +0.0483 | +0.0392 +- 0.0110 | +3.57 |
| S7 sign mutant (info) | -0.044 | +0.0518 | +0.1051 | +0.0135 | +0.0553 | +0.0703 +- 0.0116 | +6.06 |

Level errors are about 0.005 and rise errors about 0.010-0.011. Changes in the flat level from S0: U -0.007 (S1), -0.015 (S3), -0.009
(S4), -0.019 (S6); V -0.020 (S1), -0.039 (S3), -0.026 (S4), -0.037 (S6). The combined rise stays between +0.030 and +0.034 throughout
(S0 +0.0317 +- 0.0076). The grid (-0.200 to +0.500 mas, step 0.025) is in `pz1_scan.out`.

**Variant B (re-selection within U + V on disk; information):** close to A. D at S1 is +0.0437 (z 3.96) and at S3 +0.0290 (z 2.66).
The zero of D is at +0.176 +- 0.036 mas, and the rule reads CARRIES PART. Pairs that would enter V from beyond raw 500 pc are not on
disk (an estimated 650-1,400 at the positive shifts), so V' lacks its new outer edge.

## Q3

- D falls to zero at **b = +0.205 +- 0.053 mas** (one crossing; slope -0.20 per mas), and z falls below 2 at +0.098 mas.
- Both points lie **outside the allowed range** [-0.005, +0.076]. Inside that range the smallest |z| is 2.97 and the largest fall of D
  is 0.026, 44 % of D(0) = +0.058 (grid). By the rule that is CARRIES PART.

## gamma-hat on the registered 7,416 pairs (information; registered labels unchanged; `pz1_gamma.out`)

S0 reproduces 1.1375 / 1.1575 exactly. The shifts in gamma-hat (canonical / alt), with fit sigma about 0.045-0.049:
- Q1 alone: -0.0200 / -0.0100
- +0.044: -0.0200 / -0.0075
- +0.048 (PROVISIONAL): -0.0200 / -0.0075
- OCR1 full relation: -0.0175 / -0.0075

Membership is fixed.

## Checks, twins, second path

- K0 (recomputed sep, d, masses and v_perp equal the catalogues): exact. K1 (the lane's sky copy equals ASX1's stored H0 skies): 4/4
  per sample.
- K2 (S0 pools against DR4UX1 within 0.003): FAIL by 0.0001 on U's mid pool (+0.0514 against +0.0545). This comes from different sky
  and bootstrap streams. See D-PZ1-01; nothing was changed.
- TPa: a planted +0.150 mas was recovered within 2 sigma in 8/10 (delta0 from +0.066 to +0.237, sigma about 0.04). TPb (no offset):
  8/10. TPc (sign mutant): the gap was worse in 10/10.
- Second path: the per-pair exponent alpha_i = 1.5 - 0.5 dlnM_t/dln d (median 1.28 in U, 1.30 in V) matches the full recomputation
  within 10 % of the shift for 99.7-100 % of pairs. The constant 1.25 does so for 94-99 %.

## Caveats

- Q1 gives DR4 relative to DR3 only, and only at d <= 250 pc. V's stars rely on extrapolation, though the scale term is about 1.6e-4,
  so it barely matters. The DR3 absolute point is a symmetric scan, not a measurement.
- Offsets that depend on magnitude, colour and position (about +-0.006 mas between bins) are not propagated star by star.
- The reference is thermal-eccentricity Newton. A parallax shift moves the flat level of both samples about as much as the gap.
- Statistical errors only.

## Files

`FROZEN_CRITERIA.md` (eda2ff84b7); `pz1_q1.py/.out/.json` and `INPUTS_SHA256.txt` (8c3bf68170); `pz1_gamma.py/.out/.json` (eee080b39c);
`pz1_scan.py/.out/.json`, `DEPARTURES.md` and this file (result commit). Input copies are under `_external_data/dr4pz1_inputs/`
(not in git). Compute: Q1 90 s (1.2 GB peak footprint), gamma 5 x 43 s, scan 854 s.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No registered label changes.
