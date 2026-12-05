# DR4RVV1 departures (append-only; each entry committed alone before it is used)

Information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane reads.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. No epoch-RV value exists
on disk at the time of any entry below unless the entry says otherwise.

## D1 (after the criteria ac219a7d95, before the forecast run; mock numbers only)

Seen: one timing sky each of P-0 and P-DR4 (mock; deleted and redrawn by the forecast with the same seeds): about 3,200
QUIET, 120-330 ACTIVE and 4,000 untested pairs; per-star false-alarm rate about 1.2 %; mock C1 factors 0.99-1.02.
1. RV-ACTIVE holds only about 2-4 % of the pairs, below what the registered fit can use (it needs >= 80 pairs per bin; a
   subset under 200 pairs is not fitted). So the twins T1 and T2 compare QUIET with the UNTESTED set (both large), and
   QUIET with ACTIVE only where ACTIVE has >= 1,000 pairs; the QUIET minus ACTIVE comparison is reported as the difference
   of median vtilde (all pairs, vtilde < 6) and of the anchor-bin median, not as a gamma-hat difference, when ACTIVE has
   fewer than 1,000 pairs. The same rule applies to the data.
2. The range table runs N = 5-120 (N above 120 uses N = 120's line, which flags slightly more; the mocks' transit counts
   stay below 120).

## D2 (before any epoch-RV value exists; after the coordinator relayed facts from the DR4 validation paper, arXiv 2612.02792, PROVISIONAL web read)

Seen: the relayed facts only (source-level rv_invalid_reason and radial_velocity_single_is_valid, 33.9 % valid; RV errors
underestimated by about 1.6 in open clusters; epoch spectra never invalidated, so spurious extreme transits occur; some RVs
corrected for astrometric motion) and 9 forecast skies under the D1 statistic, which were deleted unread (counts only) and
are redrawn under this entry. No epoch-RV value exists on disk.
1. Outlier rule (one spurious transit cannot make a star ACTIVE): when a star has N >= 6 valid transits, the single transit
   with the largest |v_i - vbar_w| / e'_i is dropped before L1-L3. L1 then fails if chi2 (of the N - 1 kept transits about
   their weighted mean) exceeds the 99th percentile of the same dropped-one statistic for N standard normals; L3 fails if
   the kept transits' range exceeds the 99.5th percentile of the dropped-one range; both percentiles tabulated by Monte Carlo
   (200,000 draws per N, N = 6-120, seed 20261205801; N = 5: no drop, section 2 as frozen). L2 is the trend fit on the N - 1
   kept transits, |b| / sigma_b > 4. So a companion seen in one transit only stays hidden; it is never mistaken the other way.
2. Source-level validity (works whatever per-transit fields exist): if the product carries a per-transit validity code,
   section 2's rule stands. If only a source-level flag exists, a star whose source-level RV is flagged invalid is NOT
   EVALUABLE, except when its stated reason is excess scatter or variability (scatter-like), then it is RV-ACTIVE. If
   neither exists, all transits are used. The converter records which case applies, before any value is read.
3. astrometric_motion_corrected (if present): no line uses it; the share of QUIET and ACTIVE stars carrying it is reported.
4. C1 stays the label-blind median calibration on the sample's own stars; the relayed 1.6 is quoted beside the calibrated
   factors as information. The paper's note on neighbour contamination against angular separation: the QUIET / ACTIVE shares
   are reported by angular-separation tercile (information, no line).
