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
