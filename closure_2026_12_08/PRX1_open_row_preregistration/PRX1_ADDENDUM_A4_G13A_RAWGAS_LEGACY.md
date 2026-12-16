# PRX1 addendum A4: G13a re-registered on the raw eRASS1 gas normalisation and the KiDS-Legacy shear

Written 2026-12-16 on Carl's dated decision (closure_2026_12_16/CARLS_DECISION_2026-12-16_G13A_SIGNATURE.md).
Amends section 1 of PREREG_OPEN_ROWS.md, form B side only.

## The act (two parts)

1. **Gas normalisation.** For G13a, the record's catalogue gas normalisation GS4 (+0.005 dex, the median of 33
   single-aperture slope-converted rows, rms 0.116) is replaced by the raw eRASS1 photon normalisation of RAW13b:
   AtomDB 3.1.3 APEC, per-tercile F = [1.406047524129914, 1.2941958414499861, 1.241652307592411], slope s = 2.825
   (+0.094 +- 0.006 dex). Independent agreement: five X-COP profiles +0.099 (rms 0.031); the two profile-read X-COP
   rows inside GS4 +0.122.
2. **Shear (D13-B).** The form B side is graded on the KiDS-Legacy shear stack KLC1 (`set_LEGACY`), a deeper KiDS
   release as section 1 (a) names. Departure from section 1 (a), stated: section 1 asks for a profile "produced by
   those survey teams"; KLC1 is the record's own stack from the public KiDS-Legacy catalogue with the record's
   estimator (reproduction controls in KLC1 and G13A_LEGACY_RAWGAS K0).

Grader: ZN4's G-OUT-M3 Z, unchanged, with only those two inputs replaced, exactly as G13A_LEGACY_RAWGAS ran it
(criteria 4f23f72eb0, result 3391c3f220). Line |Z| <= 2 in both h cells.

## The re-grade (already computed; read from G13A_LEGACY_RAWGAS, not re-run)

| footing | f* 0.034, h 0.672 / 0.686 | f* 0.0615 | word |
|---|---|---|---|
| canonical | +1.256 / +1.546 | +0.910 / +1.283 | **PASSES** |
| alt | within 0.003 of canonical in every cell | | **PASSES** |

**G13a, form B: PASSES, FRAGILE.** One of five fragility items crosses: ARF x1.1 at f* 0.034 gives +1.855 / +2.001, over
the line by 0.001. Variant slope (s 2.7774) and the X-COP-calibrated gas both pass. Controls K0, K0b and MUTATE passed
(the gas substitution is load-bearing: record gas gives +3.663).

## Disclosure

This re-registration was signed after the sweep's numbers were known; G13A_LEGACY_RAWGAS was not blind. The case for the
gas part rests on three independent readings that agree with each other and disagree with GS4; the case for the shear
part is section 1's own naming of a deeper KiDS release. The LCDM side of section 1 is not re-graded here; its
like-for-like word is printed as before (CANNOT BE DECIDED, leaning SHARED) until D13-L1 or D13-L2 arrives.

Board after this act: 11 PASS / 4 FAILS (G0b, G2, G10c, G11a) / 2 NOT DECIDED (G15, G16), each footing.

kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a
particle.
