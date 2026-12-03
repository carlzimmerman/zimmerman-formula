# OCR1 AMENDMENT A3: Cepheid disc route, near side of the Galactic centre only; bins at the dispersion bound dropped

2026-12-02 (21:40 EST). Committed alone after the DR3 Cepheid rehearsal (`ocr1_rehearsal_dc_dr3.py` / `.out`, as frozen,
NON-SCORING) and before any DR4 Cepheid or RR Lyrae number exists (the DR4 run has not been started). Criteria, A1 and
A2 otherwise unchanged. Halo routes (HB, HR) and the A1 headline are untouched. Adopts nothing.

## As-frozen reading (reported first, always)

DR3 rehearsal as frozen: gate D1 PASS (0.989); the curve is sensible from 5 to 16.5 kpc (V 210-243, s 8-49 km/s).
From 16.5 kpc out it breaks: V 256, 362, 348, 584, 301 km/s with the dispersion fit at its 80 km/s bound and vR up to
+-770 km/s. As frozen, P2_V20 and both disc slopes read BOTH EXCLUDED on DR3 from a broken pipeline, not from the sky.

## Why (checked star by star, DR3 only)

Of the 82 stars past R = 18 kpc, most sit at heliocentric d = 22-30 kpc toward l = 320-50 deg: beyond the Galactic
centre, seen through the bulge. Their implied rotation speed from proper motion alone (vR = vz = 0) is 400-1,400 km/s,
so their distances are far too large (extinction law / crowding behind the bulge, or not classical Cepheids). The
near-side outer stars (toward l = 90-270 deg) give 200-240 km/s. The twin TW-DC drew no such population.

## The changes

1. **Near side only.** The disc sample keeps stars with d cos(l) cos(b) < R0 (8.122 kpc): on the Sun's side of the
   plane through the Galactic centre perpendicular to the Sun-centre line. Every bin, every bracket.
2. **Bound bins dropped.** A bin whose fitted dispersion s sits at the frozen bound (s >= 79.9 km/s) is printed and
   marked NOT MEASURED; it is left out of the MWB1/LFL1 file. If that leaves a scored row without data, the scorers'
   own rule applies (as they read a short curve).
3. The DR3 rehearsal is re-run with A3 (non-scoring) before DR4, and printed beside the as-frozen one.

The cut was chosen after the DR3 rehearsal was seen (disclosed); it is geometric, uses no velocity, and was not tuned
(no other threshold tried). It removes the outer far-side reach: the outer disc rows then rest on anticentre stars.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
