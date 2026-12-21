# NXI1: departures from FROZEN_CRITERIA.md (ba51c0130e) and corrections after the audit

**Added after the criteria**
1. `nxi1_covariant.py` and section 7 of `NXI1.lean` (`covariant_variance`, `kappa_curvature_coefficient`, `half_iff_coefficient`), started after the SPARC numbers. The criteria called P4 "standard" with a finite
   R term open. The covariant subtraction gives a negative variance, and kappa is that free coefficient. This only weakens the route. The audit found the same by its own series.
2. S7 (how long the noise lasts) and the identity checks I1 to I8 in `nxi1.py`; the mock distances and the rule for both footings in `nxi1_sparc.py`. All after the audit. No frozen word moved.
3. D2 is also printed at mass-to-light centres 0.4, 0.7 and 0.8, D3 also compares shapes, and there is a SPARC mutation run. None enters a word. The mock settings (5 % floor, noise correlated along radius) were not frozen; the frozen control itself ran on canonical, centre 0.5, only.
4. The literature search came after the numbers. It changed no number.

**Errors in the criteria, found by the audit**
1. P1 does not say which mean it uses. It needs a mean over imagined copies of the universe: one more postulate.
2. D1 was called AG6B's line "unchanged". AG6B asks for a pass on both footings; the criteria score each alone. By AG6B's rule the curve fails.
3. The premises hold for vacuum energy alone, so the alt footing is not covered. The rule for the first line of the result should have asked for canonical only; the result follows that stricter reading.
4. Rule S3 of the campaign makes a route void that works in four dimensions only. The criteria said "reported as a limit".
5. TVP-1 is not "the same three fields": its noise is 2.17 times larger. MOND-DYN2 is not "excluded"; only its fixed-noise floors are.
6. The gap to the usual relation is 0.070 dex; 0.076 is the gap to the adopted law. The 0.47 to 0.71 band has no script on file (SHO15).

**Errors in the first scripts, fixed**
1. A series term was y^4/840; it is y^4/280. Effect below 2e-8.
2. D3 printed only the kinder of the two errors; both are printed now.
3. "No noise beyond z = 0.028" now reads "negative variance". The perihelion shifts are now called backward.
4. Four wrong copies fail for weak reasons (`rms_not_half`, `floor_not_half`, `gN_bounds`, `premises_exist`: a pattern or shape does not match). They are kept. The gap is closed another way: the audit proved in Lean that all 26
   wrong statements are false (`NXI1_TWINS_FALSE.lean`). A copy for `gauss_isNoise` was missing and is added.
5. "The adopted law is not free-field noise" was argued from the size of the coupling; the right reason is its shape (not Gaussian).
6. `nxi1_covariant.py` had no control. It has one now (`NXI1_MUTATE=1` leaves out the Van Vleck factor and exits 1).
7. The first line named one free choice; there are two (lambda and the subtraction).

**Not done:** three of the four frozen mutations are checks inside `nxi1.out`, not separate files. I4 to I7 are stated there, not tested.
