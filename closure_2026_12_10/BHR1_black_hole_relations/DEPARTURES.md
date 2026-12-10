# BHR1 departures from FROZEN_CRITERIA.md

1. **vdB's own upper limits excluded.** The criteria named only the 16 audit entries. On the first run, 52 vdB rows
   showed asymmetric errors whose lower error equals the value (log M 0.00 with +x, or 6.41 -6.41). These are vdB's
   own upper limits, and they are now excluded too, giving 177 clean rows. First-run numbers, with them in and only
   12 of 16 audit entries matched: slope 4.82 [4.02, 5.72], scatter 1.03 dex. Those numbers are not graded.
2. **Audit name key.** Four audit names (N0315, N0383, N0541, N0741) did not match vdB's NGC0315-style names until the
   key was normalised on both sides. All 16 now match.
3. **galaxies.json:** one clean row with a null M_sph or M_gal was dropped (93 rows).
4. **MUTATE M1.** The literal flipped law g_N = g^2/(a0 - g) is negative for g < a0, so M1 was built as a sign flip of
   the correction (regressor log10(1 - x/2)). The bite test is that c moves by more than 0.5. It bites.
5. **Look-elsewhere set.** The frozen set covers 100 % of log[1, 20] at +-5 %, so the null cannot certify any
   coincidence. As frozen, every match reads NUMEROLOGY. Recorded so that no one reads this as a fine-grained test.
6. **R6 ceiling.** The collisionless-capture bracket uses a fully refilled loss cone at share-X density at r_infl.
   That is a gross ceiling, and it came out 0.51 against a by-hand guess of 1e-3. The word (DERIVED ONLY, X_BH < X)
   is unchanged.
7. **R4 boost bound.** It uses the full halo mass, share X included, together with nu. That double counts the law's
   halo and the cold field, so it is an upper bound. Reported, not graded.
8. **R1L alt word at the edge.** The offset of 1.880 equals 3 x the 68 % half-width (1.876) to three figures. The
   frozen rule gives INCONSISTENT. A different bootstrap seed could give TENSION. Not re-run, so as not to shop seeds.
9. **R5 PTA.** The BH-only field at 10 pc for 1e8 Msun gives nu - 1 = 8.1e-4, just under the frozen 1e-3. The host's
   stars only raise g there, which makes nu - 1 smaller.

## Addendum A1 (dormant black holes)

- D-A1-1. Gaia BH1-3 masses come from the DR4 photocentre orbit and parallax, with the visible star at 1.0 Msun
  (0.7-1.3 bracket). They are not on disk otherwise.
- D-A1-2. Q1 as frozen (one three-table join) returned 408 on sync and was ABORTED server-side on async. The same
  columns were fetched in two steps: Q1a (nss_masses, m2_lower > 3) and Q1b (gaia_source + nss_two_body_orbit by id,
  6 batches), then merged locally on solution_id.
- D-A1-3. Most nss_masses rows have m2 empty and only m2_lower (SB1 mass-function bound). The frozen "largest m2
  first" therefore ranks by m2_lower where m2 is empty. The top-ranked candidates (lower bounds of 10^2-10^3 Msun)
  are unphysical. They are kept as frozen and flagged.
- D-A1-4. For spectroscopic-only candidates (no semi_major_axis), 7a takes a_rel from Kepler with m1 + m2.
- D-A1-5. The second MUTATE (velocity window x 0) was not run as a query; it holds by construction.
- D-A1-6. Wide-binary safeguard counts: 1 of 2,686 merged candidate rows dropped, 0 in the cones.
