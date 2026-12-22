# NWT1 departures from CANDIDATES.md (all after the first run, `nwt1_FIRSTRUN.out`)

1. **Three checks were badly built and failed on the first run (13/16).** The bound's numbers in sections 4 to 7 did not change.
   - The kernel and the extremal spectrum were compared with their on-axis values at a finite imaginary shift (0.02 and 0.005),
     where they differ from them. They are now compared with their exact closed forms at that shift, plus the on-axis limit.
   - The 10000 random spectra included lines narrower than the quadrature step, which gave false violations (ratio 241).
     Line widths are now kept at 0.02 of the band or more. Largest ratio: 0.990 of the limit. Narrow lines are covered by
     the closed-form kernel (at most 2 for every frequency), not by the random test.
2. **Added after the first run:** the ratio of w_max to sqrt(G M_b/r), noticed in the table; the superfluid's sound speed.
3. **M1 read from the paper, not assumed.** Blanchet and Le Tiec 2009 turns out to break P4 (see RESULT). The class graded by
   the word rule is the one named in CANDIDATES, with positive kinetic energy; their published model is outside it.
4. **Claim B** is stated in RESULT as a two-line argument; it has no script check.
5. **Not done:** P2 to P8 variants with rotation of the host medium; the l = 1 push; velocity-dependent internal forces were
   argued (P3), not simulated.
6. **After the blind review** (`../NWT1R_blind_review/REVIEW.md`, c33f14a3d3): all 12 corrections are folded into RESULT.md; none is
   disputed. No number in the tables changed, so `nwt1.py` was not rerun. The comment on Lean's `combine` now says that its
   either/or is assumed; the statement is unchanged and the file was recompiled. CANDIDATES' P4 listed stable and passive
   together; passive is the part the proof uses.
