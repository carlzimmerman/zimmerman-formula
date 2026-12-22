# HSX5 departures (from CANDIDATES.md and from the frozen criteria), listed, not hidden

1. **Band solver copy.** `hsx5_band.py` is `aqual_efe_full_solve_2026.py` with one change: the external field is read from
   the command line and written into the pipeline's `GEXT_PHYS` before anything uses it. Everything else is the record's,
   including the estimator-bias calibration (control C1), which keeps the registered targets 1.2139 / 1.2592 at every field.
   The pins A1, A2, A3, E1, E3 (and E5 at 1.90) hold numbers of the 1.778 field, so they fail at 1.90 and 2.32 by
   construction; at 1.778 the copy passes 18 of 18 and returns the registered band to 1e-4. The alt footing of the band
   solver uses the pipeline's a0 1.13e-10, not 1.1312e-10 (as on record).
2. **Band at a field** = the registered construction: base seeds, total-mass floor to benchmark-corrected top. The 6-seed
   centres are printed beside and not graded. The fallback method of CANDIDATES (scaling with sqrt(nu(y_extN)) - 1) was not
   needed: each run took 81-87 s and 1.5 GB.
3. **Field MUTATE changed before it was run, after the main field results were read.** CANDIDATES planned "G2 at 2.32
   against the band of 1.778". That mutation cannot change a word (2.32 reads NO LENGTH against either band), so it would
   not bite. Used instead: the band of 2.32 at every field; it must change the word at 1.778.
4. **VERIFY mode** in `hsx5_field.py` was added after the scans were read, to check the interpolated strip edges with direct
   runs (`hsx5_field_<footing>_verify_<field>.out`). The strip quoted for alt at 1.90 is the directly run one (7.85-7.92 kAU);
   the interpolated one was 7.88-7.92.
5. **Dwarfs, lower-side errors.** The record symmetrises each dispersion error. The reading with the error on the side that
   faces the prediction was added after Leo V came out EXCLUDES on the Ups 4 reading. It is printed beside and changes the
   Ups 4 word for Leo V to BOTH FAIL.
6. **Cluster corners.** Ups 1.0 was added at the low end (not in CANDIDATES); it only lowers the minimum printed. Radial
   anisotropy beta 0.3 passed its code check (beta 0 equals PAL1's Jeans exactly) but is printed as information and not put
   in the corner list; it gives p 0.075 / about the same on alt, so it would move no word. The friendliest corner takes,
   for each of Ups, Milky Way field and segregation, the level with the highest statistic-1 p, plus the binary deflation
   at f_b 0.5 with Raghavan periods. The distance corners scale R_GC with D.
7. **Binary corner for statistic 1** is a construction of this lane (CANDIDATES): the published sigma replaced by the
   intrinsic sigma whose median simulated sigma-hat (CFG334 binaries, unclipped, calibrated per-star error) equals it. It is
   generous to model A, because the published samples were already velocity-clipped for members.
8. **Not computed:** membership stress (no per-star velocities on disk; no fetch), tides (r_t / r_h 8-13 with every bin
   inside 3 r_h; not modelled), a two-body filter for the binaries (as SHO31).
9. **Statistic 2 has no power here.** PAL1's binary likelihood gives p 0.55-0.90 to model A in every reading and 0.91 to
   Newton, 0.15 / 0.09 to the bare law: with single-epoch samples of 20-33 stars, unseen binaries can lift almost any low
   prediction to the measured values. It is graded as frozen and printed, but it decides nothing.
