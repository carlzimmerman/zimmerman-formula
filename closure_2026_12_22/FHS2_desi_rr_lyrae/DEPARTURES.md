# FHS2 departures from the frozen criteria

1. **KA3 failed as frozen** (the Keck list's speeds are 44 km/s too low). [AMENDMENT_A1.md](AMENDMENT_A1.md), written before any made-up star or any fit, changed the check and raised every Keck speed by 44.0 km/s. Without the shift the answer moves by 0.01 (variant v22).
2. **A slip in my program, found by the blind repeat, changed the words.** Rule 3 of section 3 removes a radial-speed star whose sideways speed is more than 3 errors above 533 km/s. My line for that error left out the correlation between the two motion components.
   With it, a K giant at RA 47.5132, Dec +38.0819 (640 km/s sideways) is 2.94 errors above the line, not 3.21, and **stays**. The first run is kept as it was in [first_run_with_slip](first_run_with_slip/) (canonical 0.750 +- 0.077, alt 0.722 +- 0.075, both FAILS COLD).
   The one line was corrected, the made-up samples were drawn again for the corrected list, and everything was graded again. The headline is the corrected run.
3. **Variant v23 was added after the blind repeat:** the same with that K giant left out.
4. The first run's result files were kept outside the repository while the blind repeat ran, so that its author could not meet them. The criteria, the amendment, the data and the program were there; the program was opened only after the blind numbers were locked
   ([hashes](BLIND/sha256_before_opening.txt)). The blind author had seen the mean and scatter of my made-up samples in a commit title, and FHS1's public result.
5. v19 blanks the motions of the radial-speed stars but does not put those stars back into the sideways-motion list, which is what FHS1 did. Effect 0.02. Left as it is.
