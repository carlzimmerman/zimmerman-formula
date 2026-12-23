# CLF5 departures and readings of the frozen criteria

Readings D1 to D9 were written 2026-12-22 before any lens was selected, any shear of the sample summed, and any forecast score seen: in the same command, just before the first run of `clf5_lenses.py`, whose table carries the file time 18:18:48. (No clock was read while writing; earlier drafts of this line gave guessed times.)

- **D1. No halo is missing.** With CLF2's equations (outside the edge the clock falls off by the charge-free equation) every share from 3 to 150 has exactly one halo at every m = mu r_M from 0.001 to 0.8. The clause "the largest X that has one is used" never acts. MK1's solver ends its halos on Newton's potential, not on CLF2's outside; at large m its halos end further in, so its end radii are only a rough cross check.
- **D2. Same share inside a bin.** X (ONE, REST) and the halo mass over the star mass (ORDINARY) are the same for every galaxy of a bin. So star mass scatter moves the halo with the stars, alike in both families. ORDINARY carries N as well, 0.7 to 3 (the first line of section 4 names all halos).
- **D3. Covariance per bin.** Eleven rings of one bin at a time, 200 sky patches, Hartlap factor (200 - 11 - 2)/199. Chi-square is the sum over the four bins, as section 5 says. The correlation between bins is printed as a check; the full 44 by 44 matrix is a reported check in stage 2.
- **D4. Denominator.** The lenses' shear is divided by the lenses' own source weights (WGH1 A1), with the random points' shear subtracted. A correction for false sources is made only if the counts exceed the line of section 3.
- **D5. TERM + REST.** Outside the edge the density is an NFW shape (the frozen concentration for the mass (1 + X) M_b), scaled so that all matter inside the ordinary radius of that mass is (1 + X) M_b. Like ORDINARY it is not cut at that radius. If the edge already holds more, there is no rest.
- **D6. Radius of an ordinary halo.** The simulated universe's own radius for its mass, as WGH1 used.
- **D7. Pairs.** S_pairs^2 is taken per row, draw and program: the weakest row by its score, less the square of that row without slow fall. The mean over the twelve other draws is taken after that. The smallest of published draw, mean of the others, blind program, and the two measured weights (0.876 +- 0.127, blind 0.852 +- 0.112) counts. Values of mu that WGH1 did not run are read by straight lines from its grid.
- **D8. TERM in the pairs.** The run of 3.8 Gyr starts at redshift 0.5; the stiffness is mu (1 + z)^1.5 at each moment. The pushed charge of a galaxy is the smaller of what light says lies inside the pair's distance and the charge inside its own edge at that moment, from CLF3's halo.
- **D9. Lenses on small holes** of the fine sky mask stay in; dividing by their own weights makes them harmless.

Written 2026-12-22 18:47:26 (`date`), after the controls and mocks, before any tangential shear of the lenses was printed or fitted:

- **D10. A few shared galaxies.** 73 of the 22,031 lone galaxies are also members of WGH1's pairs: a partner 0.4 to 0.5 dex lighter passes both rules. They stay in. 4.8 per cent of the lone galaxies' source uses fall on sources that a pair uses too (`clf5_common.out`).
- **D11. MUTATE.** In place of the measured signal stands 3 times the light bending of ONE(10) solved with the other footing's a0, N 1.3, X 59.5. The word must differ from the real one on each footing. It is graded with the real covariance and the voting rows. Output `clf5_planted_heavy.out`.
- **D12. Mocks.** Noise is drawn from the jackknife covariance of the cross shear; each sky gets its own noisy covariance (as from 198 patches), then the Hartlap factor. Truths have N 1.3, A 1; ORDINARY has the simulated own halos of the four bins (1.05e12, 2.16e12, 4.58e12, 1.35e13 Msun). The mocks use the main row; the weakest of seven rows, which counts, will be somewhat lower.
- **D13. TERM rows against what.** S_light of TERM, and of TERM + REST, is taken against the smaller of that family's own best and ORDINARY's (section 5).
- **D14. Extra control.** `clf5_fit.py dry` runs the whole of stage 2 on ordinary halos with the cross shear as noise. It touches no tangential sum of the lenses.
- **D15. ADDENDUM_A1.** Each bin's mean redshift; main row only; both powers also in the pairs (`clf5_pairs_history.out`).
