# WFI3 departures

1. The sky's covariance uses 200 redraws of the hosts, not A4's 300.
2. The full light-halo line of UniverseMachine is drawn anew by A4's function at the sky's ratio of company; it is the same line.
3. In check 1 the errors are those of one draw of random colours in 27 cells; the mean of 20 draws is compared, so the chi-square (2.6 for 18) is lower than a true fit would give.
4. `wfi3_lensing_ratio.py` is post hoc and was written after the result. A first version also asked for a halo-mass link inside Simba, which its catalogue parts do not carry (it printed "nan"); that column was dropped.
5. The criteria call for no second program. One was asked for afterwards.
6. **A fault of the first program, found by the second.** Simba galaxies without any light in the catalogue (g = r = 100, so g - r = 0) were ranked bluest: 114 of 10,175 hosts. They are now counted as red (`python3 wfi3.py real fixed`). x goes from 0.90 +- 0.20 to 0.80 +- 0.19 (g - r); star formation is unchanged (0.92 +- 0.21); the words stay. The first output is kept as it was. `wfi3_lensing_ratio.out` and WFI2's `wfi2_red_share.out` were made again with the fix.
7. The second program was blind until its first output was saved. It had seen the title of one commit, which held no result.
8. The area was wrong (3833 instead of about 2720) and the distance scales of sky and simulation were not converted. Run again at 2720, 2600 and 3000 with six draws under WFI2's addenda A6 and A7; outputs in WFI2's `a6_area/`.
