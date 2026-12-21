# SHO23 departures from PLAN.md

1. **Gas beyond the last measured radius (changed before any a0 of this lane).** The plan continued the last gas ring as an exponential with SHO15's gas length. The mass models
   then held more gas than the catalogue: median 1.31 times 1.33 M_HI, up to 7 times. With half that length the median is 1.06. Half is used; the full and a quarter length
   are one more item of the budget (half the difference). The choice was made on the gas mass alone.
2. **Added after the result; changes no number of it.** `sho23_after.py`: fit quality with and without the disc field, route B inside and outside two disc lengths, the same comparisons on
   the mocks, a tight mass-to-light prior. Written because route B moved against the expectation in the plan. Its outcome weakens the whole-sample value and stands beside it in RESULT.md.
3. **Expectation in the plan was wrong.** It said route B would rise and route A hardly move. Route B fell by 9.2 % and route A rose by 6.8 %. Nothing was changed because of it.
4. **Order of runs.** The mock generation ran beside the real-data fit, and the real a0 of the baseline was seen before the sealed mock values were opened. The analysis code was not changed in between.
5. The comparison with QX8 has a second limit (95th percentile below half the size of the correction) that the plan did not name.
