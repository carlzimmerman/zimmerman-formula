# RNG1 departures from the frozen criteria

1. Two checks had been drawn wrongly and were replaced before any fit ([AMENDMENT_A1.md](AMENDMENT_A1.md)).
2. The sources print no columns as numbers; they were read off figures (how: rng1_data.json).
3. I had looked at the columns before the fit but after the criteria were committed.
4. Seen matter (section 3, second line) was not worked out: the search gave no stellar column by radius beyond 10 kpc in numbers. At 11.5 kpc the census has about 13 Msun/pc^2 of stars and 8 of gas; the ring's own column there would be about 21 / 17, as much again.
5. The prior on the scale k was too loose. It let a prediction 29 per cent too low pass, and that made the word RING for one source. Kept as frozen, and said so in the result; the fit with the scale held is post hoc.
6. `rng1_heights.py` was written after the fit.
