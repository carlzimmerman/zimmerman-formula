# DWP1 departures

Written before the forecast ran unless marked otherwise. No real speed has been read by a forecast program; `data/speeds.tsv` is opened by none of them.

- **D1.** Section 4 says the starting distances "fill the plane evenly". A slip: they fill space evenly (weight r_i^3 per unit of ln r_i). The plane version is run as a row.
- **D2.** Galaxies are not points: the pull is softened with 1 kpc in every model, r^3 / (r^2 + 1)^1.5. Touches only the closest links (2.7 to 7 kpc).
- **D3.** "Settled pairs" means item 47's reading: round speed at that distance, direction at random over the sphere. Check (c) needs that.
- **D4.** The turning on of sideways motion: h grows evenly in time up to the largest distance reached (or today, for pairs still moving apart) and is constant afterwards.
- **D5.** Check (f), "told at 3 errors", uses the lane's own measure: P3 of (L1 with speeds doubled) over L1. The free-A reading is printed beside it.
- **D6.** My first version of the check program also asked single orbits to agree to 0.5 km/s when the time step is made three times finer. Tight pairs that circle many times failed it (up to 6 km/s: they arrive a little earlier or later on the same path); energy was kept to 1e-4. Replaced by what the forecast uses: the spread of all orbits within 30, 150 and 600 kpc must hold to 3 per cent, and single first falls must agree with a second solver to 0.5 km/s.
- **D7.** The first orbit program worked in distance and angle and took millions of tiny steps at near head-on passages. Rewritten in x and y in the plane of the orbit, same equations; pairs whose largest distance is under 2 kpc are set aside (the closest link is 2.7 kpc). 1,500 orbits and 12,000 projected draws per link and model.

After the forecast:

- **D8. Check (f) FAILS.** Samples from L1 with all speeds doubled are told from L1 at 3 errors in 61 (canonical) and 59 (alt) of 100; the line was 90. By the letter the lane is NOT EVALUABLE. The measure itself is not dead: ordinary matter alone is told from the law and from halos in 89 to 97 of 100. I had set the line without working out what 33 links can give: they fix a common speed scale to 14 to 18 per cent, and up to half of the links may be strangers. The line is not moved. The stop rule of section 5 says the same about the real speeds: they stay unread.
- **D9.** `dwp1_grade.py` (section 6) was written before the main row had run. It stops by itself when no comparison is separable, and has never opened `data/speeds.tsv`.
- **D10.** `dwp1_data.py` had to read the speeds in the table to write them to their own file and to check the copy against the paper's column; it prints counts only.
- **D11.** Two rows added after the forecast, no word: every galaxy's distance good to 0.05 mag (about what the red-giant tip can give between two neighbours) and to 0.02 mag. The frozen row "depth" takes the distances as exact, which nothing measures.

After the blind report:

- **D12.** Check (a)'s second pair (5.815e12 Msun, 82.4 km/s sideways) reads -109.3 km/s only with constant sideways motion, which is LGF1's history and what the check used. With the growing sideways motion of section 4 the blind program reads -113.0. A difference of histories, not of integrators.
- **D13.** Row "wide": the mass spread of L1 and N doubled to 0.12, since speed goes as the root of mass where the outside pull or plain Newton rules. No chance rises above 0.19; no word.
- **D14.** Departure from section 7(g): the blind program was given D1 to D5 as clarifications and form B's halo table (`dwp1_halo.json`), so for form B it is not independent.
