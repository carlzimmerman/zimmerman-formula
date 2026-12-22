# NWT33 DEPARTURES

- **D1, before any grade.** The count of hot systems first asked for an unbroken run of usable bins from the heavy end; the noisy bin at lg M_gas 13.9 (54 systems, mean V/Vmax 0.38) broke the run and
  left one bin. CANDIDATES.md says "usable bins", so all usable bins are used. The first output had been seen; no grade had.
- **D2, before any grade.** The G13a harness starts its own file again as a worker; the lane's script did not pass that on and wrote nothing. Repaired, no number changed.
- **D3, after the first searches.** The frozen search (grid, then a coordinate search from the ten best) turned out to be too coarse: sets of rows it listed as never met together (X-COP, groups, G13a, law on)
  were met by later settings. A second pass was added for every job, law and no law alike: a fine scan on the three cluster-scale rows (86,400 cheap settings per bias), whose nearest settings go through all
  rows, then each smallest unmet set is searched again from the 30 nearest settings (12 at 10 and 20 per cent bias) and from the best setting of every combination of rows, until nothing changes. The frozen
  search's words had already been seen for the first jobs, both already ONE CURVE FITS BUT FOR G11a at bias 0. The pass can only add settings, never take one away. The fast copy was also made faster
  (single precision for SPARC, medians by counting); it is checked against the exact versions each time it starts.
- **D4, after the first searches.** The best curve is very steep, a jump that falls between two samples. The coordinate search was free in steepness (up to n = 200), as frozen. The best setting with n held to 2, 4, 8, 16, 32
  is therefore printed beside it. No line moved and the word is still read from the free search.
- **D5, after the first searches.** `nwt33_lensfloor.py` added: the lowest G11a score any share curve can reach, free at every lens mass, and never falling. It turns "no tried setting meets G11a" into a floor. Puffs 5, 6 and 8
  are tried only there. `nwt33_steep.py` added too: a scan of the three cluster-scale rows against steepness.
- **D6.** The criteria ask for the no-law wanted share only through part B; the map also lists it (one footing: Newton has no a0).
- **D7.** Error of the map: the 16 to 84 range resamples systems and redraws inputs. For classes of 7 to 13 systems the class median itself is lumpy, so the central value can sit near an edge of its own range.
- **D8.** Information not in CANDIDATES.md: part B with the hot systems' lumps at their fair share of gas, because the count puts light groups in lumps 0.7 to 0.9 dex heavier than that.
- **D9, after the numbers. The frozen MUTATE bites on alt only.** Observed cluster and group masses x 0.6 turn alt into NO ONE CURVE, but canonical keeps ONE CURVE FITS BUT FOR G11a: the one row it misses is a lens row that no
  cluster mass touches, and lighter clusters are met by the law alone plus a late step. A second mutation (lens data 15 per cent lower, same curve) was tried and changes neither word. The script therefore exits 0
  and **the frozen requirement is not met on canonical**. Not repaired by looking for a mutation that bites. What does change the canonical word: taking the law away (three rows fail), or masses x 0.6 read at 10 per cent bias.
- **D10, after the numbers.** `nwt33_extra.py` added: what the best curve does to systems that are in the map but not among the six rows.
