# MGP1 addendum A2: the lane run again with the catalogue's true sky area

2026-12-22. Written and committed alone, before any simulated speed, forecast or score with the new area was computed. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.

**Why.** The simulated galaxies get their star masses by number: the simulated galaxy and the DESI galaxy with equally many heavier ones per volume count as equal (criteria, section 3; WFI2's code). The volume needs the catalogue's sky area. WFI2 took 3,833 square degrees, and this lane and its blind program took that over. Another lane reported that this looks too large. Checked here:
- The catalogue's own paper (arXiv:2610.20919, abstract and section II.1) gives **2,680** square degrees. 3,833 is not in it.
- The largest VMAX in the file, 6.1899e8 (Mpc/h)^3, is the volume out to redshift 0.5 over 2,680 square degrees, to 0.01 per cent (Omega_m 0.3152).
- Its 2,208,102 galaxies with r < 19.5, at the survey's 864 per square degree (arXiv:2208.08512), would fill 2,556: small holes.
- Counting on the sky gives 2,500 to 3,000, by cell size.

3,833 is 1.43 times too large, so DESI's numbers per volume came out too low by that factor.

**What it touches.** The simulated galaxies' masses only: which simulated pairs are chosen, how their speeds are scaled and weighted, and the forecast. The real pairs and their speeds do not move.

**The rerun.**
1. In a copy of the tree outside git, `AREA` in `wfi2_lib.py` is set to 2680. Nothing else changes from addendum A1's corrected run (MSS1's masses). In order: forecast and MUTATE twin on both footings, `mgp1_grade.py`, `mgp1_time.py` (3.8 Gyr), `mgp1_after.py`, `mgp1_shift.py`, `mgp1_a1.py` (point 5). Also `mgp1_check.py` and `mgp1_power.py`, which A1 left out.
2. **Control first:** the same copy with 3,833 must give A1's `mgp1_grade.out` back exactly.
3. Same rows, same lines (3 and 5), weakest voting row counts.
4. **The word to quote** is the one with all three faults mended (masses, time, area). It replaces the published one, whichever way it goes. If the control (no slow fall) reaches 3 on the main row, the word is NOT EVALUABLE, as in the criteria.
5. FRAGILE as in D10: the mark stays if, without the widest ring, the weakest row falls below 3.
6. **Second program:** the blind programs again with 2680 in place of 3833 in `sim.py` and `dens.py`, else as in A1. Check (h) is read again. If the words differ, the milder one is kept.
7. **Spread, no vote:** the main row with 2,556 (holes counted out) and with 3,000.

**Seen before writing this:** all of A1's numbers; the other lane's shift of the simulated mass cut (DESI 10.6 lies near 10.61 with 3,833, 10.51 with 3,000, 10.45 with 2,600). No speed or score with a new area.

**Expected.** The simulated pairs become lighter galaxies, so slower at equal listed mass; the ratios rise by a few per cent, and the case against a soft clock hardens a little. CANNOT TELL stays on both footings 0.7; mu_K 0 passes 5 on the weakest row 0.2; no slow fall stays ALLOWED 0.9.

MGP1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
