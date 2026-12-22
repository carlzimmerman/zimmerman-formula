# MGP1 departures

Criteria: `FROZEN_CRITERIA.md` (57eb8ea79b), committed alone before any script. D1 to D4 were written before any real speed was read.

- **D1. Lone in space.** The simulated true pairs that are replayed must also have no third galaxy above the lighter one less 0.4 dex within 1 Mpc of either, in three dimensions. Section 5 did not say so.
- **D2. Star-mass scale.** The mean of WFI2's "near" and "far" scales is used for all redshifts.
- **D3. A test corrected.** The first Kepler check left the galaxies' ordinary mass out of the expected period and failed (0.15 of the orbit's size). Corrected, and run without the 5 kpc softening: 1e-7 and 4e-6. The replay itself was not touched.
- **D4. What the lane can reach.** In a world without push the soft clock scores about 5 on the main row and 4 to 4.4 on the weakest forecast row. RULED OUT is therefore just out of reach on average; STRAINED is the likely word if there is no push. The lines stay where they were.
- **D5. Check (f) was badly built** and was corrected after the real speeds had been read. Its first form moved every second galaxy, which leaves half of the true pairs as they are (1,119 "chance pairs"). Now every pair is pulled apart by 6000 km/s (`mgp1_shift.py`). No graded number depends on it. The grading script was rerun without the old line.
- **D6. A stale file** of the first combined script (`mgp1_forecast.json`) was taken out; the two forecasts by footing replace it.
- **D7. Added after the fact:** `mgp1_after.py`, the grade without the widest or the nearest ring. It votes in nothing, but it shows that the word for CTS1's window leans on a ring neither picture fits.
- **D8. A slip in section 5.** "4.2 Gyr before the median pair" should read 3.8 Gyr (redshift 0.5 to 0.098). Found by the blind reader after the real speeds had been read. Both are given; no word changes.
- **D9. Check (h) is not fully passed.** Real speeds and ratios agree; the forecast in the widest ring differs by up to 0.08 against 0.07 allowed; at mu_K 0 the blind program's weakest row reads RULED OUT, this one's STRAINED. The milder word is kept.
- **D10. The mark FRAGILE** was added after the fact: without the widest ring the scores fall below 3 on the weakest row.
- **D11. Run again with all star masses on one scale** (`ADDENDUM_A1.md`, committed alone first). The catalogue's LOGMSTAR mixes two scales (MSS1). The programs ran unedited in a copy of the tree; with the old masses that copy returns `mgp1_grade.out` and `mgp1_grade.json` byte for byte. No word changes. The corrected numbers, with 3.8 Gyr, replace the published ones in `RESULT.md`.
- **D12. Added for the addendum's point 5:** `corrected/mgp1_a1.py`, every voting row without the widest ring; `mgp1_time.py` had only the data rows there. The mark FRAGILE stays everywhere but at mu_K 0 on alt, where the weakest row reads 3.06, on the line.
- **D13. Check (h) on corrected masses.** Speeds, ratios and forecast (3.8 Gyr) are now inside the lines. The words still differ at mu_K 0 (blind RULED OUT) and 3.5 (blind STRAINED); the milder ones are kept. The blind programs had only one row with 3.8 Gyr, so `corrected/blind/r5.py` was written here, on top of their functions.
- **D14. Not rerun on corrected masses:** the checks of the replay and of the errors' coverage, the power test, and the blind reader's attacks (friction, stripping, masses by peak halo mass).
