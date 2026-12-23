# TNG1: where the work departs from the page

Written before any speed of a TNG or EAGLE satellite was read, unless a line says otherwise.

- **D1. Time.** The page says 07:15; it was committed at 07:05.
- **D2. The centre's stars in V_c.** The page's half sentence is unclear. Done: the centre's star mass, at most half of M500, sits at the middle; the rest of M200 and M500 fixes an NFW shape.
- **D3. (M500 - stars)/(M200 - stars)** is kept between 0.30 and 0.95, so that a shape exists.
- **D4. Stripped satellites** are chosen within each bin and host class by their bound dark mass over the median of centres of equal star mass (0.1 dex). The halo finder gives less bound mass near a centre; the choice is made inside one bin for that reason.
- **D5. EAGLE.** FlatHub's unit labels for M_Crit2500 and R_Crit2500 are wrong (plain solar masses, physical kpc; the mean density then comes out as 2500 times critical exactly). They are used for the mass check only. EAGLE's star mass is the total one.
- **D6. The error of 27 planted rooms** is not used for t: rooms as large as TNG300 overlap in UM. It is 0.09 to 0.12 and is printed.

- **D7. Times typed ahead again.** Amendment A1 says 07:25 and was committed at 07:12; A2 says 07:17 and was committed at 07:15.
- **D8. Output 86 does not exist** at the server (only 78, 79, 84, 85, 91, 99). The printed check on the length of the interval therefore compares the two pairs at hand: 84-85 (0.19 billion years) and 78-79 (0.27). The centre's own motion is 2 to 13 per cent smaller over the longer interval. A row without a vote makes that motion 1.3 times larger.
- **D9. TNG100's neighbouring output** was not fetched; check (e) rests on the first reading (amendment A2).
- **D10. TNG100 and EAGLE** came with the first download as small tables from the same server; the page names them.

- **D11. After the reading, no vote:** `tng1_jumps.py` (centres that jump; the question came from the blind program's list), `tng1_free_words.py` (the line over the whole range of t), `tng1_joint.py` (OFC2's count), `tng1_pairs.py` with its two variants (`first`: listed velocities as they stand; `core`: every galaxy by its core's way).
- **D12. The reading without a centre** is the blind program's own idea and program, asked for by me a second time after I had seen the mended numbers.
- **D13. The blind program's second part** had read amendment A1, which names the t I expected (near 1).

- **D14. TNG300's own pairs as the sky** (`tng1_direct_sky.py`): made after all readings were known, because the blind program showed that t credits the centres' motion to the lost galaxies. No vote. How much a clock slows a pair still comes from UM's pairs.

- **D15. What was visible when A2 was committed.** The checks of A1 had printed how fast the centres of the main class swing, bin by bin (`tng1_mend_checks_first.out`). That nearly gives the mended speed. "Before any mended speed" is right by the letter only.
- **D16. After the review** (`review/REVIEW.md`): `tng1_kept_words.py`; the page was rewritten. Taken back: "at any t from 0 up", "excluded in every row", "whatever the lost galaxies do", "well supported", "ground (c) is met".

Termination line: TNG1 departures; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
