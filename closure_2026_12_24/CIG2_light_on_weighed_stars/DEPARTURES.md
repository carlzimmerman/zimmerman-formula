# CIG2 first program: departures and slips (written before the reading)

- **P1. Two faults found by check (a) and mended before any reading.** The cut at 4 robust errors threw out every galaxy when the planted stars had no noise (width zero); it now keeps residuals up to 1e-6 dex at least. Light and go-between errors were stored under an object's address, which Python may hand out again; the object itself is now held. Neither touches a rule.
- **P2. Check (c) FAILS for blue and stays failed:** 1.23 +- 0.09 from 51 galaxies against 1.42 (0.062 dex, line 0.06) and 1.56. Red passes (2.20 against 2.08). Cause, looked up afterwards: the earlier lanes also took galaxies without DESI's own redshift, whose star masses come from another catalogue. The 22 blue ones of these in the class read 3.5 +- 0.6; the 51 on DESI's own masses read 1.23. The frozen page asks for own redshifts only. So blue stars are weighed lighter here than in KND1 and RBC1, and their blue numbers (1.42, 1.56) carry those galaxies.
- **P3.** The error from the weighing (section 5, part 2) is taken from the 500 draws through the slope of log A with the three numbers of the fit; the first 200 draws worked through in full are printed beside it.
- **P4.** DOES NOT FIT is read per footing: if either colour has p < 0.01, neither Q1 nor Q2 gets a word.
- **P5.** If one colour is low and the other high by 3 errors the word is FAILS BOTH WAYS; the page has no word for it.
- **P6.** The error of the joint a0 is that of log A on canonical, divided by the slope of log A with log a0.

Termination line: CIG2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
