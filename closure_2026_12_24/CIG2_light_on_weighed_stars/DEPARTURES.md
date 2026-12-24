# CIG2 first program: departures and slips (written before the reading)

- **P1. Two faults found by check (a) and mended before any reading.** The cut at 4 robust errors threw out every galaxy when the planted stars had no noise (width zero); it now keeps residuals up to 1e-6 dex at least. Light and go-between errors were stored under an object's address, which Python may hand out again; the object itself is now held. Neither touches a rule.
- **P2. Check (c) FAILS for blue and stays failed:** 1.23 +- 0.09 from 51 galaxies against 1.42 (0.062 dex, line 0.06) and 1.56. Red passes (2.20 against 2.08). Cause, looked up afterwards: KND1 (1.42) also took galaxies without DESI's own redshift. Of its 74 blue ones in the class 12 carry a redshift borrowed from a neighbour (flags above 0), so their star mass and colour label are worthless: they weigh 5 times their listed mass, and with spin 0.14, star speed 240 km/s and Sersic index 6 they are ellipticals, not blue discs. The frozen page asks for own redshifts only, and the 51 left read 1.23. RBC1's 1.56 does NOT carry them (it kept flags 0 and -1 only, and used other star masses, labels and a mix by central speed), so its difference from 1.23 is not explained here. RBC1 had already replaced KND1's word on weighed stars; no standing word changes.
- **P3.** The error from the weighing (section 5, part 2) is taken from the 500 draws through the slope of log A with the three numbers of the fit; the first 200 draws worked through in full are printed beside it.
- **P4.** DOES NOT FIT is read per footing: if either colour has p < 0.01, neither Q1 nor Q2 gets a word.
- **P5.** If one colour is low and the other high by 3 errors the word is FAILS BOTH WAYS; the page has no word for it.
- **P6.** The error of the joint a0 is that of log A on canonical, divided by the slope of log A with log a0.

Termination line: CIG2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Added after the blind program's report, before the reading:
- **P7. A fault of this program, found by the blind one:** the JAM table's radii and masses were taken as they are, on H0 67.77, where the page asks for H0 70. Mended (amendment A2, 1). The outputs of `checks` and `planted` were made anew; the 1.23 of P2 became 1.20.
