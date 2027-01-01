# MPD1 departures

Frozen page: 0597d36ca9.

- **D1 (written before any model number of the lane was computed; a detail the page left open).** For the censuses
  C-McKee and C-HF the page gives one midplane number each. For Q1 (the average over |z| < 100 pc) the census number is
  scaled by the row's own baryon ratio <rho_b>_{|z|<100 pc} / rho_b(0), and its sigma likewise. Q0 uses the census
  number as given.

- **D2 (seen after the run; no number changed).** On grid f = 2 every ODF1 solve stopped at the solver's iteration cap
  (400) with a last relative change of 2.2e-7 to 7.7e-7, above the solver's 1e-7 tolerance (f = 1: 15 to 23 iterations,
  below 1.1e-7). The change per iteration is two orders below the f = 1 to f = 2 difference (at most 0.89 %, K4), and
  the f = 2 values agree with the record's other program (EF tables) to 0.18 % or better. Stated, not repaired.
- **D3 (note on K2b).** K2b passes at 5e-13 because the Newtonian solve and the Gauss-per-cell divergence use the same
  discretisation, so it checks only the subtraction path (S2 shows it bites). The real baryon known answer is K2a, and
  the real second program is the record's EF tables (K3(C)).
- **D4 (POST_HOC, information only; cannot turn a word).** M9 (the potential at 400 pc) is scored on C-own only, as
  frozen. Across rows: the cold part's own contribution to Phi(400 pc), ODF1 minus baryons alone on the same row, is
  152 to 235 km^2/s^2 (canonical) and 175 to 266 (alt), while the room that Widmark+2021's 301.8 +- 6.0 leaves above the
  lightest baryon row (233.7) is 68 + 18 (3 sigma) = 86 km^2/s^2. This mixes rows and is read after the numbers.
