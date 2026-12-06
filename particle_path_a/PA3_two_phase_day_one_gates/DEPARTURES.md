PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA3 departures (append-only; each committed alone before use)

## D1 (2026-12-06 about 19:00 UTC, after the first full run of pa3.py; that run is kept as run_main.log, first run)

What the first run showed that bears on the checks (its words are already seen, so everything below is POST HOC):

- **KA3 failed through a script fault in the check, not in the machinery.** The check compared family A's layout
  with "condensed iff -ln g_N,b > t - ln(1 + R)". The equivalence is g_N,b < g_c / (1 + R), i.e.
  -ln g_N,b > t + ln(1 + R). The sign is corrected; the graded scan (keyed on g_N,all) is untouched. The fault itself
  is kept as a twin, MT-KA3 (the wrong sign must give differences > 0).
- **KA4 FAILS as frozen and stays FAILED.** At n = 100 the set of hot layouts differs from the n = infinity row's in
  16 (canonical) / 22 (alt) layouts: ln rho spans enough that rho^(1/100) still re-orders points whose sigma are close.
  The word is kept. Added, reported only: the same comparison at n = 1e4 (to see whether the limit is reached at all).
  No family word depends on KA4 (the n = infinity row is graded on its own).
- **Added print (reporting, 13.3.1):** the exact n values on the grid where the H3 + H5 pair passes together, so the
  slope report can give the n interval.

## D2 (2026-12-06 about 19:00 UTC, coordinating session notes for parts already frozen; reporting only, no word of P1-P4 changes)

- **P6(d) gravitational-wave timing.** If light follows a metric containing the law-like potential Phi_theta
  (order v_flat^2 / c^2) and gravitational waves follow one without it, the differential Shapiro delay is of order
  2 |Phi_theta| L / c. Evaluated (in `pa3_p56.py`, SI) for v_flat = 200 km/s and L = 100 kpc, compared with the 1.7 s
  between GW170817 and GRB 170817A. Word: DISFORMAL ROUTE SURVIVES / DISFORMAL ROUTE FAILS THE GRAVITATIONAL-WAVE TIMING
  (by the factor delay / 1.7 s). (The order-of-magnitude estimate is the coordinator's; the arithmetic is checked here.
  The path to NGC 4993 crosses more than one halo; one halo is the floor.)
- **P5, the f = 0 end named.** f = 0 (no medium mass beyond the law's own halo) is the record's counted-once rule,
  "A halo is made of the charge its region brought." (RTS1 FORM_B_RELATIVISTIC_THEORY.md line 136, rule 5's
  statement), read with rule 6, where the law's halo is the cold component. P5 says so. P5 also reports its largest
  tolerated f as a mass: the medium's mass inside 30 kpc of a Milky-Way-like galaxy (M_b = 6e10 Msun, QX28's
  `expdisc(M_b, 3.2 rd_of(M_b))`) beyond the law's halo, in units of the baryonic mass (total and inside 30 kpc). It
  checks a pasted third-party estimate (not trusted): a uniform core of 4e11 Msun inside 60 kpc added to the law at
  30 kpc raises the acceleration by about 22 % (0.088 dex); tolerated extra mass inside 30 kpc about 0.3 x baryons.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.

## D3 (2026-12-06 about 19:25 UTC, after pa3.py and pa3_p56.py; POST HOC, reporting only)

H4 (X-COP) passed in no interval of any family. Added, reported only, no word changes: an oracle bound, `pa3_oracle.py`.
For each X-COP point take whichever of the two phases (QX28's condensed d_c or normal d_n) is closer to the data, and
grade H4 on that best-possible layout; also the best layout of each host taken whole (every 2^5 per host, which is
what any local rule can at most reach). If even the oracle fails H4, no phase rule of any form on these two phases
passes X-COP. Reading A only; both footings.

kappa = 1/2 and 5.41 FITTED. Adopts nothing.
