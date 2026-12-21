# SHO17 departures

- **D1, control failed on the first run.** The rebuilt clock device reflected shells at the wall without conserving energy and gave
  R_3 = 314 kpc where the record has 75. The outgoing speed is now set from the energy at the start of the step, as the record's
  device does; the control then passes. E5's numbers of the first run are void (its word is the same).
- **D2, a check of this lane failed and was rewritten.** The first version read the shell files at z = 0.3 and did not reproduce
  SHO6's 8.97 / 9.90. The cause is in the record (straight line in z between z = 0 and 2.2), not in the script. Both readings are now
  printed: (a) the record's own interpolation, (b) the files' own z = 0.3 outputs.
- **D3, not blind.** The five needs, SHO6's result and hand estimates for E2 and E6 were known before round 1; CANDIDATES.md says so.
- **D4, run time.** The full script takes about two minutes with two processes, not one.
- **D5, stop rule.** E12 meets REACHED and TREND and has no freely chosen start, so the letter of the stop rule allowed another round.
  The lane stopped all the same: E12 fails the second test by 7 to 11 times, its lump is complete at decoupling when baryons were
  smooth, and its pull is not the one in the adopted action.
- **D6, numerics.** E4, E7, E9 and E10 sort shells and are noisy: E10 moves by 15 % (log M_b 8) and 41 % (10.7) with resolution or step.
  Their words do not turn on this (spreads of 3.4 to 27 against a line of 1.26), their second digits do. E6 was rerun with more
  shells after its first run gave a spread of 1.32 on alt; at 2000 shells it is 1.21 / 1.23. E6 is close to the 1.26 line.
