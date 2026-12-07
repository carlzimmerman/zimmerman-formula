PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA11 departures (each committed alone before the changed step runs)

## D1 (2026-12-07, after the first run of pa11.py; that run printed every mechanism word and then stopped in the kill-test block)

What the first run showed (kept as printed; no word below changes it):
- The kill-test block stopped with a float overflow: n(x) = 1 / (e^x - 1) at Saturn has x of about 830, so e^x
  overflows. Fix: the kill-test numbers use mpmath (40 digits) for n(x). Nothing else in the block changes.
- The frozen low-acceleration check is local (value and slope at y = 1e-3). M1a "with condensate" passes it at one
  scanned point. That is a local crossing, not the limit: a test medium in a point-mass potential tends to a uniform
  density far out, so its enclosed mass grows as r^3 and nu - 1 goes as y^(-3/2). The scan grid for c
  (logspace(-1.5, 1, 21)) also has no point at c = 1/2, where a self-gravitating isothermal medium's far field (the
  singular isothermal sphere, M_d = 2 c r) has the right low-acceleration slope and normalisation.

Added, INFORMATION ONLY (the frozen words and the frozen rows stand unchanged and are printed first):
- I1. The asymptotic slope d log nu_mech / d log y at y = 1e-6 (r = 1e3 r_M) for the best scanned point of each M1 / M2
  row, from the same integrator run out to r = 2e3. This tells a local crossing from a limit.
- I2. M1b (self-gravitating, attractive, normal phase and with condensate) with c fixed at exactly 1/2, the
  singular-isothermal-sphere match, scanned over ln z and rho_Q on the frozen grids: smallest D, and whether the frozen
  low-acceleration check passes.
- Neither I1 nor I2 can change a word. If they disagree with a frozen word, RESULT.md prints both, the frozen one as the
  word.

kappa = 1/2 FITTED. Footings never pooled. Nothing here is the framework's theory. Adopts nothing.
