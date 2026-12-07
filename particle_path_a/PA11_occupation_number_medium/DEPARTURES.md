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

## D2 (2026-12-07, after the result commit b510f6d325; a correction to the lane's brief, relayed by the coordinating session)

- The frozen target nu(y) = 1 / (1 - exp(-sqrt y)) is the radial-acceleration-relation (RAR) FITTING FUNCTION, NOT the
  record's law. The record's law is nu(y) = 1/2 + sqrt(1/4 + 1/y), i.e. g^2 / (a0 + g) = g_N, equal to
  1 + n(2 arsinh(sqrt(y) / 2)). Its nu - 1 falls as 1/y at high acceleration, not as exp(-sqrt y). The record's
  standing rules say the RAR fitting function is never to be used as the law.
- CRITERIA.md section 0 calls the target "the record's galaxy law" and ties it to a0 = (1/2) c sqrt(G rho_Lambda). Both
  statements are wrong. CRITERIA.md stays frozen as committed. This note supersedes those two statements.
- The lane is finished on the frozen target. Every PA11 file now labels it "target = the RAR fitting function
  1/(1 - exp(-sqrt y)), which is NOT the record's law": RESULT.md title and first lines, the README row, and a
  "target_label" key in each json. No sentence calls the target the record's law.
- Added, INFORMATION ONLY and post criteria: the same metric, max |dlog10 nu| over 1e-3 <= y <= 1e2 with the same scans,
  against the record's law nu = 1/2 + sqrt(1/4 + 1/y). It runs with PA11_TARGET=record and writes `pa11_D2_record.out` /
  `.json`. The inverse test there uses the record law's density, computed numerically. Kill tests are not run there. In
  that file "REPRODUCES" means only "within 0.01 dex of the record's law"; it carries no frozen word.
- Added in RESULT.md: any nu > 1 can be written as 1 + n(x) with x = ln(nu / (nu - 1)), so the occupation form alone
  carries no content. The content is in what x is (here sqrt y). The faint-class fugacity paragraph (K-e) is dropped
  unless it is restated for the record's law.
- No Lean is run (none was planned).

kappa = 1/2 FITTED. Footings never pooled. Nothing here is the framework's theory. Adopts nothing.
