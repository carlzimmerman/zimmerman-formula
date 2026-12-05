# MVS2 departures (dated, append-only)

Criteria `FROZEN_CRITERIA.md` (3980ced94b). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

## D1, 2026-12-04, after the first run (kept as `run1/mvs2_RUN1.*`), before any word was written

- **C5 failed on my own code, not on MVS1.** The Hoyle-Lyttleton supply was coded as 4 pi (G M)^2 rho t / (G u^3),
  an extra 1/G (supply 1.19e32 kg). Fixed to 4 pi (G M)^2 rho t / u^3. No pass line changed. C1-C4 were unchanged by
  the fix.
- **The memory line was breached.** The C4 fine-grid quadrature built unchunked 18,000 x 20,000 arrays: peak resident
  9.9 GB against the 1.5 GB line (memory free 93 % before the run; the run finished in 11 s; no other lane was
  affected that I could see). Fixed by chunking 50 angles at a time: peak 0.36 GB in every later run.

## D2, 2026-12-04, after the second run, before any word was written

- Two information lines added to C6 (no pass line): the ram force on a hydrostatic core passed to the Sun, and the
  momentum carried in by the accreted charge, each as an acceleration of the Sun relative to the planets, over Mars's
  line. They are the drag terms a Sun-centred core leaves; the first run's C6 did not print them.
