# MCM1 DEPARTURES (written after the runs; none changes a class word or the lane word)

- **D1 (grading of the C3c grammar hits).** The vev grammar v = Lambda^(1-s) M_Pl^s lands at s = 3/4 (L* = 48.1 /
  40.7 pc) and s = 7/9 (328.2 / 277.3 pc). Criteria section 4 sends only *forced* members to MUT1 `evaluate`; these are
  grammar hits (NUMEROLOGY, P(>= 1 hit) = 0.92), not forced members, so they were not run. For the record: HFX1's
  L* window is by construction the range where form B's card holds (10 / 5 / 2 / 0), so a MUT1 run at 48.1 / 40.7 pc
  would return form B's row; at 328.2 / 277.3 pc the band reaches into the window but the value is above LMAX
  (G12 / G16 NOT GRADED).
- **D2 (MUTATE (b) frozen number).** The criteria planted "C2b's lock with a pure number 1e-9 inserted" and said it
  must then read LOCKS-PASSES. It does not: 1e-9 x 1.238e9 / 1.024e9 pc = 1.24 / 1.02 pc, below the window. The
  number that puts the lock at 25 pc is about 2e-8. That was a slip in the frozen number, not in the test. Both were
  run: 1e-9 reads "below window: G6 FAILS" (correct), and 2e-8 lands in-window and reads LOCKS-PASSES
  (`mcm1_derive_MUTATE.out`). So the test can see a planted lock. MUTATE (a), the planted forced vev plus a forced
  kappa = 1/2, reads LOCKED PAIR as frozen.
- **D3 (C1 environment reading, added beside).** Besides the frozen C1a (cosmic-mean density, a universal L*) and C1b
  (rho_DE), the quantum Jeans length was also printed as an environment law l_J ~ rho^(-1/4), calibrated to 25 pc at
  the solar neighbourhood. This is LSM1 M3's construction, applied to the condensate's length. It is information only,
  and it changes no word: the class TRADES either way.
- **D4 (C3c grammar in two forms).** The by-hand guess quoted the "lengths" form L* = l_DE^(1-w) L_H^w (5/7). The
  frozen grammar is the vev form (s). Both are printed:
  - vev form: hits 3/4, 7/9; 2.5 hits expected by chance;
  - lengths form: hits 5/7, 8/11, 3/4; 2.5 expected.

  If both forms are counted as tried, the look-elsewhere doubles. The verdict, NUMEROLOGY, holds either way.
- **D5 (wording).** Criteria section 4 lists "L* below ~1000 AU -> G1 by citation". The script's label for C3b and C4a
  reads "Solar System outside the screen (G1 by citation) and G6 FAILS". Both members are far below 21.8 pc, so G6
  fails on the window rule alone. G1 is cited from LSM1 M5b (a screen at 0.03 AU breaks G1), not re-graded here.
