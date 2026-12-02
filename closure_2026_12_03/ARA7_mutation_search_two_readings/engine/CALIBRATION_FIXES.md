# ARA7 engine: fixes to the gate and check code found by calibration (FROZEN_CRITERIA section 4: fix, log, re-run)

- **F1 (2026-12-03, first calibration run).** Tool check T4 (the second route for the QUMOND quadrupole: CW1's l = 2
  multipole near the Sun against the KT7 integral) FAILED at 3.6968e-26 against 2.4645e-26, a ratio of 1.50001.
  - Cause: a unit slip in the check, not in a gate. `FiltSolver.q2_route2` already returns Q2 = 3 c2 = 1.5 |g_r,2| / x (units
    a0 / r_M); the check multiplied by a second 1.5 when converting to SI.
  - Fix: the SI conversion is a0^(3/2) / sqrt(G M_sun) alone. The two routes then agree to about 1e-5.
  - No gate used the slipped line (G1 uses the KT7 integral, T2 already matched ARA2 / ARA3a's 2.4645e-26 exactly).
  - The first run was stopped after calibration case 1; the run was repeated from the start.
- **F2 (2026-12-03, second calibration run).** Tool check T6 (e4's V1 inside this run: Arm A reproduces the band anchors)
  FAILED at 1.1614 / 1.1564 and 1.1917 / 1.1917 against 1.1614 / 1.1814 and 1.1917 / 1.2267.
  - Cause: the check was read from the mu_10 call of the estimator. `e4.one_seed` applies one two-body benchmark f_tm to every
    case in a call, and this engine gives each kernel its own f_tm (as the isotropic lane did for its kernel), so in the mu_10
    call Arm A's 'corrected' grade carried mu_10's benchmark. The total-mass anchors (no benchmark) matched exactly.
  - Fix: T6 is read from a call whose benchmark is nu_RAR's (calibration case 7's call). No gate word changes: every draw's G2
    is read from a call with its own kernel's benchmark, and the total-mass grade does not use the benchmark at all.
  - The run was stopped and repeated from the start; the kernel-only rows now read the calibration record
    `ara7_calibration.json` (PASS, no twin, matching sha256 of `ara7_engine.py`) instead of re-running it per process.
