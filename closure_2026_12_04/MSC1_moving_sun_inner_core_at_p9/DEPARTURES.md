# MSC1 departures (append-only)

Criteria: FROZEN_CRITERIA.md (03bb40e66a).

- **N1 (note, not a departure; before any number).** The first core-mode launch (KA2 static, coarse) stopped at start-up
  with a Python error (a duplicated keyword `qw` in the run's info record). Renamed to `qw_used`; no step had run and
  no number existed. No frozen line touched.
- **N2 (note).** KA3 prints a numpy overflow warning: the finite-volume radial weight r^(l+3) overflows for l near 24
  on shells out at u x 230 Myr (3e11 R_A). Those shells are exterior to Saturn and their interior weight is never
  summed; the graded l = 2 value is unaffected (KA3 rel -4.6e-5).
- **D1 (twin T1 rung; after the first T1 grade was seen).** FROZEN_CRITERIA section 8 runs T1 "on coarse", but KA2's
  profile line (c) applies "on medium and fine" (section 7), so on coarse alone KA2 cannot fail through (c) and the
  first grade read KA2_T1 PASS although the planted core had collapsed (median |q / q_hs - 1| = 1.00 on coarse, against
  3.4e-4 for the base). T1 was therefore also run on medium (the KA2 configuration, where line (c) applies); there
  KA2_T1 FAILS (median 1.00). The base KA2 and every line are unchanged. `msc1_grade.py` ka2(T1) now reads coarse and
  medium.
- **D2 (reading N numerics; after one N progress line, before any graded number).** As frozen, reading N applies the
  wind's stagnation pressure (about 1e-13 of the core's) at the 4 R_A wall with no charge flux. The wall pushes on
  near-vacuum charge (the trapped wind, 1e-14 code, and the floor 1e-24), which the pressure drives to unbounded
  speed: the first coarse N run (1e20 kg) fell to dt 2.9e-7 (338 000 steps by t 0.37), against 1e-3 in reading S. It
  was stopped and its output deleted unseen. Fix, reading N only: after each step every cell's speed components are
  clipped at |u|, |v| <= 3 (code units of w); 3 exceeds every physical speed in the domain (ballistic speed 2.87 at
  R_sun; the core's sound speed <= 1.8). A first try that clipped only cells below 1e-3 of the wind density still
  left near-vacuum cells just above the threshold at high speed (dt 1.2e-5; also deleted, not graded). Consequence,
  stated plainly: in reading N the pressure is not transmitted beyond what the trapped wind charge can carry, so
  reading N bounds the core's deformation by the wind from below; reading S (where the ram pressure arrives with real
  inflowing charge) is the pressure test. The fraction of charge in clipped cells is reported per run. Reading S,
  static, KA1-KA3 and every frozen line are unchanged.
- **D3 (diagnostics added after the coarse rung was graded; no frozen line changed).** The coarse rung showed the
  absorbed ratios dominated by the Sun's acceleration (the l = 1 term, "drag") at 1e2-1e4 of Mars's line, oscillating
  in sign between snapshots, while l >= 2 stayed <= 1.4e-4 of the line and alpha2 <= 1.3e-3. The power control P1
  read FAIL (rise 6.6e3 < 1e4) because the base was already that large. To find the cause, short diagnostic runs
  (tag suffix `_diag`, t_end 0.05-4, coarse; never graded) were made with options added to the solver, all off in
  every graded run: `--seed` (an l = 1 density seed on the static core), `--vacfix` / `--vacr` (wave speeds in HLL not
  set by a near-vacuum neighbour's velocity). Findings (`msc1_diag.py`, run from the lane folder on work/parts): the static core is linearly stable (seeds 1e-12
  and 1e-8 stay at their size to t 4); the asymmetry appears within 40 steps at the core's edge cell (2e-4 relative,
  r 0.93 R_A), where the hydrostatic charge meets the wind; it does not depend on the wind's momentum (wind charge x
  1e-6 gives the same 4e-5 at t 4); the vacuum wave-speed fix removes the first-step kick (3.4e-6 -> 6.7e-8) but not
  the growth to 1e-4 by t 4. Reading: a numerical coupling at the edge, where the edge cells' charge, which scales
  with the cell size, is pushed by fluxes set by the near-vacuum wind's velocity, excites the core's free l = 1
  oscillation about the Sun. The frozen ladder is run unchanged; the diagnosis is reported beside.
