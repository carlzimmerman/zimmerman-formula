# MSC1 RESULT: the moving Sun's inner core at P9. Frozen words: NOT DECIDED (KNOWN ANSWER FAILED) everywhere. The core's l >= 2 part stays 1e2 to 1e7 times under every line; the deciding term is an l = 1 sloshing of the core about the Sun that this solver excites itself

2026-12-04 / 05. Criteria `FROZEN_CRITERIA.md` (03bb40e66a), committed alone first. Known answers committed before
any P9 wind run (2d68548916). Departures D1-D3 and notes N1-N2 (`DEPARTURES.md`). Solver `msc1_hydro.py` (a copy of
MS3's `hydro_ms3.py`; the original untouched), grader `msc1_grade.py` -> `msc1_grade.out` / `.json`, twin
`msc1_grade_T2.*`, information reading `msc1_info.py` -> `msc1_info.out`, `msc1_info_T2.out`. Information only: this
lane changes no gate word and adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 =
9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field component, never a
particle.

## Words (frozen)

| footing | reading | core mass (kg) | monopole absorbed | monopole counted |
|---|---|---|---|---|
| canonical | S (shocks) | 1e20, 1e21, 1e22, 7.958e21 | **NOT DECIDED (KNOWN ANSWER FAILED)** | **NOT DECIDED (KNOWN ANSWER FAILED)** |
| canonical | N (no shock) | 1e20, 1e21, 1e22, 7.958e21 | **NOT DECIDED (KNOWN ANSWER FAILED)** | **NOT DECIDED (KNOWN ANSWER FAILED)** |
| alt | S | 1e20, 1e21, 1e22, 9.150e21 | **NOT DECIDED (KNOWN ANSWER FAILED)** | **NOT DECIDED (KNOWN ANSWER FAILED)** |
| alt | N | 1e20, 1e21, 1e22, 9.150e21 | **NOT DECIDED (KNOWN ANSWER FAILED)** | **NOT DECIDED (KNOWN ANSWER FAILED)** |

The failed check is the power control P1 (frozen section 7): with the wind's charge raised 1e12-fold the absorbed
Mars ratio rose 6.6e3-fold, against the frozen 1e4. It fell short because the base run was already large (1.5e3 times
Mars's line), not because the grader cannot see a lopsided core: in the same P1 run the l >= 2 part at Mars rose from
4.5e-5 to 158 times the line (3.5e6-fold) and alpha2 from 4.0e-4 to 1.3e3 times its line. KA1, KA2 and KA3 pass.

## What the ladder shows (information; the frozen ladder rule applied as if P1 had passed, `msc1_info.out`)

Largest ratio to the line on the fine grid, over all 16 footing / reading / mass cells (bracket U = max over the
ladder + the fine-medium change + the time spread):

| quantity | fine, smallest to largest over the cells | largest U | ladder rule |
|---|---|---|---|
| alpha2-equivalent at 1 AU (line 2.4e-7) | 4.2e-8 (1e20 kg) to 9.4e-5 (alt N, 9.15e21) | 3.9e-3 | under 1e-2 on every rung: UNDER in every cell |
| l >= 2 part at Mars (line 1.4e-15) | 4.7e-9 to 1.1e-5 | 4.5e-4 | UNDER in every cell |
| Mars, monopole absorbed | 36 to 9.1e2 | 1.8e4 | NOT DECIDED (CONVERGENCE) in every cell |
| Mars, monopole counted | 1.3e2 to 9.3e3 | 2.7e4 | OVER THE LINE for the canonical supply mass (S and N: fine 7.9e3 / 7.6e3, L 6.1e3 / 6.6e3); otherwise NOT DECIDED (CONVERGENCE) |

So, read as information:
- **The core does not go lopsided under the wind.** Its l >= 2 field at Mars is at most 1.1e-5 of Mars's line on the
  fine grid (at most 4.5e-4 with the ladder's bracket), and its alpha2-equivalent at most 9.4e-5 of the 2.4e-7 line
  (at most 3.9e-3 with the bracket), in both readings, on both footings, at every frozen mass, falling with
  resolution. MVS2's fully lopsided upper bound (43 / 49 times Mars's line, 384 / 442 times the alpha2 line) is not
  approached: the core is a Sun-centred hydrostatic atmosphere (edge 0.97 / 1.03 R_A = 0.033 / 0.035 AU at the supply
  masses, inside Mercury's orbit), as MVS2's middle bracket assumed.
- **What the absorbed ratio measures is the Sun's acceleration (the l = 1 term; "drag" in the grader), 100.00 % of the
  absorbed Mars value in every cell on every rung.** It oscillates in sign between snapshots (time spread as large as
  the mean), falls with resolution in most cells (canonical S 1e22: 6.1e3 / 1.3e3 / 74; alt S 1e20: 2.7e3 / 1.0e3 /
  36) and not in others (canonical S supply 1.5e3 / 7.5e2 / 6.2e2; alt S supply 2.5e3 / 3.0e3 / 9.1e2). Physically
  the ram force on the core, passed to the Sun, is about 4e-6 of Mars's line (MVS2 C6); the solver's l = 1 term is
  1e7 to 1e9 times that.
- **Why (D3 diagnostics, never graded).** The static core is linearly stable (l = 1 seeds of 1e-12 and 1e-8 stay at
  their size to t = 4 R_A / w). With the wind present the asymmetry appears within 40 steps at the core's edge cell
  (2e-4 relative at 0.93 R_A); it does not depend on the wind's momentum (wind charge x 1e-6 gives the same 4e-5 at
  t = 4); a fix that keeps a near-vacuum neighbour's velocity out of the HLL wave speeds removes the first-step kick
  (3.4e-6 -> 6.7e-8) but not the later growth to 1e-4. The edge cells' charge scales with the cell size; the fluxes
  that push them are set by the near-vacuum wind's velocity, and they ring the core's free l = 1 oscillation about the
  fixed Sun. That is a property of this scheme at a 1e13 density contrast, not of the medium. The frozen ladder does
  not converge it.
- **Counted monopole.** The core's own mass at Mars is 91 (1e20 kg) to 9.1e3 (1e22 kg) times Mars's line; at the
  supply masses 7.3e3 / 8.4e3 (MVS1's number). It sits inside 0.035 AU and is a constant addition to the Sun's fitted
  GM (growth 9e-19 / 1e-18 per year, MVS2). The OVER THE LINE for the canonical supply mass is this monopole.

## Ladder, supply-mass cells (five-snapshot means, ratio to the line; full table `msc1_grade.out`)

| cell | rung | Mars absorbed (= l = 1) | Mars counted | l >= 2 Mars | alpha2 | edge (R_A) |
|---|---|---|---|---|---|---|
| canonical S 7.958e21 | coarse / medium / fine | 1.46e3 / 7.46e2 / 6.18e2 | 8.76e3 / 8.05e3 / 7.92e3 | 4.5e-5 / 5.3e-6 / 4.3e-6 | 4.0e-4 / 4.5e-5 / 3.7e-5 | 0.949 / 0.961 / 0.967 |
| canonical N 7.958e21 | | 7.53e2 / 2.47e2 / 2.55e2 | 8.05e3 / 7.55e3 / 7.55e3 | 4.2e-5 / 4.0e-6 / 2.9e-6 | 3.7e-4 / 3.4e-5 / 2.3e-5 | same |
| alt S 9.150e21 | | 2.48e3 / 2.98e3 / 9.07e2 | 1.09e4 / 1.14e4 / 9.30e3 | 8.9e-5 / 8.6e-5 / 3.9e-6 | 7.8e-4 / 7.7e-4 / 3.2e-5 | 0.998 / 1.036 / 1.029 |
| alt N 9.150e21 | | 3.20e3 / 1.30e3 / 1.66e2 | 1.16e4 / 9.69e3 / 8.56e3 | 1.4e-4 / 6.9e-5 / 1.1e-5 | 1.2e-3 / 6.1e-4 / 9.4e-5 | same |

Saturn's ratios are the Mars ones divided by about 5 (the l = 1 term is uniform; Saturn's line is 5 times Mars's).
Saturn's Q_eff from the core is at most 1.7e-8 of Park's line (coarse). The charge sum is frozen to 1e-9 in every run.

## Known answers, twins, controls

| check | result |
|---|---|
| KA1 | PASS. Legacy-mode rerun equals AC24's committed coarse snapshot bit for bit (37 953 steps); MS3's grader path reproduces 168 rows_cache values exactly; this lane's field code (AC15 mode) reproduces 84 G1 / G2 / G3 values exactly |
| KA2 | PASS. Static core at 7.958e21 kg, r_c 0.0329 AU: l >= 1 / monopole at Mars <= 5.5e-19; charge conserved to 2e-15; median profile error 3.4e-4 / 1.3e-4 / 1.1e-4 against q = chi_inf GM (1/r - 1/r_c) |
| KA3 | PASS. Linear wake through the field code: Q_eff at Saturn 8.4955e-33 / 9.7689e-33 s^-2, -4.6e-5 from MVS2's closed form |
| P1 (power) | **FAIL** (rise 6.6e3 < 1e4; the l >= 2 and alpha2 parts rose 3.5e6-fold and 3.3e6-fold) |
| T1 (stiffness x 1e3) | bites: KA2 FAILS (profile error 1.00 on medium; D1: run on medium as well, where the frozen profile line applies) |
| T2 (absorb l = 1 for l = 0) | does not change a frozen word (all are NOT DECIDED (KNOWN ANSWER FAILED) already); in the information reading it changes the canonical supply cells (S and N) from NOT DECIDED (CONVERGENCE) to OVER THE LINE, and no alt cell |

## Compute

One process at a time, `caffeinate -i nice -n 17 python3 -I -B`, solver RSS <= 78 MB, grader <= 111 MB; memory free
93 % before each batch. Solver time (sum of every run's wall clock): fine 10 644 s, medium 1 677 s, coarse and KA 464 s,
diagnostics 60 s, plus the stopped and deleted reading-N trials of D2 (about 820 s); grading a few minutes. Total
about 3.9 CPU-hours (budget 12). The fine batch took 7.4 h of elapsed time for 2.96 h of run time (the host was
otherwise occupied or idle-throttled; monotonic run clocks are reported).

## What is assumed

- The hybrid reading (MVS2 M1): rule 6 supplies the ambient (the law's phantom, 0.0447 / 0.0514 Msun/pc^3), mu_K =
  1e9 per Mpc acts in the khronon's operator for the moving Sun. Under the record's primary reading (rule 6 overriding)
  motion changes nothing; under ACTION_ONLY G3 fails at rest (JDB1). Neither is touched here.
- The frame: the Sun moves at 229.8 km/s through a clock standing in the Milky Way's frame (KFR1 F-gal, d1).
- A uniform wind along a fixed axis (the Galactic orbit's turning is not modelled; a hydrostatic core forgets the
  direction in hours, MVS2 section 2); axisymmetry about the wind; the Sun a fixed point mass with a reflecting wall
  at R_sun; the core's own gravity dropped (<= 4.6e-9 of the Sun's mass); frozen masses (no 4.57 Gyr history); the
  Euler shock proxy; L* = 24 pc in chi_inf (3.5e-9 relative).
- Reading N as run (D2): speeds clipped at 3 w after each step, so the stagnation pressure reaches the core only
  through the trapped wind charge; reading S carries the ram pressure with real inflowing charge.

## Not covered

The Sun's own response (a free Sun would share the l = 1 motion; reduced mass about the core's); a scheme that holds a
1e13 density contrast without exciting the l = 1 mode (a well-balanced or Lagrangian-edge solver, or the l = 1 mode
damped and its forced amplitude read off); the wind's turning; Jupiter's and Saturn's own cores; the supply history.
The run that would decide the absorbed word: the same ladder with the l = 1 mode either removed by moving the Sun with
the core's back-reaction (the two-body centre of mass fixed) or measured as a forced response against an unforced
twin on the same grid, plus an ultra rung for the supply cells.

## The two readings, at equal strength

- **S (the khronon shocks; HL inflow).** The core's shape: Sun-centred, l >= 2 at most 1.1e-5 of Mars's line on fine.
  The deciding l = 1 term reads 6.2e2 / 9.1e2 at the supply masses on fine, not converged.
- **N (the khronon does not shock; zero inflow).** The same shape and the same l = 1 behaviour (2.5e2 / 1.7e2 at the
  supply masses on fine), from a boundary that carries no inflowing charge: the l = 1 term is not set by the wind's
  ram pressure in either reading.

This lane changes no gate word and adopts nothing. MVS2's proposed row texts (REVIEW.md section 6) are not chosen
here: the frozen outcome is the third, "until it is run", with the information above beside it.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
