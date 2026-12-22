# HSX3 DEPARTURES from CANDIDATES.md

Each departure was made after seeing numbers, unless marked otherwise. None of them moves a word in the direction of a pass.

- **D1 (cap on the soft cores).** In the first keyed C-a statics runs, every system centre (A = 0) turned the field
  soft, and the cold density diverged there. A cap, ncap = 3 A_s / (4 pi G r), was added. The runs still did not
  converge.
- **D2 (redesign of C-a's test).** The first keyed runs (archived in cache_g13a/first_runs_D2/) gave ghost ratios up to
  1e12 and polarisation up to 5e7 times g_N, with Z stuck at +3.25. They were stopped. The decisive C-a test became an
  analytic bound: H1 everywhere plus R13 at A = 0, graded with the SPARC grader. The G13a scan was demoted to
  information only, with constant stiffness, no key and no polarisation ("cai" mode).
- **D3 (scan extended).** The constant-stiffness scan v_s 500 to 4000 km/s found no static equilibrium. It was extended
  to 5657, 8000 and 11314 km/s after those results were seen. 5657 passes G13a on alt only, and it is FITTED and
  information only.
- **D4 (MUTATE premise).** CANDIDATES planned the MUTATE as quartic onset to quadratic onset. The key moved to the R13
  bound (D2), so MUTATE now drops R13 (s_f = infinity). C-a's word changes and the exit is 1. The onset switch is still
  covered: C-a2 is graded directly.
- **D5 (C-a variants).** Three variants were added after the primary number was seen: the boundary at 0.5 and 0.25 r_ta,
  and a cap at 5.41 M_b. They test whether the primary 0.340 / 0.361 rests on the boundary choice. All fail G10a.
- **D6 (C-b2 grading).** CANDIDATES named only the hysteresis. The grader adds the wall-held density inside galaxies
  (rho_w = rho_S x 1 ... 1/100) plus the kept fraction from Press-Schechter on our own BBKS spectrum, at 3 smallest
  halo masses. The word is NOT EVALUABLE, because the deciding premise (the smallest soft halo) was not computed.
- **D7 (G13a sample).** As in DCS1, G13a is ZN4's G-OUT-M3 sample, not X-COP. X-COP's 1.26 / 0.99 is information only,
  as CANDIDATES said.
- **D8 (not committed).** cache_g13a/PROF_0.034.json (23 MB) and tmp_g13a/ are not committed. hsx3_g13a.py rebuilds
  them.
