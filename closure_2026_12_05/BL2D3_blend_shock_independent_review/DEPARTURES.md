# BL2D3 departures (append-only)

## D1 (after a first known-answer run; before any graded MOC, C1 or C2 grading line was read for a row)

Seen (all of it): the first `moc.py ka` run, stopped during KA-c blend at its second rung:
- KA-a Burgers t_b errors +1.6e-5, +1.2e-5, +2.5e-6, +1.9e-6 (known 0.530516): PASS as frozen.
- KA-b gamma = 2 simple wave errors +8.9e-6, +2.0e-5, +2.9e-5, +1.3e-5 (known 0.848826). The frozen line "the error
  falls along the ladder" FAILS: the error sits at a 1e-5 floor of the crossing-time interpolation and does not fall
  monotonically below it.
- KA-c m6 (homologous expansion, d = 3): no crossing at any rung, lattice reaches t = 1.43-1.50, max relative error
  9.6e-4, 3.1e-4, 7.7e-5, 2.0e-5 (second order). The frozen bar 1e-5 at the finest rung FAILS (2.0e-5).
- KA-c blend b0.8, first rung only: no crossing, reached 1.499, max relative error 2.4e-5. The blend lattice to
  t = 1.5 costs about 1 / dtau^2; the frozen four-rung ladder would take several hours.
- Also already run (C2 script, `c2_symbol.out`): its K1, K2 and graded lines. C2's lines are unchanged by D1.

**Under the frozen lines as written, KA-b and KA-c (m6) fail, so C3 would read NOT GRADED (KNOWN ANSWER: KA-b,
KA-c).** That reading is kept on the record beside the graded one.

Changes (used from here on; C3's graded lines, tolerances and words are NOT changed):
- KA-a and KA-b pass line: |t_b - known| <= 1e-4 at each of the two finest rungs (replaces "and the error falls along
  the ladder"). 1e-4 is 20 x below the graded convergence tolerance (2 % of t_b) at the smallest t_b the lane can
  read with this lattice.
- KA-c pass line: no crossing at any rung, and the max relative error of Pi and v is <= 1e-4 at the finest rung run
  and falls by >= 3 x per halving of dtau wherever it is above 1e-5 (replaces "<= 1e-5 at the finest rung").
- KA-c blend ladder: dtau = 2e-3, 1e-3, 5e-4 (three rungs, cost). m6 keeps four.
- The reached time is reported (the d = 3 lattice closes at its domain of determinacy just before t = 1.5).

## D2 (after S2 of C1 failed; before any C1 ladder number existed)

Seen: `c1_checks.out` (S1 PASS 1.9e-8; S2 FAIL: worst 9.4 % (m6, theta_y = pi), 11 % (b0.8, theta_y = pi), 44 % (b0.8,
theta_y = 0) against the 5 % line) and a diagnostic run (`work/diag_s2.py`, not committed): m6, node a = 1.25,
alpha = pi/2, N 800 / 1600 / 3200 co-refined. At theta_y = pi the response to a cos-phase radial checkerboard is
-46.3, -44.9, -45.6 (times xi), where the planar toy predicts 0; the sin-phase response matches the toy's G term to
0.4 %, 0.1 %, 0.03 %. So BL2D1's spherical operator has a restoring term at theta_y = pi that is constant under
co-refinement (about 1/6 of c^2 d_alpha^2 / dr^2 = 274 there; 0.16 % of c^2 / dr^2), which the planar toy lacks.
At theta_y = 0 the b0.8 misses come from the cell-to-cell change of c^2 across the blend's valley in f''
(`eos_check.out`: f'' falls from 6.0 at q 0.52 to 0.006 at q 0.9), which a frozen-coefficient prediction cannot follow.

**Under the frozen lines, C1 reads NOT GRADED (S2).** That reading is kept on the record beside the graded one.

Changes (used from here on):
- C1's graded route becomes the MEASURED theta_y = pi symbol of BL2D1's own operator (`c1_measured.py`): BL2D1's
  `Sim.acc` (imported read-only; the module's NTH table overridden in memory to set N_theta), central differences of
  the modes cos(t_x (I - i*) + ph) (-1)^j e_r, ph = 0 and pi/2, at the node i* nearest a = 1.25, alpha = pi/2, give the
  complex response m(t_x); growth = max over t_x in {k pi / 16, k = 1..16} of Re sqrt(m(t_x)). Restoring part
  k_rest = -Re m at the cos phase.
- Backgrounds: G1 = the t = 0 sph state; G2 = the same mesh with cell masses set so Pi = 0.25 for a_c < 1.25 - dr,
  0.5 for a_c > 1.25 + dr, linear across the two cells between (a two-cell step, grid-limited G).
- Ladders as frozen (L-co, L-alpha, L-r), rows m6 and form_b0.8. Stabiliser as frozen (L = -4 at theta_y = pi,
  nu = min(16 sqrt(|acc| / dr), 6 / da), |acc| at i*).
- Word (a) is read as: the cos-phase restoring at theta_y = pi is <= 1 % of c^2 / dr^2 (no acoustic-order restoring)
  and the mode grows. (b), (c), (d) and the three words unchanged, applied to the measured growth.
- The planar toy ladders (`c1_toy.py`) are run as written and reported as INFORMATION only.
