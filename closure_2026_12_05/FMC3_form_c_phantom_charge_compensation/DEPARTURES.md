# FMC3 departures (append-only; each entry committed alone before it is used)

POST HOC, information only. Form C adopts nothing. Criteria: FROZEN_CRITERIA.md (commit d89d483b76).

## D1 (MATERIAL; before any graded number): the far-field amplitude measure of the isolated selection, plus four implementation notes

**What happened.** Debugging KA2 (the Newtonian Green's function, M_b 1e10, canonical, mu_K 0.1, a0 x 1e-8) with the
frozen measure E(C) = max |Phi| over r in [30, 60] / mu_K gave C* off the exact offset by 7.6e-5 of G M_b / r_M, and
g_r off the exact cos(mu_K r) / r solution by 0.6 % at 3 Mpc and by a factor 2.6 at 30 Mpc. The line is 1e-4. As
frozen, KA2 FAILS, so the frozen word is **NO VERDICT** on every footing and mu_K; it is printed so.

**Why.** max |Phi| over a window is not phase-independent. The free part B sin(kr)/r shifts the phase of the
oscillation, which moves the first extremum inside the window and changes its 1/r weight at first order in B. The
minimum of E is therefore displaced from the Green's function (B = 0). The design of the measure is at fault, not the
solver: the same run's g_r at 100-300 kpc agrees with the exact form to 7e-6.

**The replacement (used for every word below; nothing else in the selection changes).** The static equations are a
Hamiltonian system in r: Phi' = dH/dF, F' = -dH/dPhi, with
    H(Phi, F; r) = V(F, r) + mu_K^2 r^2 Phi^2 / 2,   V = r^2 I(|F| / r^2),   I(y) = Int_0^y g(y') dy',
g(y) the law's inversion. For the Helmholtz case at k r >> 1, H = k^2 (A^2 + B^2) / 2 exactly, phase-independent and
smallest at B = 0. In the deep regime H drifts slowly (the adiabatic invariant is the conserved quantity) but is
phase-averaged. The new measure is E(C) = mean of H over 4000 log-uniform samples of r in [30, 60] / mu_K. For the
Yukawa twin (s_K = -1) the same positive form is used; there the growing branch dominates any measure.
I(y) in closed form: with x = g / a0, I = a0^2 [t^2/2 - t - ln t - 1/t + 3/2]_{t = 1 + x} (exact), and the series
I = a0^2 Sum_{n >= 0} (-1)^n (n + 2) x^(n+3) / (n + 3) for x < 0.05 (cancellation).

**Implementation notes (no criterion changes; disclosed):**
1. **Integrator.** DOP853 through scipy's Fortran `ode` wrapper (rtol as frozen, atol 1e-16 of the natural scales),
   with step-wise output and cubic Hermite interpolation between steps; zeros of g_r and Phi located by linear
   interpolation plus one Hermite secant step. solve_ivp gave the same endpoint to 1e-6 after 888 oscillations but was
   seven times slower.
2. **The offset parameter.** The scan runs over c, with Phi(r0) = Phi_law(r0) + c v_L^2 (Phi_law the law's potential
   relative to r_M, mu_K = 0). C = Phi(r_M) is read from the solution and printed; C = c v_L^2 to O(mu_K^2 r_M^2).
3. **The reference radius in KA2.** r_M and v_L^2 are the footing's own (true a0) even when a0 is scaled by 1e-8 for
   the Newtonian known answer, so r0 = 0.01 r_M stays a physical radius.
4. **The core.** F(r0) = G M_b (1 + s_K mu_K^2 r0^2 / 2), the K-term inside r0 for a point mass (Phi ~ -G M_b / r).
5. **GSMF.** The number density follows `compute_population.py` lines 29-37 exactly at h70 = 1, including its
   `add_log10_phi_for_SDSS_and_z0` = 0.0807 dex, which the criteria's list of parameters left out.
6. **Twin T2 reading.** A planted I0 is a uniform cosmic charge; its gravity belongs to the FRW background, as the
   baryons' mean does. So the cell's perturbation equation is unchanged, and the planted q0 = Q-bar - 1 enters the
   computed cell-averaged charge, mu_K^2 (q0 - Phi) / K. Putting q0 inside the perturbation equation would let zero flux
   absorb it and the twin could not bite.

## D2 (before any graded number): taper the window average of D1, and two numerical fixes

- **Found while checking KA2 under D1.** The Helmholtz Hamiltonian in (Phi, F) is
  (k^2 R^2 / 2)[1 + sin(2 theta) / (k r) + cos^2(theta) / (k r)^2], so it carries a phase-dependent term of order
  1 / (k r). A plain log-uniform mean over [30, 60] / mu_K leaves boundary terms of order 1 / (k r)^2. That biased the
  selected homogeneous part to B / A of about 4e-5, and KA2's largest g error to 1.1e-4 (mu_K 1.00 per Mpc, at 10 Mpc)
  against the 1e-4 line.
- **Change.** E(C) is the Hann-tapered mean of H over the same window: weight sin^2(pi (r - w1) / (w2 - w1)), 8000
  samples uniform in r. A smooth taper suppresses the oscillating terms' boundary contributions. Nothing else in the
  selection changes.
- **Numerical fixes (no criterion change).** (a) The DOP853 step is capped at 0.01 in ln r, so the cubic Hermite output
  between steps is accurate to about 1e-10. Before the cap, Phi(r_M) carried a 1e-4 interpolation error. (b) After the
  bounded minimiser, a three-point parabolic polish is applied to c* (exact for a quadratic E).
- **KA2's a0 scale.** The criteria's a0 x 1e-8 is not Newtonian enough: the law's first correction is
  sqrt(a0 g_N) / g_N = 1e-4 (r / r_M) at that scale, which reaches 4 % at 30 Mpc and exceeds KA2's own line. KA2 runs at
  a0 x 1e-20, where that correction is below 1e-8 at every reported radius. The 1e-8 run is printed beside it as
  information.

## D3 (before any graded number): twin T1 counts zeros of g inside 10 / mu_K

- **Found in the known-answer run.** The Yukawa (s_K = -1) Newtonian solution selected by the isolated rule shows one
  zero of g, at 129.6 Mpc = 13 / mu_K (M_b 1e10, canonical, mu_K 0.1). There the decaying solution has fallen by
  e^(-2 k r) ~ 5e-12 against the growing one, which is the level of double-precision cancellation in the selected
  offset (c* = -0.99961). It is the float floor, not a reversal of the Yukawa field.
- **Change.** T1's bite test counts zeros of g at r <= 10 / mu_K (where e^(-2 k r) = 2e-9, far above the floor) for
  both signs. The full count to 60 / mu_K is printed beside it. Nothing else in T1 changes.

## D4 (before the graded run): KA4's rtol line is not met; how the words are read

- **What the known-answer run showed.** At M_b 1e10, canonical, mu_K 0.1, changing rtol from 1e-9 to 1e-11 moves the
  selected offset c* from -6.22335 to -6.22305 and the reported g / g_law by up to 5.9e-4 (at 3-30 Mpc; 1e-6 or less
  at 0.1-0.3 Mpc). The frozen line is 1e-5, so KA4 FAILS as frozen. The window-doubling half of KA4 passes (1.8e-4
  against 1e-3).
- **Why.** The selection window sits hundreds of oscillations out (888 zeros of g to 60 / mu_K at this mass). The
  phase error accumulated over them, of order rtol times the number of steps, shifts the window's mean H and so c*,
  by about 5e-5 in units of v_L^2.
- **Reading.** The frozen word was already NO VERDICT (D1); KA4 adds a second reason, and the run prints both. The
  words under D1-D3 are read with this precision stated: every reported g / g_law carries an uncertainty of up to
  about 6e-4 from the selection's integration error. The word lines are 0.01 and 0.1, and any reversal is a change of
  sign, so a 6e-4 shift can move a word only if a reported ratio sits within 6e-4 of a line; RESULT.md checks and says
  so.
- **Also.** The known-answer-only run (`fmc3.py ka`) was stopped during KA4 because the main run repeats every known
  answer; its partial log is not kept. KA1-KA3 had passed there as they pass in the main run.

## D5 (independent Opus review of the code, during the main run; committed before the re-run of the two affected checks)

The review read the criteria, D1-D4, `fmc3_derive.py`, `fmc3_lib.py` and `fmc3.py`. It found the derivation correct
(the + sign of mu_K^2 Phi follows from the action as printed; T^Q_nn = (mu_K^2 / 2K)(Q^2 - 1)), and the solver,
Hamiltonian, I(y), selection, cells, profile quantities, ESD kernel and GSMF correct. Its findings:

1. **MATERIAL, twin T2 units.** Phi is in (km/s)^2 while q0 = Q-bar - 1 is dimensionless; the planted term must be
   mu_K^2 (q0 c^2 - Phi) / (4 pi G). The main run's T2 omits c^2, so its plant is 9e10 times too small, and its bite
   test does not subtract the unplanted mean. **Fix:** T2 is re-run in `fmc3_fix.py` with q0 c^2 and the test
   |m1 - m0| >= 0.5 mu_K^2 q0 c^2 / K. The main run's T2 line is superseded and kept as printed.
2. **MATERIAL, KA5's constants.** The RK4 route used G Msun = 6.6743e-11 x 1.98892e30, which differs from the main
   solver's G = 4.30091e-6 kpc (km/s)^2 / Msun by 2.6e-4, enough to move a deep-regime phase. **Fix:** KA5 is re-run
   in `fmc3_fix.py` with GM = G M kpc 1e6 from the main solver's constant (the integrator is otherwise unchanged and
   still written apart). The main run's KA5 lines are superseded and kept as printed.
3. **MATERIAL if it occurs:** the word loop does not apply the criteria's "OPEN if every cell is NOT PLACED" clause.
   RESULT.md applies it by hand from the cell table.
4. **MINOR.** The run header names D1-D2 only and `allka` includes KA4 (failing by D4), so the run ends with the
   NO VERDICT line; that is the frozen reading, and RESULT.md gives the D1-D4 reading beside it.
5. **MINOR.** The cell-average line (<= 1e-6 of the mean phantom density inside 100 kpc) is printed, not tested;
   RESULT.md tests it. KA5 checks isolated rows only. The gamma_L check runs on isolated grids only.
6. **MINOR, disclosed.** R_comp is searched at r > r_M only (to avoid the Newtonian core's cancellation floor).
   The selection band is the contiguous run of grid points with E <= 2 E* around the minimum.

## D6 (after the main run, POST HOC; committed before the re-computation it describes)

1. **The cells' negative-charge totals are not trustworthy as printed.** At a zero-flux edge the deep-regime field goes
   to zero as g ~ sqrt(R_cell - r) (dy/dg = 2 g / a0 -> 0), so dQ_clock/dr has an integrable inverse-square-root spike
   at R_cell. The trapezoid sum of its negative part on the log grid returns values like -6e7 M_b, while Q_clock itself
   only falls from about 7e2 M_b to 0 there (checked by hand at M_b 1e10, canonical, mu_K 0.1). The labels (AT THE CELL
   EDGE etc.) are unaffected in kind, but the totals and shares are recomputed in `fmc3_fix.py` from the increments of
   Q_clock(r) itself on a uniform grid in r (no derivative), and those are the numbers RESULT.md quotes.
2. **KA4 on alt.** The main run's KA4 on the alt footing gives 1.4e-3 between rtol 1e-9 and 1e-11 (canonical 5.9e-4),
   above the 6e-4 that D4 stated. The words' precision is therefore stated as 1.4e-3.
3. **Twin T3 does not bite as frozen.** Dropping the background subtraction moves the cell-averaged charge by exactly
   -M_b / V (-0.188 against a residue of -2.7e-6 Msun / kpc^3 at M_b 1e10), but the frozen line (1e-3 of the mean
   phantom density inside 100 kpc, 61 Msun / kpc^3) is far above that shift. The line was badly chosen; the twin's
   effect is printed, and T3 is reported as NOT BITING AS FROZEN.
4. `fmc3_fix.py` failed at its JSON write (a numpy bool) after printing T2, the cell-average line and KA5; the bool
   is cast and the script re-run.
