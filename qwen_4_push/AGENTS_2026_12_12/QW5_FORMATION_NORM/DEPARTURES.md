# QW5_FORMATION_NORM — DEPARTURES

Deviations, instrument corrections and interpretations, each with what changed
and what did not. No measured value was changed by any entry; no gate word is
touched. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## D1 — C6's residual gate was frozen in absolute units; the solver's tolerance is relative

The frozen criterion D4/C6 says "admissible iff solver ok, residual <= 1e-9 and
max|p| <= 0.995". The QW4 `SplitSolver` converges to `tol = 1e-9 * scale` with
`scale = max(1, eta^2 * max|Q|)` (FROZEN_CRITERIA of QW4 and `formation_core.py`).
For the two smallest declared amplitudes (s = 0.0541 both footings, s = 0.5 alt)
the absolute residual is 1.45e-9 .. 1.24e-7 while the scaled residual is at or
below the solver's own tolerance; the solutions are admissible on every physical
margin (max|p| <= 1.6e-4 against the 0.995 subcap; carrier strictly increasing,
min dC > 0; C_outer 5.30 / 48.98).

Measured, both readings printed in `norm_derive.out`:
- frozen absolute gate, declared set: canonical 3/4 (only s = 0.0541 misses),
  alt 2/4 (s = 0.0541 and s = 0.5 miss). **The frozen C6 fails on alt.**
- solver-tolerance reading, declared set: 4/4 on both footings.
- supplementary amplitude ladder 1/4/8/16: 4/4 at the frozen absolute gate on
  both footings (residuals 6.5e-14 .. 1.2e-12, max|p| up to 5.1e-3).

What this means: the frozen absolute number is a unit mis-specification, not a
physics failure. The non-selection conclusion (the amount is not selected by the
stationary split) rests on the solver-tolerance reading and on the ladder, and
is unaffected. The frozen gate is reported FAIL as written; the word FREE's leg
(ii) is issued on the corrected instrument, and this departure is visible in the
REPORT. If the frozen absolute gate is enforced literally, the alternative word
for Q-A is OPEN (exact step: re-freeze the split residual in solver-relative
units); the lane does not take that reading, and says so.

## D2 — A2 is the fitted value's definitional source, not a candidate derivation

The frozen alphabet listed A2 = omega_d/omega_b among the Q-A candidates. It
evaluates to 5.406976744 canonical / 5.411817368 alt, which matches 5.41 by the
1e-3 tolerance. But A2 is exactly the record's CMB fit that defines the fitted
share (R541E: omega_d = 0.1209, omega_b = 0.02236 / 0.02234); counting it as a
"candidate that matches" would make the FREE test self-referential. The frozen
FREE leg (iii) is therefore applied to the formation-internal candidates
A3-A5 (the device's delivered fraction and amplitude, the declared evolution
amplitudes, and the maximum fraction if the whole cosmic share were delivered).
A2 is reported in the table as the record input it is. No number changes.

## D3 — benchmark constants: the record uses Mpc = 3.0857e22 m (rgk1 convention)

The frozen hypothesis set printed the IAU exact Mpc. The record's QW4 benchmark
uses `MPC = 3.0857e22` (QW4_FORMATION, "rgk1 convention (unheld.py)"). C1 uses
that convention; with it the benchmark reproduces at relative deviations
<= 6.1e-7 on both footings (r_M 1.5e-8 / 4.6e-8; eta 6.7e-8 / 1.1e-7; b 6.1e-7 /
4.1e-7; R 5.5e-8 / 1.1e-7). With the IAU constant the printed eta/b/R deviate by
about 7e-6, which is the record's rounding, not a physics difference. The
hypothesis string in the results JSON is corrected to the record convention; no
measured value or word changes.

## D4 — the held family is algebraic, not an admissible carrier density

D3 of the criteria calls `p = T/(T+x^2)`, `C = T^2/(T+x^2) - 1` the exact
one-parameter family and says it certifies that the stationarity algebra does not
select the amount. That is what it does — the identities are exact and C is
strictly increasing in T — but the profile has dC/dx < 0 (negative carrier
density) and C can be negative at large x: at the alt benchmark radius
C(120, 123.272717) = -0.05982 and at T = 6.41 it is -0.99673. It is the record's
"endpoint test" family (THEORY.md's held limit), not a physical split. The
admissible non-selection witness is the C6 split family (C > 0, dC/dx > 0,
|p| < 1). The REPORT states both and does not use the held family as an
admissibility claim.

## D5 — the device numbers are read-only record results; A* is a fitted tuning

The delivered charge per unit comoving volume in the record's S-cos device is
not recomputed here: D_3 = 0.08570 / 0.07770 and C_law/M_b = 8.9683 / 9.8998 are
read from QW4_G0B_FLUX; A* = 11.3 is read from CSD1 and is a tuning chosen to
make the law-off turnaround 59.5 M_b (AMENDMENT_A2's ladder), not a derivation.
The derived delivered fraction 0.14207 / 0.14218 of the cosmic share is the
arithmetic D_3 * C_law/M_b / 5.41, printed as an A3 consequence. No fitting is
performed in this lane.

## D6 — Q-B's word is issued on declared candidates, not on a derivation of L*

"DERIVED-DIFFERENT (numbers)" for L* records that the declared formation-internal
length formulas B2 (c_s2_crit * r_M) and B3 (dV^2 * r_M) give definite values
0.005943 / 0.005031 pc and 0.59812 / 0.49488 pc, none matching 25 pc and all
below the record's G6 floor. The identifications sigma_c = c_s (B2) and
sigma_c = v_close (B3) are declared hypotheses, not established facts; B1
(1/mu = 5.05 kpc) is the record's conditional benchmark input; B4 (r_M) is the
action's velocity unit. L* itself remains an independent coupling of the action
(LSM1's NO MECHANISM / SCALE NOT FORCED, read-only) and stays FITTED. No
derivation of L* is claimed.

## D7 — the A5 NO-GO is a beside-word, not the lane word

A5 shows 5.41 / (C_law/M_b) = 0.603236 / 0.546476 < 1, i.e. even perfect delivery
of the whole cosmic share 5.41 cannot reach the rule-6 target at R_3 (shortfall
1.6577x / 1.8299x). That is a NO-GO for reading 5.41 as the halo's normalisation
at R_3; it is not a no-go for the device seeded at 59.5 M_b, whose charge pool is
larger. It is reported beside the word, never used to upgrade it (as frozen).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
