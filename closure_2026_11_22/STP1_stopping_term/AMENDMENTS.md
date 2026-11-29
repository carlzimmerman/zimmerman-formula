# STP1 amendments

FROZEN_CRITERIA.md is unchanged (sha256 in FROZEN_SHA256.txt). Amendments in time order.

## A1 (2026-11-22, after stp1_derive and stp1_numbers outputs, BEFORE any T6 run output)

KA-S set-up fix. The first KA-S attempt put the held law grid from Q = 0.05; its innermost equilibria fall inside the
reflection radius RC = 0.05 and the bisection bracket fails there (diagnostic in the scratchpad, not graded). KA-S now
starts its grid at Q = 1 (all equilibria at r > RC). The KA line (max |r/r0 - 1| <= 1e-3 over 20 dynamical times) is
unchanged. No T6 run had produced a number. Also stated here, before any run: the integrator step rule is
dt = 0.02 min(r/|v|, sqrt(r/|a|)) (not fixed by the criteria), and the MUTATE M2 run uses Gamma = -1e6 Gamma(beta_max)
(the M2 bite is T3, which the criteria fix; the run is reported only).

## A2 (2026-11-22, after a KA-S diagnostic, BEFORE any T6 graded number)

The KA-S run hung: its step rule used the NET acceleration, which is zero at the equilibrium, so the first step was the
0.5 cap; the innermost shell (inside the Plummer core) was kicked, fell through the centre without the reflection and
the step went to 1e-27. Fix: KA-S's step uses the gravity scale sqrt(r/g) with g the full gravitational pull, and
reflects at RC as the main runs do. The main-run step rule likewise replaces sqrt(r/|a_net|) by sqrt(r^3/(M_b(<r) + Q_c))
(baryons plus central charge), so a held shell near balance cannot set a step longer than its own free-fall scale.
KA-S's line is unchanged. The first full launch (all arms) was stopped inside KA-S; no T6 arm had produced a number.

## A3 (2026-11-22, POST HOC: written after the frozen dust and control arms had printed)

As frozen, T6 has NO VERDICT: KA-C fails (the apocentre-time interpolation returns nan or nonsense, R2/R1 from 0.18 to
7.3) and KA-E fails in one CONTROL cell by a hair (drift 0.01003 against 0.01; the other 15 are 0.0017-0.0068). The frozen
outputs stay as they are (stp1_shells_<arm>.*). To verify the fail as hard as a win, a POST HOC copy
stp1_shells_A3.py re-runs every arm with two changes and nothing else:
1. KA-C readout: R_j = the largest radius among shells with exactly j centre passages at t0 (the outer edge of the j-th
   stream, which is the j-th caustic in self-similar infall). The KA-C lines (0.682 +- 0.05, 0.535 +- 0.05) are unchanged.
2. Step factor ETA 0.02 -> 0.01 (halves every step; a convergence check on KA-E and on every T6 readout).
All thresholds, cells, arms and words are unchanged. Words from A3 are reported as POST HOC next to the frozen ones.

## A4 (2026-11-22, POST HOC, after the A3 outputs)

- A3 did not rescue KA-C: R2/R1 0.63-1.40 and R3/R1 0.50-1.14, and R1 (250-790) lies beyond the turnaround radius
  (130-255). The pre-switch dust stage gains energy through the centre (shells pass r < RC many times with their own
  1/r^2 self-gravity). KA-E passes in A3's CONTROL (max 4.2e-3). A diagnostic copy stp1_shells_A4.py (energy-keeping
  reflection, full-gravity step) was tried on ONE dust cell (canonical, log M_b 10.9): R1 = 242 > x_ta = 130.6, drift
  0.53. It does not fix the dust stage and was not run on any arm; it is kept only as a record. So T6 stays NO VERDICT
  (KA-C) as frozen and under A3. TERM / CONTROL / PC words are reported as ungraded.
- The TERM arm's recorded loss (0.02-0.83 of the held kinetic energy) is dominated by the solvability-edge clip, where the
  held sector's scalar source w - wstar ~ -s^2/(1 - s) is cut at s = 0.999999: the recorded mean Sdot^2 is 6e8-2e9,
  against ~1e-2 from the smooth profile. stp1_sink_estimate.py gives the smooth-profile sink fraction at beta_max over
  t0: 2e-15 to 4e-13. Even with the clip-inflated loss, TERM does not stop.
- M1 (Gamma x 1e6) and M2 (Gamma -> -1e6 Gamma) runs are numerically unstable (explicit stiff damping at the clip
  zone; energy drift 0.07-26), so their f_osc cannot be read. M1 therefore bites only on T2' (its T6 half is unreadable):
  M1 DOES NOT BITE as frozen. M2 bites on T3 (sympy ghost), as frozen.
