# PMX1 amendments

FROZEN_CRITERIA.md is unchanged (sha256 in FROZEN_SHA256.txt). Amendments in time order.

## A1 (2026-11-23, written while coding pmx1_shells.py, BEFORE any physics number)

1. H arms (Hcoh, Hinc, KAS, MT1-MT3): the frozen text says "Qc counted as held". That is inadmissible: a held point
   charge at the centre gives s = Qc/r^2 > 1 for r < sqrt(Qc), outside the solvability domain (E_W undefined). The H
   arms therefore use no central charge (Qc = 0) and shell edges uniform in sqrt(Q) on [0, 1.25 X_s]. The total charge
   is unchanged up to the 0.05 that STP1 kept at the centre. Switch arms (dust, CA, CP) keep STP1's unheld Qc = 0.05.
2. Step rule: for held shells (not MT1, MT3) the length scale is min(sqrt(r^2 + eps^2), r (1 - s_a)), s_a = held
   charge at and below / r^2, because the push s/(1 - s) varies on the scale r (1 - s)/2. Everything else in the step
   rule is as frozen.
3. MT1's omega0 is the median A7 omega over shells with r_eq < x_k of k = 2 (one run serves both k readouts).
4. A timing probe (PMX1_STEPCAP lowered, so no readout is produced) is run on one dust cell and one H cell, to size the
   runs against the 1.5 h wall rule. Only steps per second are read from it.

## A2 (2026-11-23, POST HOC: written after the dust arm's KA-D numbers, before any CA, CP or H number was read)

- Process note: the first launch of pmx1_shells.py (4 workers) was stopped after about 5 minutes to free one process
  slot for the light scripts; its spawned workers were orphaned and were killed by hand a few minutes later. One of them
  may have finished dust_canonical_10.45 first; the relaunch's identical deterministic run overwrote it 12 s later. The relaunch uses 3 workers (`run_shells_cmd.txt`). No number came from the stopped launch.
- KA-D as frozen FAILS: R1/x_ta = 1.48-1.83 against the 0.5 line, while the total energy is conserved to 5e-4 to
  2.2e-3 (the softened centre fixed STP1's 1-3 % drift but not the far first-passage stream). So, as frozen, CA and CP
  are NOT EVALUABLE on both footings and the lane word is NOT EVALUABLE; their numbers are reported ungraded.
- To verify the fail, a POST HOC diagnostic copy `pmx1_dust_diag.py` (physics identical) re-runs ONE dust cell
  (canonical, log M_b 10.45) and saves, per shell, its label Q, its centre passages, its first-passage time and its
  specific energy in the instantaneous potential before and after each passage. It decides whether the far stream is
  shells that gained energy at their passage (energy exchange between shells, a property of the 1D radial-shell model)
  or an integration error.
- Wall budget: the CP arm is last in the queue; it runs only while the 1.5 h wall rule allows. Any CP cell not finished
  by then is reported as not run (it would be NOT EVALUABLE under KA-D in any case).

## A3 (2026-11-23, POST HOC, after the A2 diagnostic)

- The A2 diagnostic (canonical, log M_b 10.45, ETA 0.01; outputs renamed *_eta0.01) finds the far first-passage stream
  made of shells with Q 7.6-24.7 that passed the centre once at t/t0 = 0.11-0.59 and are now unbound in the
  instantaneous potential (median specific energy +1.06). Their median specific-energy change across the passage is
  +0.18, against +0.003 for all shells. The total energy is conserved to 5e-4, but that does not exclude per-shell
  errors of this size (13 shells x dq ~ 0.08 x 0.2 is within 5e-4 of the total energy scale).
- Convergence check: the same diagnostic with PMX1_ETA = 0.005 (half every step). If R1/x_ta and the passage gain do
  not move toward Bertschinger's 0.364, the far stream is energy exchange between shells at the centre, not step error.
  Either way KA-D stays FAILED as frozen; this only says why.
- Result of the check (`run_dust_diag_eta0.005.txt`): with every step halved, R1/x_ta = 1.66 (1.48 at ETA 0.01); the
  far stream is again shells Q 11-26 that passed once at t/t0 0.19-0.65 and are unbound now (median +0.91). Their gain
  across the passage itself falls from +0.18 to +0.06, so most of the gain comes during the outward trip in the
  changing potential. The far stream does not converge away: it is energy exchange between shells in this 1D set-up
  (start from a compact ball, radial orbits only), not step error. KA-D stays FAILED.

## A4 (2026-11-23, POST HOC, after the dust numbers; before any CA or H number was read)

- The first CA runs were stopped after ~10-12 CPU minutes each, with no output: under A1's held length scale
  r (1 - s_a), a held shell at the clip (s_a = 0.999999) sets dt = 1e-7 for every shell, so the runs would only reach
  the 2e7 step cap (NOT EVALUABLE by construction). Fix: the held length scale is r (1 - min(s_a, 0.99)) (floor
  0.01 r). Clipped shells are still counted in the clip fraction and the > 1 % NOT EVALUABLE rule is unchanged.
- To fit the 1.5 h wall rule the CP arm is dropped (it was NOT EVALUABLE under KA-D in any case), and the queue is
  CA k = 2, the H arms with KA-S and MUTATE, then CA k = 3, on 4 worker processes (`run_shells_cmd2.txt`).

## A5 (2026-11-23, POST HOC process note, before any CA or H number was read)

- The A4 relaunch's four CA k = 2 runs had not finished after 12 minutes each (dust cells took 4-7.5 minutes). A held
  shell that falls through the centre (clipped push, which vanishes as r -> 0) sets the held length scale 0.01 r -> 0, so
  the global step collapses near every such passage. To keep the 1.5 h wall rule, the CA runs were stopped (no output)
  and the H arms, KA-S and MUTATE (36 runs) are run first (`run_shells_cmd3.txt`, 4 workers). CA is run afterwards
  only if the wall budget allows; otherwise Q3 is answered only by STP1's ungraded numbers and by the H arms'
  f_osc-to-layout relation. CA and CP are NOT EVALUABLE under KA-D in any case.

## A6 (2026-11-23, POST HOC process note)

- The four Hinc A = 1.0 runs had not finished after 10-20 minutes each when the 1.5 h wall rule ran out (03:59 UTC);
  they were stopped with no output. An incoherent displacement of e^(+-1) moves inner shells past the s -> 1 edge, and
  a clipped held shell that falls through the centre stalls the global step (as in A5). Hinc 1.0 is reported as
  NOT EVALUABLE (not completed). The other 32 runs of the third launch finished (`run_shells3.txt`).
