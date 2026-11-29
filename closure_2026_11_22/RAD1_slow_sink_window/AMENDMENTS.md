# RAD1 amendments

FROZEN_CRITERIA.md is unchanged (sha256 in FROZEN_SHA256.txt). Amendments in time order.

## A1 (2026-11-22, before any Part 0(b) or Part 1 number; only rad1_derive and the Lean files had run)

Wording slip in 0(b): "Rk >= 1.05 in 8/8 cells per footing" (and "<= 0.95 in 8/8"). Section 2 defines 8 cells in all,
4 per footing (log M_b 9.4, 10.45 x k 2, 3). The line is read as "in every cell of that footing (4/4)". Nothing else
changes.

## A2 (2026-11-22, after the first S-PL run printed KA-PL, BEFORE any radiated-energy or window number)

KA-PL failed as frozen: max |r/r0 - 1| = 3e2 to 8e2 in the unkicked runs. Cause (diagnosed in the scratchpad, as
STP1's own A1): with the central 0.01 charge in gravity only, the innermost shells see no held charge below them, so
their discrete equilibria sit at the solvability edge (sa -> 1) and 14 of them fall inside the reflection radius
RC = 0.05; the reflection then breaks the equilibrium. The as-frozen script and outputs are kept
(rad1_pl_asfrozen.py, rad1_pl_asfrozen.out/.json; the as-frozen script writes rad1_pl.* if re-run). Fix, and nothing
else: the central charge is HELD and small (QIN = 1e-4, it enters the push's enclosed held charge, gravity and E_W,
the latter with its field inside the first shell), and RC = 0.005. The shells then sit on the Plummer law to 2.5e-4 in
enclosed charge, none inside RC, max sa 0.85, and a 30,000-step unkicked check holds to 4e-14 (scratchpad). The KA-PL
lines (1e-3 static, 0.05 E_osc drift), arms, bins, windows and words are unchanged.

## A3 (2026-11-22, POST HOC: written after rad1_window.out printed the as-frozen words)

As frozen, coupling (i) reads WINDOW OPENS (47.5 to 15,027 km/s on both footings, best margin 1e6), and MT1 DOES NOT
BITE (at c_psi = c the frozen machinery gives 2 Gyr / t_cool = 5e-5 to 5e-3, against STP1's smooth-profile 2e-15 to
4e-13 per Hubble time). A win must be verified as hard as a fail. The S-PL source is suspect for the reason STP1's A4
found in its TERM arm: the solvability-edge clip. A scratchpad diagnostic (dbg_clip.py, one cell, the same dynamics)
shows:
- f_osc0 = 1e-4 and 1e-3: no clip, max s 0.851 / 0.901;
- f_osc0 = 1e-2: clip in 1.3e-5 of shell-steps; 0.03: 3.2e-4, s up to 24; 0.1: 2.8e-3, s up to 136;
- the clip radii have median 0.013 r_M: the innermost shells fall onto the small central held charge on radial
  orbits, where s = Q/r^2 runs far past 1 and u(s) is cut at u(0.999999) ~ -1e6. The radiated energy then comes from
  these spikes. Radial orbits through r -> 0 onto a point charge are a feature of the spherical shell model, not of a
  3D halo with angular momentum.
The frozen numbers and words stay in rad1_window.out/.json. POST HOC checks, nothing else changed (same dynamics,
bins, grid, bounds, escape and resolution lines, words):
1. rad1_pl_A3.py: the same runs with f_osc0 in {1e-4, 1e-3} (linear, clip-free; in the linear regime the margin does
   not depend on the amplitude) and {0.1, 0.3} with u recorded at s <= CAP for CAP in {0.999999 (as frozen), 0.99,
   0.95, 0.85 (the static law's maximum)}. The dynamics is unchanged; only the recorded source changes.
2. rad1_window_A3.py: the frozen window machinery on these sources, plus the oscillating state's own static
   distortion: if the time-mean source potential exceeds the static law's, beta^2 is cut by that factor (margin_dyn).
3. The coupling (i) word under A3 is read from the linear arm f_osc0 = 1e-3 (graded-equivalent, clip-free) and the
   cap readings are reported; whichever way they fall, the as-frozen word is reported next to them as
   ARTIFACT-DOMINATED if the cap readings move the margin by more than 10x.

## A4 (2026-11-22, POST HOC, after rad1_pl_A3.out printed and BEFORE any A3 window number)

rad1_pl_A3.out shows that f_osc0 = 1e-3 is not quite clip-free: 0 to 2.0e-7 of shell-steps clip, and in five of eight
cells one inner shell is thrown out after an edge event (max |r/r0 - 1| 13 to 850). f_osc0 = 1e-4 is clip-free in all
eight cells (max |r/r0 - 1| 0.024-0.032, the linear amplitude). So the A3 coupling (i) word is read from f_osc0 = 1e-4,
and f_osc0 = 1e-3 is reported with all four caps (as are 0.1 and 0.3). rad1_window_A3.py is changed only to evaluate
every cap for every arm and to read the word from 1e-4.

## A5 (2026-11-22, POST HOC, after every graded number)

An extra reading, not in the criteria and not graded, added to rad1_report.py to say how far the lane is from a window
on the most generous time scale: a 10 Gyr cooling line with escape from R_k within 10 Gyr, on the A3 arms (f_osc0 1e-4
clip-free; 0.1 and 0.3 capped at 0.99), graded and lenient bounds. It changes no word.
