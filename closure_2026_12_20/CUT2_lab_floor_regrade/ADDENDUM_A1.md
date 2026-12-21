# CUT2 — addendum A1 (C2 node counts), committed alone before the script and before any graded run

Append-only. It changes two numerical settings of check C2 and nothing else: no threshold, no check, no mutation, no
verdict word.

## What happened

After the charter (715df71fcf) and before any graded run, the script was crash-tested once on reduced grids
(`--smoke`: 9 scan values instead of 621, a 5 μm calibration step, 16 of the 288 C1 points, and real-space node counts
(6, 8, 3) and (8, 10, 4) for C2). The crash test is not graded and its outputs are not committed.

It showed a design flaw in C2 as frozen. The real-space sum has to resolve the third harmonic (n = 18), whose Newtonian
amplitude is 2 to 4 orders below the fundamental, to 1e-5 of that amplitude. At the crash-test node counts the two sums
differed by 1.7e-3 (Newton, 100 μm) and by up to 0.17 (four-pole at 12.25 meV, 250 μm) of it. Gauss–Legendre errors
fall geometrically with the node count, and that rate puts the frozen pair (10, 12, 5) and (14, 18, 7) near 1e-4 at the
100 μm gap: the convergence condition would fail by construction, and C2 would be NOT EVALUABLE whatever the formula
does.

## Change (frozen now)

- C2 real-space node counts per wedge in (r, φ, z): **(14, 18, 7), and (20, 26, 10) for convergence**, in place of
  (10, 12, 5) and (14, 18, 7).
- Unchanged: the toy geometry, the gaps, the kernels, the 17 angles, the formula's quadrature, the pass threshold (1e-4
  of the Newtonian amplitude at the same harmonic and gap) and the convergence threshold (1e-5 of it).

## Numbers the crash test showed (disclosure)

The thresholds of C1 to C5 were committed before these were seen, and none is changed.

- Statistic on the 9-value scan: marker 12.205 meV; V3 12.19, V4 11.73, V7+ 12.24, V7− 12.10 meV; V5a 12.06 meV;
  V5b (18ω and 54ω only) Δχ² = 22.3 at the old floor and a marker of 5.73 meV.
- C3 on the 5 μm step: λ_cal 40.3 μm (r = 1.04), binding sign +1.
- C1 on 16 points: largest deviation 1e-19.
- C2 at the coarse node counts: the formula and the real-space sum agreed to 5e-8 (Newton, n = 6, 100 μm) and to
  between 3e-7 and 1.3e-3 elsewhere, each within the node error of that entry.
- Base against a slightly finer quadrature: marker moved by 7e-7 meV.
