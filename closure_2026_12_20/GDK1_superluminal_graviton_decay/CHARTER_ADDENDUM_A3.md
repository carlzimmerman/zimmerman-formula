# GDK1 — charter addendum A3 (committed alone, before the graded runs are repeated)

Append-only. It raises one working precision frozen in A1 and records why. No check, threshold, grid, list or verdict word
changes. Information only; frozen v3s κ = 1/2 FITTED; footings never pooled.

## What happened

- The first graded runs used A1's dps 60: normal, M1 and M3, launched together after commit 8b267dd6f4.
- **M3** finished as registered: G4 FAIL, exit 1.
- **M1** did not reach its registered bite. Reading why showed two defects.

**1. A labelling bug in the M1 check.** The list of open (a)–(c) cells reused a loop variable left over from the
surrogate block. EFT y = 0 rows were therefore printed under the surrogate label ('canonical', y = 999).

The flagged row is the EFT y = 0 channel V → S + T, open for kL★ in [0.0135, 427]. That part is physical. At y = 0 the
vector has a mass (C5: η ω² = 1 + γ_F k²), and a massive vector near rest can decay into a slow scalar plus a graviton
even when every speed is below 1. The charter's M1 premise, "the modes are slower than gravitons", did not take the
vector's mass into account.

**2. Insufficient precision at high k.** The same row had an isolated open point at kL★ = 2.4e31. The scratch smoke run
showed similar isolated open cells, V → V + V and S → V + V, at kL★ ≳ 1e31. Each of these is forbidden for the
dispersions as written: a massive Lorentz-like V cannot decay into two of itself, and S lies below ck while V lies
above it.

The cause is that the terms separating the modes at high k are 1/k² relative to ck: 1/(γ_F k²) for V and B/(η k²) for
S. Those are 1e-62 at kL★ = 1e31, 7e-90 at k_L(1e20 eV), and 5e-106 at k(M_pl). At 60 digits they round away, and the
strict open test then sees rounding noise.

The normal run was stopped in its z = 3 G1 stage, before any graded rate was computed. Its partial log is kept as
`run_normal_dps60_stopped.log`. The dps 60 M1 and M3 outputs are kept with a `_dps60` suffix.

## Changes (frozen)

- **Precision.** DPS = 130 for the dispersions, G1, route U and the G4 bookkeeping. That leaves ≥ 20 digits of margin
  below the smallest 1/k² term on the z = 3 grid (5e-106).
  - Route C keeps A1's dps 50 for the amplitude sums and its dps 100 repeat.
  - Route C's kinematics (final momenta, angles, open sets) are computed at dps 130.
  - C5's `modes()` keeps dps 120, unchanged.
- **The M1 list labels EFT rows as "y=0".** The registered M1 bite is unchanged: channels (a)–(c) closed at every
  k on the EFT y = 0 and surrogate rows. If the massive-vector channel V → S + T stays open at low k, M1 does not bite
  as registered. The result will report that, with this reason, and will not redefine the bite.
- **All four graded runs are repeated whole** at the new precision: normal, M1, M2 and M3.

The scratch smoke numbers seen before this addendum (not graded) are disclosed in the result note.
