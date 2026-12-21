# PFT2 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** SPC1 ran PFT1's committed preferred-frame script along its η scan. At η/γ_L ∈ {1 − 1e-12, 1 − 1e-6,
1 − 1e-3} the S6 window lost those three η on PFT1's O3 alone. PFT1 identifies a tensor (graviton) mode by speed: every
root with |ω/k − 1| < 1e-3. On the superluminal branch the vector mode travels at v² = γ_F/η, so for η/γ_L ≥ 0.999
(γ_F = γ_L) it falls inside that window. O3 then reported c_T − 1 ≈ 5.0e-4, which is the vector's speed, not a
tensor's.

PFT1's O4 sorts radiated power with the same 1e-3 speed window: inside it counts as tensor, outside as non-tensor. At
those three η the vector's power was therefore counted as tensor power. That direction flatters O4, so SPC1's O4 passes
at those η are not trustworthy either.

This lane re-registers both checks with a tensor selector that does not use speed: the polarisation content of each
mode's null vector. It asks whether, read that way, the three η pass O3 (GW170817) and O4 (double pulsar).

Information only. Adopts nothing and moves no gate word. PFT1's word, SPC1's word and Carl's decision on SPC1's S2
stay as recorded; SPC1's recorded S6 window is not edited (a dated pointer may be appended at its end). Frozen v3s
κ = 1/2 stays FITTED. The law, a0 and κ are untouched. The canonical and alt footings are computed separately and never
pooled. Nothing here bears on string theory, Cherenkov (CHER1/SPC1 S3) or the z = 3 completion.

## Record checked before freezing (disclosed)

What the writer of this charter already knows:

- **PFT1 graded run** (η/γ_L = 1.25): O3 worst c_T − 1 = 2.582e-35; O4 max graded non-tensor/tensor power fraction
  7.547e-14; runtime 225 s.
- **SPC1's `spc1_pft1_eta0.999.out`**: O3 lists five near-luminal roots per point; three read 5.004e-4 (vector and, at
  y = 0, scalar), two read ≤ 2.6e-35 (tensors). O4 fractions at (a) read 0.0, at (b) ≤ 6.1e-35, with the vector inside
  the "tensor" bin. Word there PFT1-CANDIDATE-EXCLUDED-WINDOW-SURVIVES on O3 only.
- **SPC1's own tensor identification** (|ω/k − 1| < 1e-15 at kL★ ≥ 1e5) gives |c_T − 1| ≤ 2.7e-20 at every scanned η.
- **SPC2 P4 report**: tensors |c_T − 1| ≤ 1.74e-20; at all 54 points with η/γ_L ≥ 0.999 a vector lies within 1e-3 of
  c (1.5e-12 at η/γ_L = 1 − 1e-12).
- PFT1's field basis is (n, N_x, N_y, N_z, ζ, h₊, h×, p…), waves along z: h₊ and h× are indices 5 and 6, the two
  transverse-traceless tensor polarisations (PFT1's M2 acts on exactly those two diagonal entries).

So the writer expects the tensors to pass O3 by ~20 orders of magnitude. The open items are O4 with the vector moved
to the non-tensor bin, and whether the selector separates the modes cleanly at every point.

## Machinery (fixed)

- PFT1's committed `pft1_frame.py` (closure_2026_12_19/PFT1_preferred_frame_tests), executed by string slicing, not
  edited: its definitions up to the C0 block, its backgrounds block, `detpoly_gen` and `roots_of` from its O3 block, and
  its O4 constants, `Jquad` and `radiation` machinery. Its only rebinding is `ETAF`, asserted to occur once. C5 runs
  unedited underneath, as in PFT1. dps 300 as PFT1.
- **Mode solver.** At fixed ω, the real positive k roots of det M(ω, k), clustered as in PFT1's `radiation`; at each
  cluster the null space from the scaled SVD (PFT1's term-size scaling, 1e-100 null threshold) and its eigenbasis under
  the Hermitian part of ∂M/∂k, as in PFT1. Each eigen null vector e is one mode (with its own power, as in PFT1's O4).
- **Tensor weight** of a mode: f_T = (|e₅|² + |e₆|²) / Σᵢ |eᵢ|², in PFT1's unscaled field components.
- **Selector S_pol:** a mode is a tensor iff f_T > 1/2.
- **Clean separation** at a point: every mode has f_T ≥ 1 − 1e-6 or f_T ≤ 1e-6. A point that is not cleanly separated
  is NOT EVALUABLE.

## Grid (fixed)

- Graded η/γ_L: 1 − 1e-12, 1 − 1e-6, 1 − 1e-3. Superluminal candidate otherwise as SPC1: β = 1e-3, γ_F = γ_L,
  μ_K = 0, L★ = 24 pc, α = 0, ξ_T = 1.
- O3 points, as PFT1: both footings × {y = 0 (cosmological), background (a) at 1 AU} × θ ∈ {0, π/4, π/2}, at
  ω for 100 Hz (ωL★/c = 2π·100·L★/c). c_T − 1 = ω/k − 1 for each tensor mode.
- O4 points, as PFT1: both footings × {(a), (b)} × θ ∈ {0, π/4, π/2, 3π/4, π} at the double pulsar's ω and
  r = c/ω; y = 0 reported, not graded.
- Information, not graded: η/γ_L = 0.99 (old selector unambiguous there) on the same grid.

## Checks

- **C1 reproduction (control).** At PFT1's own candidate (η/γ_L = 1.25, β = 1e-3), with S_pol: O3 worst c_T − 1 equals
  PFT1's 2.582e-35 and O4 max graded fraction equals PFT1's 7.547e-14, each to relative 1e-3 (PFT1 prints 4 digits).
  Every C1 point cleanly separated.
- **C2 identification (control).** At every graded point: clean separation; exactly two tensor modes (counting
  multiplicity); each has |ω/k − 1| < 1e-15 (SPC1's identification); no non-tensor mode has |ω/k − 1| < 1e-15.
- **O3.** At every graded O3 point: −3e-15 ≤ c_T − 1 ≤ 7e-16 for both tensor modes (PFT1 A1 bound, GW170817).
- **O4.** At every graded O4 point: (non-tensor power)/(tensor power) < 1.3e-4 (PFT1 A1 bound, double pulsar), with
  powers summed over modes by S_pol.

## Words (frozen)

- **PFT2-SELECTOR-CLEARS**: C1, C2, O3 and O4 all pass at all three η.
- **PFT2-STILL-EXCLUDED**: C1 and C2 pass, and O3 or O4 fails at one or more of the three η (each named).
- **NOT EVALUABLE**: C1 or C2 fails, or a root solve fails, at any graded point.

If the word is PFT2-SELECTOR-CLEARS, the reading reported (not adopted) is: with O1/O2 as graded in SPC1 (they do not
use a selector), the three η pass PFT1's checks, and SPC1's S6 window as read under Carl's decision (now confirmed by
SPC2) would contain every scanned η except 0.8 (UNRESOLVED strength). SPC1's recorded window itself is not changed.

## Mutations (each writes `_MUTATE_` outputs and exits 1 when it bites)

- **M1** old speed selector (|ω/k − 1| < 1e-3 is tensor) in place of S_pol, everywhere: O3 fails at η/γ_L = 1 − 1e-3
  (expected ≈ 5e-4, SPC1's number).
- **M2** ξ_T = 1 − 1e-12 (PFT1's M2): O3 fails.
- **M3** α = 1e-2 (SPC1's M3): O4 fails.

## Lean (a)–(c), hypotheses explicit, no axioms declared

- (a) for 999/1000 ≤ r ≤ 1, 1/r < (1 + 1/1000)²: a mode with v² = 1/r falls inside the old 1e-3 window (old selector
  necessarily captures the vector at η/γ_L ≥ 0.999).
- (b) for r = 99/100, 1/r > (1 + 1/1000)²: at η/γ_L = 0.99 the old window excludes the vector.
- (c) separation: if every weight is ≥ 1 − δ or ≤ δ with δ < 1/2, the rule f > 1/2 selects exactly the set with
  weight ≥ 1 − δ.
- False twin `_MUTATE.lean` with exactly three false claims, failing with three errors.

## Procedure

Charter committed alone. Any addendum committed alone before the graded run. Smoke tests before the graded run only on
the C1 control, disclosed. Mutation runs on the final script. Push only after the result is written.
