# H2N5 departures (append-only)

Criteria `FROZEN_CRITERIA.md` (bc824056cc). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay
ADOPTED. Adopts nothing.

- **D1 (exploratory compile before the audit).** `H2N5.lean` was compiled once by hand before `h2n5_audit.py` existed.
  It compiled with exit 0 and two deprecation warnings (`ContinuousLinearMap.mul_apply`, `one_apply` in `Cont_weak`).
  The builder was changed to use `change ... ; rw [Units.mul_inv]; rfl` instead; no statement changed. The recorded
  compile (`H2N5_compile.txt`) is the audit's, with zero warnings.
- **D2 (audit's forbidden-word scan).** The first audit run read FAIL because the scan counted the word "sorry" in the
  file's header comment ("No `sorry`, no `axiom`."). The scan now removes comments before counting, and, stricter than
  frozen, also requires zero "declaration uses 'sorry'" warnings in the compile output and exactly 7 `#print axioms`
  lines each listing only propext, Classical.choice, Quot.sound. The Lean file and the mutants did not change between
  the two runs; the mutant results were the same in both.
- **D3 (continuum lemma over complex Hilbert spaces).** Mathlib's `StarOrderedRing` instance on `H →L[𝕜] H`, which
  `CStarAlgebra.ringInverse_le_ringInverse` needs, is registered for 𝕜 = ℂ only (`Analysis/InnerProductSpace/StarOrder.lean`).
  The continuum-level lemmas are therefore stated for complex Hilbert spaces E (L2) and W (form domain). The real
  operators of the record act on real L2; their complexifications satisfy the same order relations. This is stated,
  not proved, in Lean.
- **D4 (what line (iii) checks, exactly).** The script defines Ai row by row as Fraction(af) x F_row, with af the
  code's float coefficient ((1 - Yf)^2 on radial faces, 1 - Yc on angular rows) and F_row the exact quotient of the
  code's float inputs. Line (iii), 0 < Ai_ff <= F_ff, is then exactly 0 < af <= 1 on every row. The link from this exact
  D^T Ai D to the code's floating-point A is line (i) (largest relative residual 1.8e-16). Stricter than frozen, line (i)
  also requires the code's A and L to be exactly zero outside the tridiagonal band; they are.
- **D5 (TW2 detection).** TW2 multiplies one off-diagonal entry (the largest in magnitude) by 1 + 1e-6, so the
  bitwise symmetry check and the residual check both detect it. Either one is enough for "bites"; in every case the
  residual alone (2.0e-7 to 3.2e-7) exceeds 1e-13.
