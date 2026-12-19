# CONE1 addendum A1 (committed before any graded run; append-only)

Implementation details the charter left open, fixed before any number is seen.

1. **Machinery.** `cone1_window.py` executes C5's `c5_health.py` source unedited up to its H4 block (local quadratic
   matrix, `modes`, `summarize`, `bg`, `a0L_of`), with its output files redirected so C5's records are not touched.
   The footings are the record's exact values (9.360324825027975e-11, 1.1312035414413022e-10 m s^-2); L★ = 24 pc.
2. **Candidate point** (C7): β = 1e-3, η = 1.25 γ_L, γ_F = γ_L, μ_K = 0.
3. **k grid** (L★ units): L★/(10 Gpc) = 2.4e-9, then 1e-7, 1e-5, 1e-3, 1e-1, 1e1, 1e3, 1e5, 1e6, 1e9, 1e12 (11 values).
   A69's strong-coupling momentum lies below the Hubble scale (C5 H8), so it gives no upper cut on sub-Hubble k; the
   grid runs to C5's neutron-star scale instead.
4. **Front speeds** (C5) by Richardson extrapolation in k² from kL★ = 1e5 and 1e6: v² = (r₂k₂² − r₁k₁²)/(k₂² − k₁²),
   r = ω²/k². Tensor speed check |v − 1| < 1e-15.
5. **C1, round-2 part.** H1 is checked symbolically (as in C5). The round-2 sup v² = (γ_L/η)(1 + 4ηu²/K) is checked
   numerically: the extrapolated front speeds must equal {γ_L Δ/η, γ_F/η, γ_F/η, 1, 1} to relative 1e-9. (The Δ − 1 term
   is ~1e-18 at the record's scales and is not resolved; the symbolic principal symbol was too costly.)
6. **C6** is the linear statement: in the ω-independent part of the quadratic matrix, the block of non-shift fields
   and the shift/non-shift cross block have zero derivative in β and η. The nonlinear argument (both terms are
   quadratic in shift and time derivatives, so they and their first variations vanish on static zero-shift
   configurations) is stated in the result note, not computed.
7. **de Sitter** uses C5 H2's verified closed form ω² = (γ_Lp⁴ + 2BH²)/(B + ηp²), B = (2+3β)/β (K = 1).
8. **Mutations** run on a reduced grid (u indices 0, 10, …, 100; θ indices 0, 6, 12, 18; same k grid). Each must
   fail its stated check.
9. **Information only, not graded:** the scalar branch's maximum group velocity (it exceeds the front speed at
   finite k) and the μ_K > 0 secondary row's minimum ω² at small k.
10. Runs use 6 worker processes at nice 10, checkpointing finished points to a `.jsonl` so a stopped run resumes.
