# SPC2 — charter addendum A1 (committed alone, before any script, Lean file or number)

Append-only. It fixes what the charter left to A1, and replaces one report item that cannot be done as worded. No graded
check, threshold, word or mutation target changes. Information only; frozen v3s κ = 1/2 FITTED; footings never pooled.

## 1. Rebinding

- **`spc2_fronts.py`** executes SPC1's committed `spc1_branch.py` without running its `main()`, exactly as SPC1's
  `spc1_front_info.py` did. That loads CHER1, and C5 inside it, unedited.
- It takes from that namespace: `bg`, `a0L`, `modes_ladder`, `summarize`, `strength`, `ref_R`, `VT2`, `vp`, `EN`, the
  grids `U_FULL`, `U_RED`, `ys_of`, `TH_FULL`, `TH_RED`, `ETAS_SCAN`, and C5's symbolic `Mloc` and its frequency
  symbol `omega`.
- **Background points** are SPC1's own:
  - `bg(a0L(foot), y, beta_v = 1e-3, etaf, gFf = 1, mu = 0, theta)`;
  - y from `ys_of(U_FULL)` (11 values of u plus y = 1e8);
  - θ from `TH_FULL` (7 angles);
  - both footings;
  - candidate etaf = 0.99.
  - That is 168 points.

## 2. F1, the principal symbol (`spc2_symbol.py`, imported by `spc2_fronts.py`)

**The rule.** For one background point:

1. Substitute every background parameter of C5's Mloc as an exact rational of 110 significant digits, read from SPC1's
   `bg` at C5's dps 120. cos θ and sin θ enter the same way.
2. Set ω = c k, with c and k symbols.
3. Compute det M(ck, k) exactly (sympy, Berkowitz) as a polynomial in k.
4. The principal symbol is its leading coefficient in k, LC(c), a polynomial in c.

That LC(c) is the highest total-degree part of the determinant, which is what the charter's rule ("terms of highest
total degree in (ω, k)") gives. Constraint rows (lapse, shift) enter through the determinant like every other row, so no
separate degree bookkeeping is needed.

**Shape required.** Each of the 10 rows has degree at most 2 in k after ω = ck, so the determinant has degree at most
20. F1 is **well formed** at a point when:
- the degree in k is exactly 20;
- LC is even in c and of degree 10, so it is degree 5 in X = c².

If F1 is not well formed at a point, its principal symbol is degenerate there, which counts as a **P1 failure** at that
point. It is not NOT EVALUABLE.

**Roots.** The five roots X are found by mpmath `polyroots` at dps 300 (extraprec 600), from the exact coefficients
converted at 300 digits.

**P1, as computed.** All five X have |Im X| ≤ 1e-40 |X|, and Re X lies in (0, ∞).

## 3. F2, the large-k limit

- `modes_ladder(par, kk)` (SPC1's A2 ladder: dps 120, nudge, 300, 800) at kL★ ∈ {1e12, 1e15, 1e18, 1e21, 1e24}.
- Phase speeds² X_j = ω_j²/k² of the five modes, sorted ascending.
- **Converged:** for every j, the relative changes |ΔX_j|/X_j between successive k are non-increasing over the last three
  steps, and the last one is ≤ 1e-12.
- **The F2 front** is the sorted X at kL★ = 1e24.
- A point where `modes_ladder` returns no 5-mode result, or that does not converge, is **UNRESOLVED**.

## 4. P2, P0, P5

- **P2.** The sorted F1 roots (real parts) and the sorted F2 X agree to relative 1e-10, all five modes, at every point.
- **P0.** At the candidate, canonical footing, y = 0, θ = 0, both F1 and F2 equal CONE1's closed form to relative 1e-12,
  all five modes. The closed form is the sorted {γ_L Δ/η, γ_F/η, γ_F/η, 1, 1}, with Δ = 1 + 4ηP̄².
- **P5 (report).** The largest relative difference between the F1 roots and the closed form, per background y.

## 5. P3 window (report)

- P1 and P2 at each η/γ_L of SPC1's `ETAS_SCAN`.
- Grid: 2 footings × y ∈ {0, 999, 1e8} × θ ∈ {0, π/4, π/2}. That is 18 points per η, 162 in all.
- This is SPC1's reduced grid: `U_RED` gives y = 0, 1 and 999. Here y = 1 is replaced by y = 1e8, the background that
  matters for S2.

## 6. P4 (report, information)

- **O3, replaced.** The charter asks for PFT1's O3 re-run with SPC1's tensor identification.
  - PFT1's selector is written inside its committed script. A re-run with another selector would be an edited copy,
    which the record does not count as PFT1.
  - Instead: at η/γ_L ∈ {1 − 1e-12, 1 − 1e-6, 1 − 1e-3}, on the P3 grid at kL★ = 1e5 and 1e6, report max |ω/k − 1|
    over modes with |ω/k − 1| < 1e-15 (SPC1's tensor identification). Next to it, report the vector's |ω/k − 1| and
    whether it lies inside PFT1's 1e-3 window.
  - This states, without editing PFT1, what O3 would read with the right selector.
- **η/γ_L = 0.8.** SPC1's one UNRESOLVED strength: alt footing, y = 1, θ = 0, kL★ = 2.4e-9.
  - At dps 1600 and 3200, `modes` is re-solved.
  - For every root with v < v_p(1e20 eV), S = VT2 (1 − VT2)² R/R_ref is computed through CHER1's `strength` and
    `ref_R`, with SPC1's scaled null-vector routine, exactly SPC1's `S_of`.
  - **Resolved** if the two precisions agree to relative 1e-6.

## 7. Mutations as run

- **M1.** η → −η: SPC1's own form, `etaf = −0.99`. It runs F1 (P1) on the candidate grid only. Bite: P1 fails at one
  point or more.
- **M2.** F2 replaced by SPC1's recipe, v² = (X₂k₂² − X₁k₁²)/(k₂² − k₁²) from kL★ = 1e5 and 1e6, with convergence not
  required. P2 is then graded against F1. Bite: P2 fails at one point or more.
- **M3.** F1 computed with η halved; F2 unchanged. Bite: P2 fails at one point or more.

Each mutation writes `spc2_fronts_MUTATE_Mx.out` and `spc2_results_MUTATE_Mx.json`, and exits 1 when it bites.

## 8. Parallelism and precision

- Points run in a fork pool of 8, with OMP_NUM_THREADS = 1 and nice 10.
- F1 at exact rationals; F2 at SPC1's ladder precisions.
- There is no numeric budget beyond the run itself. A crash is fixed, committed and disclosed, and the run is repeated
  whole.

## 9. Lean

As the charter states:
- **(a)** with k ≥ √(A/ε) + 1, for real k > 0;
- **(b)** for real b and c₀;
- **(c)** for real numbers.
