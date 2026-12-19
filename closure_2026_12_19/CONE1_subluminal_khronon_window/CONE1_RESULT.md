# CONE1 result — the law has a healthy relativistic realisation with nothing faster than light

**Verdict: `CONE1-SUBLUMINAL-HEALTHY-WINDOW` (8/8 checks pass on both footings, computed separately).**
Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED; the law, a₀ and κ are untouched (C6).

## What was asked

Single-scalar MOND is superluminal (Bekenstein & Milgrom 1984; Bruneton & Esposito-Farèse 2007; CNG1 v1.1). The record's
own relativistic realisation is the preferred-frame Khronon + P family (C4/C5). C5 found its literal form healthy but with
instantaneous constraint modes. CONE1 asked whether the A33-covariant form (β > 0, η > 0, γ_F = γ_L, μ_K = 0) is healthy,
causal and subluminal anywhere.

## Result (charter `FROZEN_CRITERIA.md`, details `ADDENDUM_A1.md`, script `cone1_window.py`, output `cone1_window.out`)

Candidate β = 1e-3, η = 1.25 γ_L, L★ = 24 pc. Grid: 2 footings × 101 field strengths u ∈ [0, 0.999 a₀] × 19 angles ×
11 wavenumbers from L★/(10 Gpc) to the neutron-star scale (42,218 mode solves, C5's machinery unedited), plus de Sitter.

| check | result |
|---|---|
| C1 reproduction | C5's H1 dispersion exact (symbolic); numeric front speeds = {γ_LΔ/η, γ_F/η ×2, 1 ×2} to 6.4e-13 |
| C2 modes | 5 propagating modes everywhere; **no instantaneous (ω = 0) direction** (C4-literal had 2) |
| C3 ghosts | none on the grid; de Sitter kinetic term positive |
| C4 gradient stability | no ω² < 0 anywhere; health boundary β* = 2ηu₀²/K reproduced to 4e-18 |
| C5 front speeds | max v² = 1 (the two tensor modes, exactly luminal); scalar and vector 0.8; de Sitter 0.8 |
| C6 law untouched | the static block of the quadratic action has no β or η dependence; tensor speed 1 to < 1e-15 |
| C7 window | non-empty on both footings: η ≥ γ_L(1 + 1.19e-18) [canonical] / (1 + 1.74e-18) [alt], β > 2ηa₀²L★²/c⁴ ≈ 7.4e-19 / 1.09e-18 (at η = 1.25 γ_L) |
| C8 causality | every cone inside the light cone: the Bruneton–Esposito-Farèse criterion holds trivially |

Mutations, each failing its registered check: M1 (η → −η) fails C3 (wrong-sign kinetic term; on the grid it appears as 968
unstable points, in de Sitter as a negative kinetic coefficient); M2 (η = γ_L/2) fails C5 (front v² = 2); M3 (β = 0) fails
C4 (660 unstable points, C5's k⁴ instability). Normal exit 0; mutations exit 1.

Lean `SubluminalWindow.lean` (4 theorems, standard axioms, exit 0): inside the window the scalar front speed is ≤ 1;
γ_F ≤ η gives a subluminal vector; the window is non-empty for every admissible γ, u, K; below η = γ the vector is
superluminal (the bound is sharp). The negated twin fails in 3 of 4; the fourth (an existence statement whose negation-by-
flip is itself true) is not a valid falsification and is disclosed as such.

**Why the law is untouched (C6, nonlinear argument).** The two added terms, −β θ² and (η/2)E_iE^i, are quadratic in the
shift and in time derivatives. On static, zero-shift configurations they and their first variations vanish, so the static
field equations, and with them every galaxy prediction, a₀ and κ, are exactly those of the frozen theory.

## Information (not graded)

- **Group velocity.** The scalar branch ω² = γ_Lk⁴/(B + ηk²) has group velocity above its front speed at finite k:
  max v_g²/v_front² = 32/27 at ηk² = 2B. Every group velocity is ≤ c if η ≥ (32/27) γ_L ≈ 1.185 γ_L. The candidate
  (1.25) meets this; signal speed is set by the front speed in any case.
- **K(Q) dust row (μ_K > 0):** at β = 1e-3, η = 1.25 γ_L the minimum ω² at kL★ = 1e-6…1e-2 is positive on Minkowski
  (C5's IR band was on FRW with the dust; not re-tested here).

## Limits and the next question

1. This is an effective field theory window. It is not a UV completion, and the Adams et al. positivity question for a
   Lorentz-violating theory is different and not addressed.
2. **Gravitational Cherenkov radiation is the obvious next constraint.** A mode slower than light that couples to matter
   lets ultra-high-energy cosmic rays radiate into it; for Einstein-aether this bounds the speeds of all modes to be at
   least c to about 1e-15 (Moore & Nelson 2001; Elliott, Moore & Stoica 2005). If it applies here with gravitational-
   strength coupling, the window narrows to near-luminal η/γ_L ∈ [1 + ~1e-18, 1 + ~1e-15]: still non-empty, but then the
   group-velocity condition (η ≥ 1.185 γ_L) cannot also hold. Whether and how strongly the P and khronon modes couple to
   cosmic-ray matter is the question for a follow-up lane.
3. β is otherwise free above ~1e-18 here; khronon PPN and BBN (G_cosmo/G_N) bounds on β were not checked.

Footings computed separately and never pooled. Frozen v3s κ = 1/2 FITTED.
