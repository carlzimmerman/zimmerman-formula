# CONE1 — FROZEN CRITERIA (written before any script or number)

**Question (constructive).** Single-scalar MOND is superluminal (Bekenstein & Milgrom 1984; Bruneton &
Esposito-Farèse 2007; CNG1 v1.1). The record's own relativistic realisation is the preferred-frame Khronon + P family
of C4/C5. Is there a region of that family where the law is carried by a theory that is **healthy and causal, with every
propagating mode at or below light speed**? If so, give the region; if not, name the condition that blocks it.

Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED. Canonical and alt footings are computed
separately and never pooled.

## Record checked before freezing

- `covariant_push_2026_10_22/C4_khronon_parent/` (theory definition) and `C5_health/` (FROZEN_CRITERIA, README,
  `c5_health.py`, `c5_health_results.json`). C5's family T(β, η, γ_L, γ_F, μ_K, W):
  L/(N√h) = [R₃ + K_ijK^ij − (1+β)θ² + 2μ_K²(1/N − 1)²]/(4K) + P^iD_i ln N − W(u) + (η/2)E_iE^i − (γ_L/2)(D·P)²
  − (γ_F/4)F_ijF^ij, γ_L = K L★²/2, the record's W.
- C5's findings this lane starts from (not re-litigated, re-derived as check C1):
  - C4-literal (β = η = 0): conditionally healthy, but P and the khronon scalar are **instantaneous** (elliptic
    constraints), so it passes a global-time causality criterion and fails "every mode ≤ c".
  - β = 0, η > 0: gradient instability ω² = −γ_L η u₀² cos²θ k⁴ wherever u₀ ≠ 0.
  - β > 0 with the K(Q) dust (μ_K > 0): IR gradient band ω² = −βk²/(2+3β).
  - A33 form (β > 0, η > 0, γ_F = γ_L, μ_K = 0): the record's healthy EFT. Front speeds: tensor 1; scalar
    sup v² = (γ_L/η)(1 + 4ηu²/K) (round-2); transverse γ_F/η. Health needs β > 2ηu₀²/K.
- CNG1 v1.1 (doi 10.5281/zenodo.25426271) and Bruneton & Esposito-Farèse 2007 §II E: causality holds if each field's
  equations are hyperbolic and the union of causal cones admits Cauchy surfaces.

## Candidate

**A33-covariant** = T(β > 0, η > 0, γ_F = γ_L, μ_K = 0), the C5 surviving form with the khronon kinetic deformation
and a P kinetic term. The K(Q) dust (μ_K > 0) is tested as a secondary row only (C5's IR band is expected to block it).

## Checks (fixed now)

Units c = 1, K = 1 in symbolic work. Backgrounds: Minkowski; static local with constant P̄ at strength u₀ and angle θ
(u₀ over [0, a₀) in steps of a₀/100 plus u₀ = 0.999 a₀, θ over [0, π/2] in 19 steps); de Sitter at H_Λ.

- **C1 (reproduction).** sympy rederives C5's H1 dispersion relations (tensor ω² = k², transverse P ω² = (K+γ_Fk²)/η,
  scalar ω² = γ_Lk⁴/(K(2+3β)/β + ηk²)) and round-2's scalar sup v². PASS iff exact (symbolic difference 0).
- **C2 (mode count and instantaneous modes).** On every background, count propagating modes (nonzero ω² roots) and
  elliptic (instantaneous, no ω dependence) constraint directions for A33-covariant. PASS iff no field direction is
  instantaneous at β > 0, η > 0, μ_K = 0. If one remains, name it; the verdict cannot then be SUBLUMINAL.
- **C3 (no ghost).** Krein sign ω v†(∂M/∂ω)v of every root positive on every background. PASS iff true throughout
  the region claimed.
- **C4 (no gradient instability).** Every ω² real and ≥ 0 for k from 1/(10 Gpc) to the k⁴-mode strong-coupling
  scale (A69), on every background. PASS iff true; the boundary β = 2ηu₀²/K must reappear to relative 1e-6.
- **C5 (every front speed ≤ 1).** k → ∞ limit of ω²/k² for every mode on every background. PASS iff max ≤ 1. The
  analytic region is derived (expected form η ≥ γ_L/(1 − 4γ_Lu²/K), γ_F ≤ η) and checked against the numeric max to
  relative 1e-6.
- **C6 (the law is untouched).** The static (ω = 0) field equations of A33-covariant are independent of β and η,
  so the galaxy predictions, a₀ and κ are those of the frozen theory. PASS iff the symbolic difference of the static
  equations at (β, η) and at (0, 0) is zero. Tensor speed exactly 1 (GW170817 bound |c_T − 1| < 1e-15).
- **C7 (non-empty window).** Using the record's L★ and a₀ on each footing separately, exhibit an explicit (β, η) that
  passes C2–C6, and report the full allowed region in (β/β_min, η/γ_L). PASS iff non-empty on both footings.
- **C8 (causal structure).** If C2–C5 pass: every cone is inside the light cone, so Bruneton–Esposito-Farèse's
  criterion holds trivially. If C2 fails: report whether the union of cones still admits Cauchy surfaces (global time).

## Verdict words

- **CONE1-SUBLUMINAL-HEALTHY-WINDOW**: C1–C8 pass on both footings. The law has a relativistic realisation with no
  ghost, no gradient instability and no mode faster than light; the region is stated.
- **CONE1-HEALTHY-CAUSAL-NOT-SUBLUMINAL**: healthy and globally causal, but C2 or C5 fails; the blocking mode named.
- **CONE1-NO-WINDOW**: C3 and C4 cannot both hold with C5; the blocking inequality named.
- **CONE1-NOT-EVALUABLE**: C1 fails (the record's dispersion is not reproduced).

## Mutations (registered now; each must fail the stated check)

- M1: η → −η. C3 must fail (ghost).
- M2: η = γ_L/2. C5 must fail (scalar front speed² = 2).
- M3: β = 0. C4 must fail (C5's k⁴ gradient instability at u₀ ≠ 0).

## Certificates

Script `cone1_window.py` (normal and `--mutate M1|M2|M3`), outputs `.out` and `_results.json` per run. A Lean 4 file
certifies the window algebra: for real β, η, γ, u, K > 0 with β > 2ηu²/K, 4γu² < K and η ≥ γ/(1 − 4γu²/K), the scalar
speed² (γ/η)(1 + 4ηu²/K) ≤ 1, with a negated twin that must fail to build. A positive verdict is "the window exists in
this EFT"; it is not a UV completion and says nothing about strong coupling above A69's scale.
