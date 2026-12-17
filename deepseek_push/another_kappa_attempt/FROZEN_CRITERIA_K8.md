# FROZEN CRITERIA — K8: robustness audit of the TVP derivation

Lane `deepseek_push/another_kappa_attempt`, sub-lane K8. Follows `FROZEN_CRITERIA.md`
(4f0d5f963a), `FROZEN_CRITERIA_FOLLOWUP.md` (432edda782), `FROZEN_CRITERIA_THERMAL.md`
(011c36e20e), `FROZEN_CRITERIA_K6.md` (1a57f16946), `FROZEN_CRITERIA_K7.md` (f065899e90).
Written and committed **alone, before any script, run or number of this sub-lane**.

Owner direction (2026-12-16): "keep going.. make it more robust" after the TVP completion was
adopted and pushed (`TVP COMPLETION: κ = 1/2 DERIVED`, origin `06d3dcb73e`). K8 is a robustness
audit of that derivation: it tests whether κ = 1/2 survives every microphysical, statistical,
geometric, thermal and non-Gaussian variation that the completion does not fix, and it isolates
the exact hypotheses that are load-bearing. Information only relative to the frozen v3s action:
**v3s κ = 1/2 FITTED unchanged; no v3s gate word moves; TVP completion stays DERIVED there;
footings never pooled.**

## What K8 must establish (or refute)

For the TVP completion (K5 TVP-1: 3-component canonical acceleration field with quadratic energy
in the de Sitter Gibbs state at T_dS = ħH_Λ/(2πk_B); K5 TVP-2 Gaussian = max entropy at fixed
mean energy; K7 TVP-3 dictionary from response degrees: degree-1 Unruh → M1 = mean,
degree-2 vacuum relation → M2 = rms), the derived value is
κ = (M2/M1) κ_PT = √(3π/8)·√(8π/3)/(2π) = 1/2.

K8 varies every ingredient that is **not** fixed by the completion and measures the response of κ:

- **R1 — microphysical invariance (exact).** Any isotropic quadratic Hamiltonian, any stiffness M,
  any temperature T, any number of modes, classical or quantum (variance
  σ² = (ħ/(2Mω))coth(βħω/2)): the 3D Gaussian ratio √(3π/8) is independent of σ, so κ = 1/2
  exactly. Claimed: derivative w.r.t. every microphysical parameter = 0; 5 parameter sets
  (including zero-point coth → 1 and high-T coth → ∞) give κ = 0.5 to 1e-15; both footings.
- **R2 — temperature convention.** If a_T = α·cH_Λ/(2π) (α arbitrary), then κ = α/2; κ = 1/2
  ⟺ α = 1. GH fixes α = 1 (Euclidean period 2π; no free α). Empirical κ_meas = 0.530146 ±
  0.037425 gives α = 2κ_meas = 1.060292 ± 0.074850, z = −0.805 for α = 1 (not decided today).
  The K5 Unruh-2π rival (κ = π) is the α = 2π case and fails. Claimed: derivative 1/2; exact
  iff α=1.
- **R3 — dimension.** κ(d) = κ_PT·Γ((d+2)/p)^{1/2}Γ(d/p)^{1/2}/Γ((d+1)/p) at p=2; d = 3 is
  fixed by 4D spacetime and a·u = 0 (acceleration has exactly 3 spatial components). Claimed:
  d=1 0.577350, d=2 0.519798, d=3 0.500000, d=4 0.490070, d=5 0.484123, d=6 0.480169; only d=3
  exact; dκ/dd at 3 = −0.0132403 (a 1% change in d shifts κ by −0.08%).
- **R4 — anisotropy.** For an anisotropic 3D Gaussian with per-component σ_i, κ depends on
  σ_i only through the angular average of r. Parameterizations: symmetric (1+ε, 1−ε, 1) and
  trace-fixed (1+ε, 1−ε/2, 1−ε/2). Claimed: κ(0)=1/2 exactly; first derivative at ε=0 = 0
  (κ is even in ε by σ→permutation symmetry); leading shift c₂ε² with c₂ ≈ 0.3167 (symmetric)
  and 0.2365 (trace-fixed); at the CMB anisotropy level ε ≤ 1e-5 the shift is ≤ 3.2e-11.
  De Sitter's SO(3) fixes ε = 0; small anisotropy is harmless quadratically.
- **R5 — coherent mean field / EFE.** A noncentral 3D Gaussian with mean μ along z: the total
  second moment is ⟨|A|²⟩ = 3σ² + μ²; the mean magnitude is the noncentral-χ₃ mean. κ(μ) =
  κ_PT√(3σ²+μ²)/⟨r⟩ is even in μ; derivative at μ=0 = 0. Claimed shifts (total rms):
  μ=0.2σ → −4.36 ppm; μ=0.5σ → −154.6 ppm; μ=1.0σ → −1807 ppm (0.36%); μ=1.5σ → −5898 ppm.
  So a coherent mean field (external/EFE) does not destabilize κ at the sub-percent level; the
  correct dictionary uses the total second moment (vacuum energy sees all variance), and the
  central-rms reading (which would drift more) is recorded separately as NOT the dictionary.
- **R6 — non-Gaussianity.** (a) Generalized Gaussian p: κ(d=3,p), derivative at p=2 =
  −0.015186; p=2±0.1 shifts ∓0.001519 (0.30%); p=4 → 0.485492; p=1 → 0.531923. (b) Quartic
  anharmonic perturbation p(r) ∝ r²e^{−r²/2}(1 − εr⁴): dκ/dε at ε=0 = −1/2 exactly (sympy).
  So exact 1/2 requires exactly quadratic energy (p=2, ε=0), which TVP-1 supplies by
  construction (free quadratic Hamiltonian); sub-percent non-Gaussianity changes κ at the
  0.1–0.5 % level, not catastrophically. This is the sharp boundary K5 §5 named.
- **R7 — finite-sample estimator.** For N iid draws from the 3D Gaussian, the plug-in ratio
  r̂ms/r̂mean has an O(1/N) bias; sympy delta method gives the coefficient b; Monte Carlo at
  N = 100, 1000, 10000 confirms b/N; the corrected estimator is unbiased to O(1/N²); the
  single-draw reading remains excluded by K4 W1 (0.104975 vs 0.056047 dex). Claimed:
  bias→0 as N→∞; the completion is an ensemble/coarse-grained statement, not a per-galaxy draw.
- **R8 — Lean certificate.** `RobustKappa.lean` (new lake lib, defaultTargets unchanged):
  `kappa_alpha` (a_T = α c H/(2π), a₀ = a_T√(3π/8) ⟹ a₀ = (α/2) c√(Gρ)),
  `kappa_alpha_half_iff` ((α/2 = 1/2) ↔ α = 1), `kappa_d1_ne_half` (d=1 value 1/√3 ≠ 1/2).
  Build exit 0, axioms standard, sorryAx 0.
- **R9 — gate record.** TVP completion stays `DERIVED`; frozen v3s stays `FITTED`; no v3s gate
  word moves; footings never pooled; K8 adds robustness evidence only.

## Checks pre-registered (`kappa8_robustness.py`)

Normal run: all checks PASS, exit 0. `KAPPA8_MUTATE=1` flips R2 to α = 2 and R6 to p = 4; the
declared landing/convention checks must fail, exit 1.

| check | what must be shown |
|---|---|
| R0 | inputs: K5 20/20, K6 11/11, K7 11/11 outputs present; K8 does not read κ_law; footings. |
| R1 | quadratic Hamiltonian: ratio independent of σ (derivative 0), classical/quantum coth; 5 parameter sets κ=1/2 to 1e-15; both footings. |
| R2 | α scaling: κ=α/2; derivative 1/2; equality iff α=1; empirical α=1.0603±0.0749, z=−0.805; α=2π (Unruh-2π) κ=π. |
| R3 | κ(d) table d=1..6 exact; only d=3 is 1/2; dκ/dd(3)=−0.0132403. |
| R4 | anisotropy exact angular quadrature: κ(0)=1/2; first derivative 0 at ±ε; c₂ symmetric 0.3167, trace-fixed 0.2365; ε=1e-5 shift ≤3.2e-11. |
| R5 | noncentral χ₃: total-rms κ shifts −4.36 ppm / −154.6 ppm / −1807 ppm at μ=0.2/0.5/1.0σ; derivative at 0 = 0; central-rms reading reported separately as not the dictionary. |
| R6 | generalized-Gaussian derivative −0.015186; p=2±0.1 shifts ∓0.001519; p=4 0.485492, p=1 0.531923; quartic anharmonic dκ/dε=−1/2 exact. |
| R7 | delta-method bias coefficient b; MC N=100/1000/10000 confirms b/N (within noise); single-draw excluded reference present. |
| R8 | RobustKappa build exit 0, axioms standard, sorryAx 0; K5/K6/K7 Lean present. |
| R9 | gate record: TVP DERIVED, v3s FITTED, no pooled footings; MUTATE declaration. |

## Verdict words

`ROBUST: exact in the free quadratic isotropic 3D sector (σ, M, T, quantum/classical, modes)`;
`ROBUST-PERTURBATIVELY: anisotropy O(ε²), coherent mean O(μ²/σ²) small, non-Gaussianity O(ε)
with coefficient −1/2 (exact Gaussian need)`;
`SHARP HYPOTHESES: 3 spatial dimensions, quadratic free energy, isotropic, T_dS=ħH/(2π)`;
`TVP COMPLETION: κ=1/2 DERIVED (unchanged); v3s: κ=1/2 FITTED (unchanged)`;
`footings never pooled`.

## Files (to follow, append-only)

`kappa8_robustness.py` (+ `.out`, `_MUTATE.out`, `kappa8_results.json`), `RobustKappa.lean`
(+ build/axioms), `K8_ROBUSTNESS.md`, README/build.sh update.

## Amendment 2026-12-17 (audit corrections; original criteria kept)

- R2: Gh fixes T_dS, not α; α=1 is TVP-T (postulate), and Unruh matching is α=2π -> κ=π.
- R4: the quadrature normalisation divides by det Σ = (σ₁σ₂σ₃)², i.e. by σ₁σ₂σ₃ (previously
  divided by sqrt(det Σ) by mistake). Corrected coefficients c₂(sym)=1/15, c₂(trace-fixed)=1/20;
  CMB ε≤1e-5 shift ≤6.7×10⁻¹². Script/outputs/JSON/figures regenerated: 12/12 PASS, MUTATE
  exit 1 with R2/R6 failing as declared.
- R5: coherent mean/EFE expansion starts at O(μ⁴/σ⁴) (μ² cancels); leading relative −μ⁴/180;
  quoted ppm values are relative.
- R6: 1% shift in p is ~6×10⁻⁴ relative (~3×10⁻⁴ absolute); quartic derivative notation is
  d⟨r²⟩/dε=−60, dM₂/dε=−10√3.
- R7: the bias coefficient is relative −7.1903%/N; N=10000 Monte Carlo bias is below the noise.
