# CNG1 — conditional no-go: a local, Lorentz-invariant single-scalar realisation of the law is superluminal for every MOND interpolating function, so under the Adams et al. (2006) criterion it has no UV completion with an analytic S-matrix (perturbative string theory included)

Lane `closure_2026_12_19/CNG1_conditional_nogo_scalar`. Charter written **before** this
lane's script, Lean file, outputs or note, and committed alone. Information only; adopts
nothing; changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; footings never pooled;
no existing/tracked file edited.** Follows VMX1 (`closure_2026_12_19/VMX1_vacuum_vs_medium`,
`8b7be6a1fe`), whose T2(b) showed c∥² = 2 in the deep regime. CNG1 makes that general and
states the premise that turns it into a no-go.

## The class covered (frozen)

Class **S**: one real scalar φ, a local Lorentz-invariant Lagrangian with at most first
derivatives, L = −(a0²/8πG)·F(Y)/a0² up to normalisation, with Y = (∇φ)² − φ̇²/c² (AQUAL /
RAQUAL type, Bekenstein & Milgrom 1984), and

F'(Y) = μ(x),  x = √Y / a0,

with μ a C¹ function on (0, ∞) obeying the two MOND limits:

- **deep limit:** μ(x)/x → 1 as x → 0⁺;
- **Newtonian limit:** μ(x) → 1 as x → ∞;

plus μ > 0 (no ghost) and 1 + xμ'/μ > 0 (no gradient instability along the field).

**Not covered** (declared escapes, each named in the result): Lorentz-violating realisations
(TeVeS, aether, preferred frame); media and condensates (Berezhiani–Khoury superfluid; VMX1
T3); multi-field and bimetric theories; higher-derivative / Galileon realisations;
non-local kernels.

## Claims to be proved (mathematics)

- **C1 (dispersion).** Around a static background with ∇φ₀ ≠ 0, small fluctuations obey
  F' ω² = F' k² + 2F''(∇φ₀·k)². Their speed is 1 perpendicular to ∇φ₀ and
  c∥² = 1 + 2YF''/F' = 1 + x μ'(x)/μ(x) along it. Done symbolically (sympy) from the
  Lagrangian. The chain rule step is also certified in Lean.
- **C2 (sign).** c∥² > 1 at every x where μ'(x) > 0.
- **C3 (every admissible μ is somewhere increasing).** If μ obeys the two limits, there exist
  x₁ < x₂ with μ(x₁) < μ(x₂). By the mean value theorem, some ξ has μ'(ξ) > 0, hence
  c∥²(ξ) > 1. Lean, for arbitrary μ: no particular interpolating function is assumed.
- **C4 (deep regime value).** c∥² → 2 as x → 0⁺ whenever xμ'/μ → 1 (true for μ = x exactly;
  stated for the record's usual families).
- **C5 (sign link to Adams et al.).** Writing L = −F(−s), s = (∂φ)² (mostly-minus), the
  (∂φ)⁴ coefficient is −F''/2, and F'' = μ'/(2a0√Y) > 0 exactly where μ increases. So the
  superluminal sign of C2 is the "wrong" sign of their positivity bound.

Numbers (script): c∥²(x) on x ∈ [10⁻³, 10³] for the simple μ = x/(1+x), the standard
μ = x/√(1+x²), and the McGaugh RAR form (μ obtained by inverting ν(y) = 1/(1 − e^{−√y})). Report
max c∥² and the x where it occurs.

## The premise (stated, not proved)

**P-AADNR** (Adams, Arkani-Hamed, Dubovsky, Nicolis, Rattazzi, JHEP 10 (2006) 014,
hep-th/0602178): a Lorentz-invariant effective theory whose fluctuations propagate
superluminally around some background cannot be the low-energy limit of a UV theory whose
S-matrix obeys the canonical analyticity properties. By the paper's own scope, that
includes local QFT and perturbative string theory.

**Known objections, to be stated in the result with equal weight:**
- QED in curved spacetime has superluminal low-energy photons (Drummond & Hathrell, PRD 22
  (1980) 343) yet a causal UV completion (Hollowood & Shore, NPB 795 (2008) 138).
- k-essence superluminality without causal paradoxes (Babichev, Mukhanov & Vikman, JHEP 02
  (2008) 101).
- The positivity derivation expands around the trivial vacuum. Class S's F is non-analytic at
  Y = 0 (VMX1 T2a), so only the superluminality-around-backgrounds form of the criterion
  applies, not the dispersion-relation form.

## Verdict words

- **CNG1-CONDITIONAL-NOGO**: C1–C3 hold for every admissible μ. Statement allowed:
  "Under P-AADNR, no theory in class S has a UV completion with an analytic S-matrix,
  perturbative string theory included." Always with the premise and the escapes named,
  never shortened to "string theory is excluded".
- **CNG1-ESCAPE**: some admissible μ is nowhere increasing, i.e. C3 fails. Report the μ.
- **NOT EVALUABLE**: C1 cannot be derived symbolically.

## Deliverables

- `cng1_conditional_nogo.py`: C1 from the Lagrangian (sympy), C4, C5, the numbers above;
  `cng1_results.json`; exit 0 only if all checks pass.
- **Mutation** (`CNG1_MUTATE=1`, separate outputs): μ = 1/(1+x), decreasing (violates the
  limits). The C2 bite line (max c∥² > 1) must fail; exit 1.
- `ConditionalNoGo.lean`: C2, C3 for arbitrary μ (mean value theorem), the chain-rule identity
  2YF''/F' = xμ'/μ, C4 for μ = x, the premise as an explicit hypothesis (`P_AADNR`) and the
  conditional theorem from it. No `axiom` declarations. `ConditionalNoGo_MUTATE.lean` must
  fail to build.
- `CNG1_RESULT.md`.
