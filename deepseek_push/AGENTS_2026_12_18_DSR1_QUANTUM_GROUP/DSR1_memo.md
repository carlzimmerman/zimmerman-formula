# DSR1 — κ-Poincaré / quantum-dS / noncommutative-dS route to κ = 1/2

Lane `deepseek_push/AGENTS_2026_12_18_DSR1_QUANTUM_GROUP`. Information only; no gate word;
frozen v3s κ = 1/2 FITTED; footings never pooled. No existing file edited; no commit.

## Verdict (one paragraph)

**NO-GO for an exact, Λ-fixed DSR derivation of a0 = (1/2)c√(Gρ_Λ).** The standard
κ-(A)dS algebra has *two* independent deformation parameters — the curvature Λ (or the
radius R = c/H) and the quantum parameter κ (or q); Λ fixes R, not κ. If one adds a new
principle, **DSR-KMS** (the κ-Minkowski noncommutativity scale is the horizon scale, so the
horizon temperature is the modular temperature of κ-Minkowski), the chain does give
**TVP-T exactly**: a_T = cH/(2π). But that is only TVP-T, not 1/2:

- the κ-Minkowski modular temperature is T = κc²/(d k_B) with d = 3 in 4D (modular function
  e^{−d p₀/κ}); matching T_dS requires κ = 3ℏH/(2πc²), q = e^{2π/3};
- the DSR deformation acceleration is then a_κ = κc³/ℏ = d cH/(2π) = 3cH/(2π), so
  a_T/a_κ = 1/d = 1/3: the deformation is **O(1)** at the horizon, not perturbative;
- a_T alone gives κ_PT = √(2/(3π)) = 0.4606589, not 1/2; exact 1/2 needs the 3D Maxwellian
  rms/mean √(3π/8) = 1.0854019, a statistical moment, not a DSR object (every q-Gaussian with
  q ≠ 1 shifts it; the KMS-Boltzmann q = e^{−2π/3} gives κ = 0.48317, 3.4% low);
- the Λ-fixed deformation has p_max c = dℏH/(2π) = 5.68×10⁻³⁴ eV, 4.1×10²⁹ below the CMB
  photon and 1.8×10⁵³ below UHECRs: the κ-Poincaré dispersion cannot describe any observed
  particle;
- keeping κ at the Planck scale instead gives q = 1 + 9.746×10⁻⁶², no 2π KMS matching, and
  κ ≈ 2.894 (surface-gravity branch), 0.4607 (KMS branch), 0.9648 (radius branch) or π — never
  1/2 without the Maxwellian factor.

**Equivalence:** DSR-KMS ⇒ TVP-T, and TVP-T + κ = 3ℏH/(2πc²) ⇒ DSR-KMS. It is a
**re-derivation of TVP-T**, not an independent route, and it does not supply TVP-1.
The exact 1/2 chain is unchanged: TVP-T + TVP-1.

---

## 1. The first obstruction: Λ does not fix the deformation parameter

The κ-Poincaré algebra is a quantum-group contraction of the quantum (A)dS algebra. The
contraction keeps

  κ⁻¹ = R log q ,  R = c/H ,  q → 1 as R → ∞ ,

fixed (Celeghini–Firenze contraction; Lukierski–Nowicki–Ruegg; Majid–Ruegg). Here R is the
(A)dS radius and q the Drinfel'd–Jimbo deformation parameter. The two-parameter structure is
explicit in the modern κ-(A)dS literature: Λ and κ "govern two kinds of deformation", and the
novel effects are governed by products of the two (Ballesteros–Gubitosi–Mercati 2021,
arXiv:2110.04867; κ-(A)dS spacetime, arXiv:1905.12358).

At fixed R (fixed Λ) the map q ↦ κ(q) = 1/(R log q) is injective: every q > 0, q ≠ 1 gives a
different κ. Lean: `two_parameter_injective`, `two_parameter_family`. Consequently

> "the deformation parameter fixed by Λ" is not a theorem of κ-Poincaré/κ-(A)dS;
> it is an extra postulate. Λ alone fixes only the radius R.

The two natural Λ-related choices are:

| choice | q | κ | physical status |
|---|---|---|---|
| fixed quantum-group q (e.g. q = e) | e | 1/R | κ ~ ℏH/c², p_max ~ ℏH/c, excluded (§4) |
| Planck κ | 1 + 9.746×10⁻⁶² | M_P | DSR corrections ~10⁻⁶², no 2π KMS factor (§4) |

There is no natural intermediate: q is either a fixed number (then κ is the horizon scale) or
κ is Planckian (then q is exponentially close to 1).

---

## 2. The DSR-KMS principle and the exact TVP-T chain

The constructive part of this lane is a new principle that *does* produce TVP-T exactly.

> **DSR-KMS.** The κ-Minkowski noncommutativity scale is the de Sitter horizon scale; the
> horizon's thermal circle is the modular circle of κ-Minkowski.

**Derivation, tracking all factors.**

1. κ-Minkowski: [x̂₀, x̂ᵢ] = (i/κ) x̂ᵢ, [x̂ᵢ, x̂ⱼ] = 0, with κ a mass. Its modular function is
   I(p) = e^{−d p₀/κ}, where d is the spatial dimension (d = 3 in 4D). The modular flow is a
   global time translation with rate d/κ (Hersent 2025, arXiv:2502.12750, §4.1, Eq. (22)):
   I^{−it}(f)(x) = f(x⁰ + (d/κ)t, x).
2. The KMS weight is thermal at inverse temperature β = κ/d in the physical time x⁰, hence

   **T = κc²/(d k_B)**  (d = 3).

3. Set T equal to the de Sitter temperature T_dS = ℏH/(2πk_B):

   κ = dℏH/(2πc²) = **3ℏH/(2πc²)**,  q = exp(ℏH/(κc²)) = **e^{2π/3} = 8.162**,
   deformation length ℏ/(κc) = 2πc/(3H) = 2.094 R_dS.

4. The κ-Poincaré Casimir in the bicrossproduct basis,

   C = [2κ sinh(P₀/2κ)]² − P² e^{P₀/κ},

   has imaginary period 2πiκ: under P₀ → P₀ + 2πiκ, sinh(P₀/2κ + πi) = −sinh(P₀/2κ) (squared,
   unchanged) and e^{(P₀+2πiκ)/κ} = e^{P₀/κ}. Lean: `sinh_sq_form`, `kCasimir_period`.
   So the 2πκ scale is algebraic in the κ-Poincaré Casimir; the 2π of T_dS is the standard
   de Sitter thermal circumference, and d = 3 is the modular multiplicity. All three factors
   are tracked separately.

5. The thermal acceleration is

   a_T = c k_B T/ℏ = **cH/(2π)** = TVP-T.

   Lean: `kms_temperature_general` (any d), `kms_temperature_d3`, `kms_acceleration`.

6. The DSR deformation acceleration is

   a_κ = κc³/ℏ = **d cH/(2π) = 3cH/(2π)**,

   so a_T/a_κ = 1/d = **1/3**. Lean: `dsr_acceleration_scale`,
   `dsr_acceleration_scale_d3`, `hierarchy_at_horizon`. This is the scale at which the DSR
   correction is O(1); it is *not* Caianiello's particle-mass maximum m c³/ℏ.

**The numbers.** With the task's exact target a0 = 9.360324825×10⁻¹¹ m/s², the implied
H = a0 Z/c = 1.807421796×10⁻¹⁸ s⁻¹ (Λ = 1.090432732×10⁻⁵² m⁻², 0.13% above Planck-2018;
the framework's documented 9.36/9.42 input fork), Z = √(32π/3) = 5.788810036:

| quantity | value |
|---|---|
| cH | 5.418514229×10⁻¹⁰ m/s² |
| a_T = cH/(2π) | 8.623833238×10⁻¹¹ m/s² |
| a_κ = 3cH/(2π) | 2.587149971×10⁻¹⁰ m/s² |
| a_T/a_κ | 1/3 |
| T_dS | 2.197214847×10⁻³⁰ K |
| κ (d = 3) | 1.012594715×10⁻⁶⁹ kg |
| deformation length | 3.473919907×10²⁶ m = 2.094 R_dS |
| κ_PT = √(8π/3)/(2π) | 0.460658865962 |
| × Maxwellian √(3π/8) | 0.5 exactly |

**The landing.**

- DSR-KMS alone (a0 = a_T): κ = √(2/(3π)) = 0.460658865962; gap to 1/2 = 0.039341134 > 1/100.
  Lean: `kms_kappa`, `kms_gap`, `kms_ne_half`, `robust_gap` (any |δ| ≤ 1/100 cannot reach 1/2).
- Add the 3D Maxwellian rms/mean √(3π/8) = 1.085401882: a0 = a_T√(3π/8) = (1/2)c√(Gρ)
  exactly. Lean: `gaussian_completion`, `kms_half_iff_ratio` (the Maxwellian ratio is necessary
  and sufficient).

---

## 3. Why the deformation cannot supply the last factor

**(a) The exact branch coefficient.** Writing a0 = ξ c H with H² = 8πGρ/3 gives κ = ξ√(8π/3).
κ = 1/2 requires

  ξ = 1/Z = 1/√(32π/3) = 0.172747075.

Lean: `kappa_branch`, `half_iff_xi`. Z contains the Einstein 8π from H² = 8πGρ/3. A
momentum-space quantum group has no 8πG; this is the Class-3 root obstruction
(`KAPPA_CLASS3_DISPERSION_RELATION_VERDICT_2026-06-26.md`) seen here from the deformation-
parameter side rather than the dispersion side.

**(b) The Maxwellian factor is an ensemble moment, not a velocity.** The factor 1.0854 > 1
cannot be a DSR group velocity (that would be superluminal). It is the rms/mean of a 3D
Maxwellian. A single-particle dispersion can rescale the acceleration scale; it cannot produce
a moment ratio > 1.

**(c) Any q-deformation of the measure breaks it.** Exact 3D q-Gaussian rms/mean r(q), from
Beta-function moments (40-digit quadrature; `qgauss_ratio.py`, `dsr1_factors.py`):

| q | r(q) | r/r(1) |
|---|---|---|
| −10 | 1.034576 | 0.9532 |
| 0 | 1.047446 | 0.9650 |
| 0.5 | 1.055726 | 0.9727 |
| 0.9 | 1.074605 | 0.9901 |
| 0.99 | 1.084079 | 0.9988 |
| **1** | **1.085401882** | **1** |
| 1.001 | 1.085537906 | 1.00013 |
| 1.01 | 1.086794309 | 1.00128 |
| 1.1 | 1.103629951 | 1.01679 |
| 1.3 | 1.252479030 | 1.15393 |

r(q) < r(1) for q < 1 and > r(1) for q > 1; equality only at q = 1 (the undeformed
Maxwellian). The KMS-Boltzmann measure q = e^{−2π/3} = 0.123145 gives r = 1.048876337 and

  κ = 0.460658866 × 1.048876337 = **0.483174184** (3.4% below 1/2).

Exact 1/2 requires the *undeformed* Maxwellian, i.e. zero deformation of the measure. If the
quantum-group q itself were used as the Tsallis parameter, q = e^{2π/3} = 8.162 > 5/3 gives a
divergent variance, so the Maxwellian factor is impossible.

**(d) The radius branch is not 1/2 either.** Identifying the deformation length with R
(κ = 1/R, q = e) gives T = κc²/(3k_B) = ℏH/(3k_B), a_T = cH/3, and
κ = √(8π/3)/3 = **0.964801673**, not 1/2. Lean: `radius_branch_kappa`,
`radius_branch_ne_half`. This is the natural "Λ fixes the length" branch, and it misses 1/2 by
a factor 1.93.

---

## 4. The scale exclusion

**Λ-fixed (horizon-KMS) branch.** κ = 3ℏH/(2πc²). The κ-Poincaré massless dispersion in the
bicrossproduct basis is p = κ(1 − e^{−E/κ}), so p_max = κ and

  p_max c = κc² = dℏH/(2π) = **5.680240×10⁻³⁴ eV**.

Lean: `pmax_energy`. Compare:

| observed momentum | ratio to p_max c |
|---|---|
| CMB photon 2.348×10⁻⁴ eV | 4.13×10²⁹ |
| UHECR 1×10²⁰ eV | 1.76×10⁵³ |

No observed particle is inside the domain of the κ-Poincaré dispersion; the theory is not a
small deformation of SR for matter. (If the deformation is decoupled from matter, it cannot
generate the matter inertia a0 either.)

**Planck-κ branch.** κ = M_P = 2.176434×10⁻⁸ kg:

- q = exp(ℏH/(M_P c²)) = 1 + **9.746×10⁻⁶²**;
- a_κ = M_P c³/ℏ = c²/ℓ_P = 5.560726×10⁵¹ m/s²;
- a0/a_κ = **1.683×10⁻⁶²**;
- DSR corrections are O(a0/a_κ) ~ 10⁻⁶² and cannot move κ from the classical branches
  (2.894, 0.4607, 0.9648, 5.789) to 1/2. The gap is O(1).

Lean: `hierarchy_ratio` (general), `hierarchy_at_horizon` (2π/(dZ) = 0.361801 at the horizon),
`dsr_branches_ne_half` (surface gravity, KMS, temperature root all ≠ 1/2).

**Dilemma.** The κ that yields the 2π KMS circle is at the horizon scale and is excluded by
p_max; the κ that is physically allowed is Planckian and yields no 2π KMS matching and no 1/2.
There is no intermediate natural choice.

---

## 5. Is DSR-KMS equivalent to TVP-T or independent?

**Equivalent.** `kms_equiv_tvpt` proves

  a_T = c k_B T/ℏ  and  a_T = cH/(2π)  ⇔  T = ℏH/(2πk_B).

The DSR-KMS chain and TVP-T are the same statement in different variables (κ ↔ T). The new
content is the *derivation* of TVP-T from the modular circle (the 2π is the de Sitter thermal
circumference; the d is the modular multiplicity), not a new numerical route to 1/2.

Chain comparison:

| chain | inputs | output |
|---|---|---|
| TVP | TVP-T + TVP-1 | 1/2 (exact) |
| DSR1 | DSR-KMS + TVP-1 | 1/2 (exact), with DSR-KMS ⇔ TVP-T |
| DSR alone | DSR-KMS | 0.460658866 (no) |
| DSR + q-Gaussian measure | DSR-KMS + q = e^{−2π/3} | 0.483174184 (no) |
| DSR + radius length | κ = 1/R | 0.964801673 (no) |
| DSR at Planck κ | κ = M_P | 2.894 / 0.4607 / … + 10⁻⁶² corrections (no) |

DSR1 does not reduce the number of independent inputs: it replaces the TVP-T postulate by an
equivalent principle. It is a re-description, not an independent derivation.

---

## 6. Prediction

**Primary (robust).** No observable DSR/Lorentz-violation dispersion at any accessible energy.
The Λ-fixed DSR parameter is either the horizon scale (p_max c ≈ 5.7×10⁻³⁴ eV, excluded by the
mere propagation of CMB photons and UHECRs) or the Planck scale (corrections ~10⁻⁶²). The only
low-energy consequence of the DSR-KMS principle is the TVP relation a0 = cH/Z, i.e. the a0-line,
BTFR and the a0(z) ∝ √ρ_DE(z) law, with **no energy-dependent speed of light**. A detection of
DSR time delay / energy-dependent c at any energy would falsify the Λ-fixed DSR interpretation.

**Secondary (model-dependent).** If the horizon velocity ensemble is non-Maxwellian, κ shifts by
r(q)/r(1). The KMS-Boltzmann q = e^{−2π/3} predicts

  κ = 0.483174184  (3.4% below 1/2).

Current record σ_κ = 0.037 cannot distinguish 0.4832 from 0.5; LAM1's 3σ target σ_κ = 0.00787
would distinguish them at ~2.2σ. This is a possible future discriminator of the Maxwellian
assumption, not a DSR confirmation.

**Sharp mathematical.** DSR-KMS at d = 3 predicts q = e^{2π/3} = 8.162 (deformation length
2πR/3); the "deformation length = R" variant predicts q = e. Both are exact consequences of the
principle and are unobservable directly.

---

## 7. Lean certificate

`DSR1.lean`: **34 theorems, exit 0, axioms {propext, Classical.choice, Quot.sound}, 0 sorry**.
`DSR1_MUTATE.lean`: 26 theorem conclusions negated, **27 errors, every mutated theorem has at
least one error line**. `python3 dsr1_build.py` ends **BUILD: READY**.

Grouped theorem list:

- branch algebra: `kappa_branch`, `half_iff_xi`, `radius_branch_kappa`,
  `radius_branch_ne_half`, `surface_gravity_ne_half`, `temperature_root_ne_half`,
  `pi_ne_half`, `dsr_branches_ne_half`
- KMS/TVP-T: `kms_temperature_general`, `kms_temperature_d3`, `kms_acceleration`,
  `kms_equiv_tvpt`, `dsr_acceleration_scale`, `dsr_acceleration_scale_d3`
- landing/gap: `kms_kappa`, `kms_gap`, `kms_ne_half`, `gaussian_completion`,
  `kms_half_iff_ratio`, `robust_gap`
- scale/two-parameter: `pmax_energy`, `hierarchy_ratio`, `hierarchy_at_horizon`,
  `two_parameter_injective`, `two_parameter_family`, `q_d3`
- Casimir: `sinh_sq_form`, `kCasimir_period`
- helpers: `sqrt_83_mul_sqrt_38`, `sqrt_83_mul_sqrt_38'`, `iso_div`, `sqrt_83_eq`,
  `kms_kappa_key`, `sqrt_83_gt_two`

**What is NOT certified:** that the κ-Minkowski algebra is the correct horizon algebra; that
T = κc²/(d k_B) is the physical KMS temperature; that the velocity ensemble is Maxwellian; the
q-Gaussian uniqueness (40-digit Beta-function numerics, not Lean); the measured CMB/UHECR
ratios (data statements); any claim that DSR is "wrong" (only that it cannot derive the exact
Λ-fixed 1/2).

---

## 8. Files and reproduce

| file | contents |
|---|---|
| `DSR1.lean` | 34-theorem certificate + `#print axioms` |
| `DSR1_MUTATE.lean` | negated twin (26 conclusions negated) |
| `dsr1_build.py` | generates both, compiles, checks axioms and per-theorem mutation errors |
| `compile.txt`, `compile_MUTATE.txt` | build transcripts |
| `DSR1_draft.lean` | hand-written source used by the build script |
| `dsr1_factors.py` | factor audit (all numbers above) |
| `dsr1_factors_results.json` | machine-readable audit |
| `qgauss_ratio.py` | exact q-Gaussian Beta-function moments |

Reproduce:

```
python3 dsr1_factors.py     # FACTOR AUDIT: OK
python3 dsr1_build.py       # BUILD: READY (34 theorems; 26 mutated; 27 errors; clean axioms)
```

---

## 9. Honest limits

- The modular temperature T = κc²/(d k_B) uses the modular function e^{−d p₀/κ}; the d = 3 is
  the 4D spatial dimension. The identification of the modular flow with the *physical*
  temperature is a principle, not a theorem. The 2π of TVP-T is the KMS circle; the d is the
  geometric multiplicity. Both are tracked; neither is fixed by Λ alone. The related literature
  (Hersent 2025) likewise says the temperature is "κ with d a geometrical prefactor", so the
  d-factor is convention-dependent, but it cannot be set to zero and it does not cancel in
  a_T/a_κ.
- The q-Gaussian is a model of a deformed measure, not a derivation from κ-Poincaré. The
  uniqueness q = 1 is numerical (Beta functions); a finely tuned non-q-Gaussian measure could
  reproduce √(3π/8), but that is inserting the answer, not a derivation.
- The p_max exclusion uses measured CMB/UHECR energies. If the deformation is matter-blind, the
  exclusion weakens, but then the deformation cannot generate the matter inertia a0.
- No gate word moves; frozen v3s κ = 1/2 FITTED remains FITTED. The DSR1 result is information
  only.

---

## 10. One-line closure

**DSR1 CLOSED: Λ fixes the radius, not the deformation; the only Λ-fixed choice that yields the
2π KMS circle puts κ at the horizon (p_max c ≈ 5.7×10⁻³⁴ eV, excluded by CMB/UHECR), gives
a_T = cH/(2π) = TVP-T but κ = 0.4606589, and leaves the exact 1/2 to the independent Maxwellian
rms/mean √(3π/8); DSR-KMS is a re-derivation of TVP-T, not an independent route, and the
Planck-κ alternative has 10⁻⁶² corrections and no 1/2.**
