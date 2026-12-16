# FROZEN CRITERIA — K6: the κ closure theorem (classification + moment-dictionary irreducibility)

Lane `deepseek_push/another_kappa_attempt`, sub-lane K6. Follows `FROZEN_CRITERIA.md`
(4f0d5f963a), `FROZEN_CRITERIA_FOLLOWUP.md` (432edda782), `FROZEN_CRITERIA_THERMAL.md`
(011c36e20e). Written and committed **alone, before any script, run or number of this sub-lane**.
Information only; adopts nothing; changes no gate word; **κ = 1/2, 5.41 and L\* remain FITTED
in the frozen v3s theory**; footings are never pooled.

## Question

The user asks for κ = 1/2 to be **closed** by a hard mathematical route. The frozen v3s action
cannot supply it (k01 K2: the background sees only Λ_eff; CFG891: N_half = 0; KPE1/D4F1/SGL1:
the branch is closed as a boundary on the single-step grammar). K5 supplied a parameter-free
derivation inside a stated Thermal-Vector Principle (TVP). This sub-lane asks the two remaining
mathematical questions that decide whether anything more can be proved:

> **Q1 (classification).** Among all isotropic maximum-entropy laws f ∝ exp(−λ r^p) in d
> dimensions (the canonical ensemble of a power-law energy |A|^p), for which integer pairs
> (d, p) does the moment ratio rms/mean, combined with the de Sitter thermal acceleration
> a_T = c H_Λ/(2π), give exactly κ = 1/2?
>
> **Q2 (dictionary).** For a fixed 3D Gaussian, how many moment identifications
> (a_T = one homogeneous degree-1 statistic of the magnitude, a₀ = another) give κ = 1/2, and
> can any identity of the frozen action select the winning identification?

## Claimed results (to be checked, not assumed)

- **R1.** Among integer pairs (d, p) with 1 ≤ d, p ≤ 6, **only (d, p) = (3, 2)** — three spatial
  dimensions, quadratic (Gaussian) energy — gives κ = 1/2 exactly. The near misses are exact
  different numbers (d=2,p=4 → κ = π^{1/4} κ_PT/Γ(3/4) = 0.500476; d=3,p=1 → 2√2/(3√π) =
  0.531923; d=4,p=2 → 0.490070; d=1,p=2 → 0.577350). A continuous (d,p) curve crosses the target
  at non-integer p (e.g. d=2,p≈4.13), so the exact hit is the *integer* (3,2) point.
- **R2.** For a 3D Gaussian, the leading homogeneous degree-1 statistics are:
  mean m = √(8/π)σ = 1.595769σ, rms r = √3σ = 1.732051σ, mode √2σ, per-component σ. With
  a_T taken as the reference statistic and a₀ = r:
  - a_T = mean → **κ = 1/2** (the only hit);
  - a_T = rms → κ = √(2/(3π)) = 0.460659 (P-T);
  - a_T = mode → κ = 1/√π = 0.564190;
  - a_T = per-component σ → κ = √(2/π) = 0.797885;
  - a_T = mean with a₀ = mean (degenerate) → κ = κ_PT = 0.460659.
  Exact inequalities: equality of each alternative to 1/2 would force π = 8/3, π = 4, π = 8
  respectively — all rational, impossible (`irrational_pi`, Lean).
- **R3 (irreducibility).** The ratio of any two homogeneous degree-1 statistics of the Gaussian
  is a pure number independent of σ; under the field rescaling A → λA both a_T and a₀ scale by
  λ, so κ is invariant. Therefore the assignment of the two physical scales (a_T, a₀) to two
  moments is a **dictionary**, not a consequence of the distribution. The frozen v3s action
  contains no temperature and no identification of a_T with any moment; its a₀ is a free
  coupling (k01). Hence no algebraic identity of the frozen theory can close Q2; only a new
  physical principle can (K5's TVP does, and K6 records it as the unique minimal closure).
- **R4 (complex-mechanism audit).** Three heavy-math candidates are tested against exact
  formulas and closed:
  1. **Log-branch monodromy quantization on S⁴.** The y−ln(1+y) branch gives ΔS_E =
     i(πκ²/2)S_dS; requiring ΔS_E = 2πi n fixes κ² = 4n/S_dS. At κ=1/2 this needs n = S_dS/16
     ≈ 10^121, an enormous non-topological integer, not selected by any stated principle; the
     monodromy does not produce 1/2 (it produces a spacing 1/√S_dS near 0).
  2. **Euler-characteristic identity.** On the dS instanton S⁴: a₀² V₄/G = κ² S_dS exactly
     (V₄ = 8π²/(3H⁴), S_dS=π/(GH²)); at κ=1/2 this says the a₀ sector carries S_dS/4, the
     Bekenstein–Hawking quarter. This is an exact rewriting of κ=1/2, not an independent
     selection: the Euler integral ∫E₄ = 64π² = 32π²χ(χ=2) supplies 32π but leaves the ½
     (the factor 2 in 32π=2·16π and the dictionary) unforced.
  3. **Holographic 2D CFT/Cardy normalization.** The horizon entropy S_dS=πL²/G; a 2D CFT with
     central charge c and Cardy density gives S_CFT=c/6 at T=1/(2πL); matching c to S_dS fixes
     c=6S_dS, and the resulting acceleration scale is proportional to cH with a rational/2π
     coefficient, not the target 1/Z; no line of the Cardy formula carries the required
     √(3/(32π)). Recorded as a miss.
- **R5 (closure).** The two mathematical questions are now closed: (i) the unique integer
  isotropic max-entropy law that lands on 1/2 is the 3D Gaussian (R1); (ii) the winning moment
  dictionary is unique and irreducible (R2–R3); (iii) no topological/monodromy/Euler/holographic
  identity supplies it (R4). Therefore **κ = 1/2 is a theorem of the Thermal-Vector Completion
  (K5), and is underivable in the frozen v3s action**. The remaining freedom in v3s is a
  modulus (k01, KPE1), not a missing calculation.

## Checks pre-registered (script `kappa6_closure.py`)

Normal run: all C checks PASS, exit 0. `KAPPA6_MUTATE=1` flips R1 to d=2,p=4 and R2 to the
rms-time dictionary; the declared landing and dictionary checks must fail, exit 1.

| check | what must be shown |
|---|---|
| C0 | premises/inputs audit: a_T=cH/(2π) from GH; H²=8πGρ/3; no κ_law; both footings reproduce a₀. |
| C1 | (d,p) table d,p=1..6 exact sympy; only (3,2) solves κ=1/2 exactly; list exact near-miss expressions; continuous curve note. |
| C2 | dictionary table: 5 pairings with exact values; only (mean, rms) = 1/2; exact equations forcing π=8/3,4,8. |
| C3 | irreducibility: scaling λ cancels in the ratio; ratio independent of σ; Lean-checkable alternative theorems; the frozen action has no a_T. |
| C4 | monodromy: ΔS_E = i(πκ²/2)S_dS; n(κ=1/2)=S_dS/16; S_dS numeric and n huge; not O(1). |
| C5 | Euler identity a₀²V₄/G = κ²S_dS (sympy residual 0); at κ=1/2 → S_dS/4; check 32π²χ. |
| C6 | Cardy: c=6S_dS; resulting coefficient is κ_Cardy = ? compute; show ≠ 1/2 symbolically/numerically. |
| C7 | record guard: k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 closure present; K5 Lean build/axioms present. |
| C8 | final closure statement + MUTATE declaration. |

## Verdict words

- `CLASSIFICATION-UNIQUE (3,2)`; `DICTIONARY-UNIQUE (mean,rms), IRREDUCIBLE`;
  `MECHANISMS-CLOSED`; `DERIVED-IN-TV-COMPLETION` (K5); `UNDERIVABLE-IN-V3S` (modulus);
  **κ = 1/2, 5.41, L\* FITTED in v3s; no gate word changes; footings never pooled.**

## Files (to follow, append-only)

`kappa6_closure.py` (+ `.out`, `_MUTATE.out`, `kappa6_results.json`),
`ClosureKappa.lean` (dictionary-alternative theorems: 4/(3π), 1/√π, √(2/π) ≠ 1/2, plus the
main landing reuse), `K6_CLOSURE.md`, README/build.sh update.
