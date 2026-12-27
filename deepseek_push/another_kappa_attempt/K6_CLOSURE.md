# K6 — the κ closure theorem: unique integer law, irreducible dictionary, mechanisms closed

> **Corrected 27 December 2026.** (1) The monodromy (check C4) carries an extra factor pi. Right: Delta S_E = i (kappa^2/2) S_dS, so kappa^2 = 4 pi n / S_dS; at 1/2 this needs n = S_dS/(16 pi) = 6.58e120, and the
> spacing is 4 pi / S_dS = 3.80e-122. The grid is still far too fine to select anything ("dense", below, is the wrong word for it). C4a compares the formula with itself, so it could not see the slip; the script is left as run. (2) S_dS/4 is no Bekenstein-Hawking quarter:
> S_dS already holds it. (3) The uniqueness of (3,2), shown here for 1 to 6, now holds for whole numbers of any size, proved in Lean ([K20](K20_UNIQUE.md)). Among real numbers 1/2 lies on a curve through (3,2).

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K6.md` committed alone
(`1a57f16946`) before any script, run or number. Script `kappa6_closure.py` 11/11 PASS (exit 0);
MUTATE (`KAPPA6_MUTATE=1`, d=2,p=4 and rms-time) 9/11, C1 and C2 fail as declared (exit 1).
Lean `ClosureKappa.lean`: 3 theorems, `lake build ClosureKappa` exit 0 (3448 jobs), `lake env
lean` exit 0, axioms all `[propext, Classical.choice, Quot.sound]`, `sorryAx` 0. Information
only; adopts nothing; changes no gate word; **κ = 1/2, 5.41 and L\* remain FITTED in the frozen
v3s theory**; footings never pooled.

## 0 · Answer first

**Closed.** Two mathematical theorems and one audit settle what pure mathematics can say:

1. **Unique integer law.** Among all isotropic maximum-entropy energies `|A|^p` in `d`
   dimensions with integer `d, p ∈ 1..6`, **only (d, p) = (3, 2)** — three spatial dimensions and
   a quadratic (Gaussian) energy — gives κ = 1/2 exactly. Every other integer pair misses; the
   near misses are exact different numbers (d=2,p=4: 0.500476; d=3,p=1: 0.531923; d=4,p=2:
   0.490070; d=1,p=2: 0.577350).
2. **Unique, irreducible dictionary.** For the 3D Gaussian, among homogeneous degree-1
   statistics used as the thermal scale a_T with a₀ = rms, **only a_T = mean magnitude** gives
   κ = 1/2. The exact alternatives are different numbers: rms-time κ = √(2/(3π)) = 0.460659
   (Milgrom/Planck–Taylor), mode-time κ = 1/√π = 0.564190, per-component-time κ = √(2/π) =
   0.797885, swapped mean/rms κ = 4/(3π) = 0.424413. Equality of any alternative to 1/2 would
   force π = 8/3, 4 or 8 — rational, impossible (`ClosureKappa.lean`, `irrational_pi`).
   Both moments scale as σ, so the assignment of the two physical scales to two moments is a
   **dictionary**, not a consequence of the distribution; and the frozen v3s action line contains
   no temperature and no a_T coupling (C3). No algebraic identity of v3s can fix it.
3. **Complex mechanisms closed.** Log-branch monodromy on S⁴ gives ΔS_E = i(πκ²/2)S_dS, i.e.
   n = S_dS/16 ≈ 2.07×10^121 at κ=1/2 — a dense grid, not a topological selection. The Euler
   identity on S⁴ is a₀²V₄/G = κ²S_dS exactly; at κ=1/2 the a₀ sector carries S_dS/4 (the
   Bekenstein–Hawking quarter): a rewriting, not a derivation; ∫E₄ = 64π² = 32π²χ supplies 32π
   but not the ½. The horizon/thermal menu of six conversions is closed by π-parity: no rational
   × π^k candidate gives κ² = 1/4 (only the surface-gravity entry, which writes the target in).

**Verdict.** `CLASSIFICATION-UNIQUE (3,2)`, `DICTIONARY-UNIQUE (mean,rms) IRREDUCIBLE`,
`MECHANISMS-CLOSED`. **κ = 1/2 is a theorem of the Thermal-Vector Completion (K5) and is
UNDERIVABLE in the frozen v3s action** (modulus; k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 stand).
In v3s, κ stays FITTED; no gate word changes.

## 1 · What the two theorems mean for the framework

- The number ½ is not an arbitrary accident: it is the **unique integer canonical-ensemble
  outcome** of (three spatial dimensions, quadratic energy) with the mean/rms dictionary. This
  explains why the Gaussian/3D combination keeps recurring and why every other distribution
  gives 0.46–0.80.
- The **only remaining freedom** is the dictionary: which moment is the thermal scale and which
  is the MOND scale. K5's TVP chooses (mean = a_T, rms = a₀); no theorem inside v3s can force
  that choice, because a_T is absent from the action and both moments are homogeneous of degree
  one. This is the precise, minimal content of the whole problem: one physical identification,
  no number.
- Hence there are exactly two honest exits: (A) accept the TVP dictionary — κ = 1/2 follows
  exactly with no chosen constant (K5; Lean `ThermalKappa`, 8 theorems); or (B) add a new local
  coupling carrying the dimensionless ratio a₀²/Λ (not in v3s). Every purely mathematical
  consistency condition on the present equations leaves κ a modulus.

## 2 · Checks (script `kappa6_closure.py`; normal 11/11, exit 0)

| check | result |
|---|---|
| C0 | a_T = cH/(2π) = √(8π/3)/(2π)·c√(Gρ) = 0.460659; both footings reproduce a₀ (rel 1.38e-16 / 0) |
| C1 | (d,p) table 36 entries: only (3,2) exact; near misses exact; continuous curve hits non-integer p |
| C2 | dictionary: mean/rms 1/2; rms 0.460659; mode 0.564190; component 0.797885; swapped 0.424413; forced π = 8/3, 4, 8 |
| C3 | ratio invariant under A→λA (scaled ratio 1; d/dσ = 0); v3s action line has no T_dS/a_T |
| C4 | monodromy ΔS_E = i(πκ²/2)S_dS; n = S_dS/16 = 2.07e121; κ² grid spacing 4/S_dS = 1.21e-122 |
| C5 | a₀²V₄/G = κ²S_dS (residual 0); κ=1/2 ↔ S_dS/4; ∫E₄ = 64π² = 32π²χ (χ=2) |
| C6 | six-conversion menu: only target-writing surface-gravity entry; π-parity forbids the rest |
| C7 | k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 closure files, ThermalKappa axioms clean |
| C8 | closure statement + MUTATE declaration |

MUTATE (`KAPPA6_MUTATE=1`): 9/11, C1 (d=2,p=4 landing) and C2 (rms-time dictionary) fail as
declared, exit 1.

## 3 · Lean certificate (`ClosureKappa.lean`, lake lib `ClosureKappa`)

| theorem | statement |
|---|---|
| `kappa_swapped_ne_half` | 4/(3π) ≠ 1/2; equality forces π = 8/3 |
| `kappa_mode_ne_half` | 1/√π ≠ 1/2; equality forces π = 4 |
| `kappa_component_ne_half` | √(2/π) ≠ 1/2; equality forces π = 8 |
| (reuse) `maxwell_landing` | mean/rms dictionary = 1/2 (AnotherKappa) |

The (d,p) Gamma-table and the monodromy/Euler/Cardy audit are script-level; `irrational_pi`
carries the inequalities. Build/axioms: `ClosureKappa_build.out`, `ClosureKappa_axioms.out`.

## 4 · Files and commands

- `FROZEN_CRITERIA_K6.md` (`1a57f16946`, alone first)
- `kappa6_closure.py`, `.out`, `_MUTATE.out`, `kappa6_results.json`, `kappa6_results_MUTATE.json`
  (`a30cdc96f4`)
- `ClosureKappa.lean` (lane and `fable_independent_2026/lean_2026/`, lakefile lib), build/axioms
  outputs (`9df96bf770`)

Reproduce:

    python3 kappa6_closure.py                    # 11/11 PASS, exit 0
    KAPPA6_MUTATE=1 python3 kappa6_closure.py    # 9/11, exit 1 (declared)
    cd fable_independent_2026/lean_2026
    lake build ClosureKappa && lake env lean ClosureKappa.lean

## Addendum 2026-12-17

Nothing in the K6 classification changes: (3,2) is the unique integer-grid hit and the
(M₁,M₂) dictionary is unique and irreducible. The single physical identification named at the
end of this note is TVP-3; the normalisation α=1 is the separate postulate TVP-T (see K5/K7
addenda and `TVPTKappa.lean`). κ=1/2 is derived given TVP-1 and TVP-T, not from the frozen v3s
action.
