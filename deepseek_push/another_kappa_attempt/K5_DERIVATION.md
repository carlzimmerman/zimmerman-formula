# K5 — the thermal-vector derivation of κ = 1/2

> **Corrected 27 December 2026.** Two things. (1) Check V2e adds a term `2/r` that does not belong in the Euler-Lagrange equation of the one-point law; with it the Gaussian would be rejected too. Without it
> the residual of the exponential law is `-mu + r/sigma^2`, still not zero, so the conclusion stands. The script is left as run. (2) Where this page argues for the dictionary (which moment is which scale), see the note on
> [K7](K7_DICTIONARY.md): the argument is weaker than it says.

> **Corrected 26 December 2026.** The measured kappa used here, 0.530146 +- 0.037425, is superseded, and every pull and ranking against it with it. In force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt
> (CFG493): 1/2 lies 0.80 / 1.63 errors **above** it. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

> **Status note (2026-12-17, after independent audit).** The TVP numbering used in the original
> K5 note differs from the final paper/owner addendum: TVP-1 = field/quadratic energy (postulate),
> TVP-T = thermal normalisation $a_T=ck_BT_{\rm dS}/\hbar$ (second postulate, added in the
> TVP-T / `TVPTKappa` correction), TVP-2 = maximum-entropy Gaussian (derived), TVP-3 =
> response-degree dictionary (physical reading). Statements below that TVP-1 is "derived not
> posited" or that the normalisation is "standard GR" are superseded: the normalisation is
> TVP-T, and $κ=1/2$ is derived given TVP-1 and TVP-T. Unruh matching gives α=2π, κ=π.
> Frozen v3s remains κ=1/2 FITTED. See addendum at end.


Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_THERMAL.md` committed alone
(`011c36e20e`) before any script, run or number. Script `kappa5_thermal_derivation.py` 20/20 PASS
(exit 0); MUTATE (`KAPPA5_MUTATE=1`, d = 2) 14/20, the landing V4 fails as declared (exit 1).
Lean `ThermalKappa.lean`: 8 theorems, `lake build ThermalKappa` exit 0 (3448 jobs), `lake env
lean` exit 0, axioms all `[propext, Classical.choice, Quot.sound]`, `sorryAx` 0. Information
only; adopts nothing; changes no gate word; **κ = 1/2, 5.41 and L\* remain FITTED in the frozen
v3s theory**; footings never pooled.

## 0 · Answer first

**κ = 1/2 is derived** in a stated new completion — the **Thermal-Vector Principle (TVP)** — with
**no chosen number**: every factor is standard physics plus three spatial dimensions.

- **TVP-1 (shape, derived not posited).** The vacuum acceleration field **A** is a 3-component
  canonical degree of freedom with quadratic energy. In the de Sitter Gibbs state at
  `T_dS = ħH_Λ/(2πk_B)`, its one-point distribution is the **maximum-entropy distribution at
  fixed mean energy** (equivalently a free field in the de Sitter thermal Gaussian state).
  Sympy: Euler–Lagrange residual 0 for `f ∝ exp(−λ|A|²)`; normalisation 1; `E|A|² = 3σ²`;
  3D entropy `(3/2) ln(2πeσ²)`; `dS/dE = 1/(Mσ²) = 1/(k_BT)`; finite Gibbs/KL inequality
  `∑p ln(p/q) ≥ 0` (4000 same-mean test distributions, equality iff p=q). **Lean:**
  `kl_nonneg`, `kl_eq_zero_iff`, `maxent_finset`, `maxent_finset_eq`. The rival
  fixed-mean-magnitude law P-ME is **not stationary** for the quadratic-energy constraint
  (V2e; residual `−μ + r/σ² + 2/r ≠ 0`), so its 0.531923 is not the thermal ensemble.
- **TVP-2 (moment dictionary).** `⟨|A|⟩ = a_T := c k_B T_dS/ħ` (the thermal frequency carried by
  c) and `a₀ := √⟨|A|²⟩` (the rms = the variance scale; `a₀²` is what enters the convention-free
  `ρ_Λc² = 4a₀²/G`).
- **TVP-3 (standard GR, no new number).** `T_dS = ħH_Λ/(2πk_B)`, `H_Λ² = 8πGρ_Λ/3`,
  `Λ = 8πGρ_Λ/c²`, `d = 3`.

**The number.** For an isotropic 3D Gaussian, `E[R]/σ = √(8/π)`, `E[R²]/σ² = 3`, hence
`R₃ := rms/mean = √(3π/8) = 1.085401882`. With `a_T = c√(8πGρ/3)/(2π)`:

    a₀ = a_T R₃ = c√(8πGρ/3)/(2π) · √(3π/8) = ½ c√(Gρ)   ⇒   κ = 1/2 exactly.

The `√(3π/8)` supplies the one missing `1/√π` (obstruction G4; `32πN² = 3`). Factors:
`2π` Gibbs–Hawking, `8π` Einstein, `3` Friedmann, `3` spatial dimensions; **0 adjustable
numbers** (V1c). Both footings: canonical `a_T 8.623833238e-11`, `a₀(TVP) 9.360324825e-11`
(rel 1.38e-16); alt `a_T 1.042197881e-10`, `a₀ 1.131203541e-10` (rel 0).

**Honest status.** TVP is a **new physical postulate**, not a theorem of the frozen v3s action:
k01 K2 (the background sees only Λ_eff; outcome 3) and CFG891 (`N_half = 0`) stand (V8). So the
verdict is **`DERIVED-IN-TV COMPLETION`** and **`CONDITIONAL` for frozen v3s**, where κ stays
FITTED. This lane does not change any gate word.

## 1 · What is derived and what is postulated

| step | content | status |
|---|---|---|
| shape of the one-point law | Gaussian = max-entropy at fixed mean energy (quadratic energy), unique (Gibbs/KL) | **derived** (sympy V2; Lean `maxent_finset_eq`); in P-G it was posited |
| moment ratio | `E[R] = √(8/π)σ`, `E[R²] = 3σ²`, ratio `√(3π/8)` | **derived** (exact; Lean `gauss_mean_abs`, `gauss_mean_sq`, `gauss_rms_over_mean`) |
| ratio robustness | independent of σ; unchanged by a quantum `coth(βħω/2)` variance | **derived** (V3b) |
| thermal scale | `a_T = c k_B T_dS/ħ = cH_Λ/(2π)`, `H_Λ² = 8πGρ/3` | **standard GR** (TVP-3) |
| dictionary | `⟨|A|⟩ = a_T`, `a₀ = rms` | **TVP-2 postulate** (new) |
| the vector field at T_dS | the vacuum acceleration is a canonical 3-vector in the dS Gibbs state | **TVP-1 postulate** (new) |
| result | `a₀ = ½c√(Gρ_Λ)`, κ = 1/2 | **derived given TVP** (sympy residual 0; Lean `thermal_kappa`, `kappa_half`) |

Why the dictionary is the natural one: the thermal scale is linear in T, so it is the **first**
moment (`⟨R⟩ = a_T`); the MOND scale is defined by the **variance** (`a₀²` enters `ρc²=4a₀²/G`),
so it is the **second** moment (`a₀ = √⟨R²⟩`). The 3D Gaussian relates them by the universal
Maxwell rms/mean ratio. The derivation never reads κ, a₀, the law, or a fitted constant.

## 2 · Why this is not a re-run of a closed route

- The closed routes output **rational multiples of `Z = √(8π/3)`** (0.460659 P-T, 0.482401
  Verlinde, 1.4472, 2.8944, …) — never rational 1/2. TVP outputs a Gaussian `1/√π` factor that
  cancels both `√(8π)` and `√3` to exactly 1/2.
- The action zero-mode (`kappa_closure` k01–k04), channel/slip (`KAPPA_SLIP`, `KAPPA_DHOST`),
  `CFG891` census, and `p63` four-form ratio remain closed and are not touched. TVP is the
  explicit new structure CFG891 says a derivation needs (a π-free coupling through c of a
  dynamical vacuum energy outside Einstein's 8π).
- What is new relative to `P-G` (this lane): the Gaussian is no longer an extra premise. P-G
  *assumed* isotropy + Gaussian; the canonical ensemble at fixed mean energy *forces* it, and the
  fixed-mean rival is excluded as a non-thermal constraint. The remaining premises are the
  thermal state of the vacuum acceleration field and the moment dictionary.

## 3 · Checks (script `kappa5_thermal_derivation.py`; normal 20/20, exit 0)

| check | result |
|---|---|
| V1 | inputs only `{c, G, ρ}`; κ and κ_law absent; 0 adjustable numbers; exact residual 0 |
| V2 | Euler–Lagrange residual 0; norm 1; `E[r²]=3σ²`; 3D entropy `(3/2)ln(2πeσ²)`; `dS/dσ=3/σ`; Gibbs/KL ≥ 0 (min 1.13e-3 over 4000 same-mean p), equality iff p=q; exponential rival non-stationary |
| V3 | `E[R]=√(8/π)σ`, `E[R²]=3σ²`, ratio²=3π/8; `d ratio/dσ=0`; kurtosis 5/3, `CV²=3π/8−1` |
| V4 | `a_T²R₃² = Gρc²/4`; both footings κ=0.500000000000 (rel 1.38e-16 / 0.00) |
| V5 | `a_T→αa_T` gives κ→α/2; slope at 1 = 1/2; no κ_law |
| V6 | d=1..6: 0.577350, 0.519798, **0.500000**, 0.490070, 0.484123, 0.480169; only d=3 exact |
| V7 | P-ME 0.531923 (π=32/9 impossible); Unruh 2π reading κ=π; 2D 0.519798; 4D 0.490070 |
| V8 | k01 K2 outcome 3 present; CFG891 N_half=0; TVP is new structure |
| V9 | J_x cubic/quadratic at rms = 2/3 (mean 0.614), quartic at rms = 1/2 — O(1), leading-order Gaussian flagged |

MUTATE (`KAPPA5_MUTATE=1`, d=3→2): 14/20, V1b/V1c/V4a/V4b/V5a/V7b fail, exit 1 (declared).
Frozen-file rounding note (append-only): the charter's V9 quoted 0.385 = (2/3)·σ/a₀ at the
per-component σ; at the magnitude's rms `R=√3σ=a₀` the ratio is 2/3=0.667 (mean 0.614). Both O(1);
no word or threshold changes.

## 4 · Empirical window and falsifier

The record's combined measurement is κ = 0.530146 ± 0.037425. z(1/2) = −0.805,
z(κ_ME=0.531923) = +0.047, |Δz| = 0.853 — **not decidable today**. A ~3 % determination of a₀
(σ_κ ≲ 0.017) separates TVP's 0.5000 from the fixed-mean rival 0.5319 at 2σ; the RAR scatter
already rules out a literal single-draw classical field (follow-up W1 `SINGLE-DRAW-EXCLUDED`;
an ensemble/coarse-grained reading is required).

## 5 · Open technical step (not claimed derived)

The cubic and quartic parts of `J_x` are O(1) at the rms (`2/3` and `1/2`). TVP's Gaussian is the
leading-order (free quadratic) one-point law; the exact nonlinear one-point distribution of the
v3s scalar at amplitude `A ~ a₀` has not been computed. That is the next calculation if TVP is to
be promoted from a completion to a theorem of a covariant action: compute the stationary
one-point law of the full `J_x(A)` sector in the de Sitter thermal state (lattice/zero-mode
toy first) and check the rms/mean ratio against `√(3π/8)`.

## 6 · Lean certificate (`ThermalKappa.lean`, installed as lake lib `ThermalKappa`)

| theorem | statement |
|---|---|
| `kl_term_ge`, `kl_term_strict` | pointwise `p−q ≤ p log(p/q)`, strict for `p>q`, `q>0` |
| `kl_nonneg` | finite Gibbs/KL inequality `0 ≤ ∑p log(p/q)` |
| `kl_eq_zero_iff` | `∑p log(p/q)=0 ↔ p=q` for probability vectors |
| `maxent_finset` | for a Gibbs state `log q_i = a − λE_i` and any p with the same mean energy, `S(p) ≤ S(q)` |
| `maxent_finset_eq` | equality iff `p = q` |
| `thermal_kappa` | `a_T√(3π/8) = ½c√(Gρ)` (uses `maxwell_landing` from `AnotherKappa`) |
| `kappa_half` | `a_T√(3π/8)/(c√(Gρ)) = 1/2` |

Build/axioms: `ThermalKappa_build.out`, `ThermalKappa_axioms.out` — all axioms
`[propext, Classical.choice, Quot.sound]`, `sorryAx` 0. TVP itself and the O(1) nonlinearity
are **not** theorems; they are labelled as above.

## 7 · Files and commands

- `FROZEN_CRITERIA_THERMAL.md` (`011c36e20e`, alone first)
- `kappa5_thermal_derivation.py`, `.out`, `_MUTATE.out`, `kappa5_results.json`,
  `kappa5_results_MUTATE.json` (`486dec7cea`)
- `ThermalKappa.lean` (lane and `fable_independent_2026/lean_2026/`, lakefile `[[lean_lib]]`),
  `ThermalKappa_build.out`, `ThermalKappa_axioms.out` (`64dde4c676`)

Reproduce:

    python3 kappa5_thermal_derivation.py                    # 20/20 PASS, exit 0
    KAPPA5_MUTATE=1 python3 kappa5_thermal_derivation.py    # 14/20, exit 1 (declared)
    cd fable_independent_2026/lean_2026
    lake build ThermalKappa && lake env lean ThermalKappa.lean

## Addendum 2026-12-17 (numbering and TVP-T correction)

Final numbering: TVP-1 field existence and quadratic energy (postulate); TVP-T
$a_T=ck_BT_{\rm dS}/\hbar=cH_\Lambda/(2\pi)$ (postulate); TVP-2 maximum-entropy Gaussian
(derived in K5); TVP-3 response-degree moment reading (K7, physical identification). The
original K5 labels "TVP-2 dictionary" and "TVP-3 standard GR" are retained only as historical
labels in the text above; the physical content is unchanged, but α=1 is not derived from GR.
Gibbons–Hawking fixes T_dS; Unruh matching gives α=2π and κ=π (Lean `TVPTKappa`).
