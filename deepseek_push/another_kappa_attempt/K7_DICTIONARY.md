# K7 — the TVP dictionary derived from response degree; TVP completion closed with κ = 1/2 DERIVED

> **Corrected 27 December 2026.** The rule on this page does not force the pair (1,2). The Unruh temperature is linear in acceleration only in **flat** space; in de Sitter space, where TVP-1 puts the field, it is not, at
> accelerations as small as these. The vacuum relation is as quadratic in a_T as it is in a_0, so it does not tell the two scales apart. And g^2 = a_0 g_N is linear in a_0, so it is no second reason for degree 2. Applied
> evenly the rule gives (2,2) and 0.4607. TVP-3 is a choice, made after the landing was known; the factor in TVP-T is chosen too, so "no fitted number" below is too strong. The sums on this page are right.

> **Status correction (2026-12-17, after independent audit).** This note's original wording
> derived the thermal normalisation a_T = cH/2π from "Unruh matching"; that is superseded.
> Unruh matching T_U = T_dS gives |A| = cH (α = 2π), hence κ = π. The value α = 1 (a_T = c k_B T_dS/ħ)
> is the separate normalisation postulate **TVP-T**. K7's response-degree argument supplies the
> moment assignment (first vs second) only; it does not derive α = 1. TVP-3 is therefore a
> physical reading, not a theorem of the distribution, and "zero fitted numbers" is replaced by
> "derived given TVP-1 and TVP-T". The v3s status is unchanged (κ = 1/2 FITTED). See addendum.


Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K7.md` committed alone
(`f065899e90`) before any script, run or number. Script `kappa7_dictionary.py` 11/11 PASS
(exit 0); MUTATE (`KAPPA7_MUTATE=1`, degrees (2,1), rms-as-thermal) 9/11, D2 and D3 fail as
declared (exit 1). Lean `DictionaryKappa.lean`: 3 theorems, `lake build DictionaryKappa` exit 0
(3449 jobs), `lake env lean` exit 0, axioms all `[propext, Classical.choice, Quot.sound]`,
`sorryAx` 0. Owner direction 2026-12-16: adopt the TVP completion and make the result a
derivation. **TVP COMPLETION: κ = 1/2 DERIVED.** The frozen v3s action is untouched: **v3s:
κ = 1/2 FITTED (unchanged)**; no v3s gate word moves; footings never pooled.

## 1 · The missing input after K5/K6

K5 derived TVP-1 (3-component canonical acceleration field, quadratic energy, de Sitter Gibbs
state at T_dS = ħH_Λ/(2πk_B)) and TVP-2 (one-point law = maximum-entropy law at fixed mean
energy ⇒ 3D Gaussian). K6 proved that among integer (d,p) only (3,2) gives κ=1/2 and that the
moment dictionary is irreducible by any identity of the distribution or of v3s. TVP-3 was stated,
not derived: a_T = mean magnitude, a₀ = rms. K7 derives TVP-3.

## 2 · The derivation (response-degree theorem)

The field A is an isotropic 3-component Gaussian with per-component scale σ. Define the
homogeneous degree-1 moment functionals

$$M_n = \langle |\mathbf A|^n\rangle^{1/n},\qquad M_1=\sqrt{\frac{8}{\pi}}\,\sigma,\qquad
M_2=\sqrt{3}\,\sigma .$$

Under A→λA, M_n→λM_n; every physical scale extracted from the ensemble is M_n times a pure
number. The two scales are fixed by the **degree of the relation that defines each**:

**Thermal scale — degree 1 (Unruh-linear).** The de Sitter temperature is read by an
Unruh–DeWitt detector, whose response is **linear** in the acceleration magnitude:
$k_BT_U=\hbar |\mathbf A|/(2\pi c)$. The mean response of the Gaussian bath is therefore
proportional to the **first** moment. Setting the mean Unruh temperature to T_dS gives

$$a_T = M_1 = \frac{c k_B T_{\rm dS}}{\hbar} = \frac{c H_\Lambda}{2\pi}.$$

**MOND scale — degree 2 (quadratic vacuum relation).** The vacuum relation is **quadratic** in
a₀: $\rho_\Lambda c^2 = a_0^2/(\kappa^2 G)$, equivalently $a_0^2 = G\rho_\Lambda c^2/4$ at
κ=1/2; the a₀-line's left side $g_{\rm obs}^2-g_N^2$ is quadratic in the field. The scale that
saturates a quadratic relation is the **second** moment (rms):

$$a_0 = M_2 = \sqrt{\langle|\mathbf A|^2\rangle} = \sqrt3\,\sigma.$$

**Landing.** $M_2/M_1=\sqrt{3\pi/8}$ exactly (3D Gaussian), so

$$\frac{a_0}{a_T}=\sqrt{\frac{3\pi}{8}},\qquad
\kappa=\frac{a_0}{a_T}\,\kappa_{PT}
=\sqrt{\frac{3\pi}{8}}\;\frac{\sqrt{8\pi/3}}{2\pi}=\frac12 .$$

Zero free numbers: only d=3 (spatial acceleration components), the response degrees (1,2), the
3D Gaussian moments, the de Sitter 2π and Einstein's 8π/3 enter; `maxwell_landing` (Lean
`AnotherKappa`) gives exactly 1/2.

**Degree-selection uniqueness.** Among (q_T, q_v) ∈ {1,2}² with a_T = M_{q_T}, a₀ = M_{q_v}:

| (q_T, q_v) | κ | value | hit 1/2 |
|---|---|---|---|
| (1,1) | $\kappa_{PT}=\sqrt{2/(3\pi)}$ | 0.460659 | no |
| **(1,2)** | **1/2** | **0.500000** | **yes** |
| (2,1) | $4/(3\pi)$ | 0.424413 | no |
| (2,2) | $\kappa_{PT}$ | 0.460659 | no |

Only (1,2) hits 1/2, and (1,2) is the degree of the two relations already in the framework
(Unruh T∝a; ρ∝a₀²) — not chosen to hit the target.

**The one structural input left stated, not hidden.** TVP-1's existence of the 3-component
acceleration degree of freedom with quadratic energy in the de Sitter Gibbs state at T_dS is the
completion's one postulate (K5). TVP-2 is derived from it by maximum entropy (K5 Lean); TVP-3 is
derived here from the response degrees. Within the TVP completion κ=1/2 is a theorem with no
fitted number. In the frozen v3s action — no T_dS, no a_T coupling (K6 C3) — κ stays FITTED.

## 3 · Checks (`kappa7_dictionary.py`, normal 11/11 exit 0)

| check | result |
|---|---|
| D0 | K5 20/20 and K6 11/11 inputs present; ingredients only d=3, 2π, 8π/3, √(8/π), √3; zero free numbers |
| D1 | M1 = √(8/π)σ, M2 = √3σ homogeneous degree 1; M2/M1 = √(3π/8) |
| D2 | degrees (1,2): κ = (M2/M1)κ_PT = 1/2, residual 0; canonical/alt footings rel 1.38e-16 / 0 |
| D3 | (1,1)/(2,2) 0.460659; (1,2) 1/2; (2,1) 0.424413; only (1,2) hits |
| D4 | mode 0.564190, component 0.797885, swapped 0.424413; not 1/2 and not response moments |
| D5 | Unruh linear (K5 charter, Milgrom 1999) and vacuum a₀²=Gρc²/4 quadratic (v3s) present |
| D6 | channel-count dust no-go (K_AUDIT CAPSTONE) untouched; this route uses no second metric channel, no cp |
| D7 | DictionaryKappa build exit 0, axioms clean, sorryAx 0; K5/K6 Lean present |
| D8 | TVP completion gate DERIVED; v3s gate FITTED unchanged; footings never pooled |

MUTATE (`KAPPA7_MUTATE=1`): 9/11, D2 and D3 fail as declared, exit 1.

## 4 · Lean (`DictionaryKappa.lean`, lake lib `DictionaryKappa`)

| theorem | statement |
|---|---|
| `kappa_dictionary_landing` | a_T = κ_PT c√(Gρ), a₀ = a_T√(3π/8) ⟹ a₀ = ½ c√(Gρ) |
| `kappa_PT_ne_half` | √(8π/3)/(2π) ≠ 1/2; equality forces π = 8/3 |
| `degree_selection_only_one_two` | κ_PT ≠ 1/2 and 4/(3π) ≠ 1/2, so only (q_T,q_v)=(1,2) hits 1/2 |

Build/axioms: `DictionaryKappa_build.out`, `DictionaryKappa_axioms.out`. Earlier K5
(`ThermalKappa`, 8 thms) and K6 (`ClosureKappa`, 3 thms) remain green.

## 5 · Gate record and what is adopted

- **TVP COMPLETION: κ = 1/2 DERIVED** — adopted as the completion on the owner's direction
  (`OWNER_DECISION_2026-12-16_TVP_COMPLETION.md`). One structural postulate (TVP-1), with TVP-2
  and TVP-3 derived; no fitted number.
- **Frozen v3s: κ = 1/2 FITTED (unchanged).** No v3s equation, gate word, or fit is changed;
  k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 stand. Footings 9.3603e-11 / 1.1312e-10 m/s² are
  never pooled.
- The K_AUDIT two-channel/cp route for dust remains closed by its no-go; that route is not used
  or reopened here.

Reproduce:

    python3 kappa7_dictionary.py                    # 11/11 PASS, exit 0
    KAPPA7_MUTATE=1 python3 kappa7_dictionary.py    # 9/11, exit 1 (declared)
    cd fable_independent_2026/lean_2026
    lake build DictionaryKappa && lake env lean DictionaryKappa.lean

## Addendum 2026-12-17 (TVP-T correction)

- The thermal scale is $a_T=M_1=c\,k_BT_{\rm dS}/\hbar=cH_\Lambda/(2\pi)$ by the postulate TVP-T.
- Unruh matching, $\hbar M_1/(2\pi c k_B)=T_{\rm dS}$, gives $M_1=cH_\Lambda$ (α=2π) and $\kappa=\pi$;
  this is a rival, not this derivation (Lean `TVPTKappa.lean`: `tvpt_alpha_one_landing`,
  `unruh_matching_kappa_pi`, `unruh_pi_ne_half`).
- The response-degree rule chooses the pair (q_T,q_v)=(1,2) among {1,2}²; it is a physical
  identification (TVP-3), not an algebraic consequence.
- The $a_0$ scale is degree 2 from the quadratic vacuum relation; the v3s algebraic law S
  ($g_N=g^2/(g+a_0)$) has deep-MOND limit $g^2=a_0g_N$. The B-law's $g_{\rm obs}^2-g_N^2$ is not
  asserted as v3s's own left side.
- Frozen v3s unchanged: κ = 1/2 FITTED; no gate word moves.
