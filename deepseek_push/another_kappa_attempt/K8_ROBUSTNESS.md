# K8 — robustness audit of the TVP derivation

> **Corrected 27 December 2026.** "Stable at the sub-percent level" holds for small deformations only. A coherent outside field of mean mu moves kappa by less than one per cent up to about 1.4 sigma, by -1.7 per cent at
> 1.73 sigma and by -4.2 at 3 sigma, and a very strong one takes it to 0.4607. That holds if a_T stays the mean with the outside field in it; sigma then shrinks as the field grows, so these are fields of 0.62, 0.70 and
> 0.83 a_0, and there is no such state beyond 0.92 a_0. If the vacuum keeps the sigma it has without the field and the total rms is read, kappa grows instead: by 0.5 per cent at 0.1 a_0, 12 at 0.5 a_0 and 41 at a_0. Nothing in
> TVP decides between the two. An anisotropy of 0.1 moves kappa by 0.13 per cent (0.10 for one long axis and two short ones, which the table calls trace-fixed: the trace of the sigmas is fixed, that of the variances is not),
> a quartic term of 0.01 by -0.6 per cent (1 per cent by the first-order rate alone). "Parameter-free" holds for the ratio of the two moments only: the factor in TVP-T is chosen, and it fixes the number. The computed values on
> this page are right.

> **Corrected 26 December 2026.** One classical draw of a0 per galaxy is **not** excluded by the scatter of the radial-acceleration relation (W1 falls). The 0.056 dex is what is left after each galaxy's
> star masses were fitted, and that fit hides a galaxy's own a0: a planted draw leaves 0.034 / 0.038 dex (canonical / alt). The measured kappa used here, 0.530146 +- 0.037425, is superseded;
> in force is 0.417 +- 0.095 canonical / 0.345 +- 0.078 alt (CFG493), 1/2 lying 0.80 / 1.63 errors **above** it. [K19](K19_DATA_SIDE.md) governs; the text below is left as written.

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K8.md` committed alone
(`a59dc75878`) before any script, run or number. Script `kappa8_robustness.py` 12/12 PASS
(exit 0); MUTATE (`KAPPA8_MUTATE=1`: α=2, p=4) 9/11, R2 and R6 fail as declared (exit 1).
Lean `RobustKappa.lean`: 3 theorems, `lake build RobustKappa` exit 0 (3450 jobs), `lake env
lean` exit 0, axioms all `[propext, Classical.choice, Quot.sound]`, `sorryAx` 0. Owner
direction: "keep going.. make it more robust". Information only relative to the frozen v3s
action: **TVP COMPLETION: κ = 1/2 DERIVED (unchanged); v3s: κ = 1/2 FITTED (unchanged); no v3s
gate word moves; footings never pooled.**

## 0 · What is robust and what is sharp

The derived value κ = (M₂/M₁)·κ_PT = √(3π/8)·√(8π/3)/(2π) = 1/2 is **exact and parameter-free
in the entire free quadratic isotropic 3D sector**: stiffness M, temperature T, mode count, and
classical/quantum statistics (the coth variance) all cancel. It is also stable at the
sub-percent/ppm level against everything the completion does not fix: small anisotropy (O(ε²)),
a coherent mean field/EFE (total-rms κ even in μ, −0.36 % at μ=σ), and small non-Gaussianity
(generalized-p derivative −0.0152, quartic anharmonic derivative −1/2). The sharp hypotheses are
exactly: **3 spatial dimensions, quadratic free energy, isotropy, T_dS = ħH_Λ/(2πk_B)**.

## 1 · The robustness table

| variation | result | reading |
|---|---|---|
| R1 stiffness M, T, modes, quantum coth | ratio √(3π/8), d/dσ = 0; five coth sets 1…100 all κ=0.5 to 1e-15 | any isotropic quadratic Hamiltonian gives ½ exactly; no microphysical tuning |
| R2 temperature convention α (a_T=α cH/2π) | κ(α)=α/2; d/dα=1/2; equality iff α=1 | α=1 is TVP-T (postulate); GH fixes T_dS; Unruh matching (α=2π) gives κ=π; empirical α=2κ=1.060292±0.074850, z_α=+0.806 |
| R3 dimension (p=2) | d=1 0.577350, d=2 0.519798, **d=3 0.500000**, d=4 0.490070, d=5 0.484123, d=6 0.480169 | only d=3 exact; dκ/dd(3)=−0.0132403 (1 % in d → −0.08 % in κ); d=3 is fixed by 4D and a·u=0 |
| R4 anisotropy σ_i=(1+ε,1−ε,1) etc. | κ(0)=1/2; symmetric derivative 0; c₂=1/15 (sym), 1/20 (trace-fixed) | CMB-level ε≤1e-5 shifts κ by ≤6.7e-12; SO(3) fixes ε=0 |
| R5 coherent mean/EFE (noncentral χ₃) | total-rms κ even in μ, derivative 0 at μ=0; shifts −4.36 / −154.6 / −1807 ppm at μ=0.2/0.5/1.0σ | external/EFE mean field does not destabilize κ (0.36 % at μ=σ); central-rms reading drifts more (0.431 at μ=σ) and is NOT the dictionary |
| R6a generalized Gaussian p | dκ/dp(2)=−0.0151862; p=2.1/1.9 → 0.4985583/0.5016039 (−0.001442/+0.001604; linear estimate ±0.001519); p=4 0.4854918; p=1 0.5319230 | 1 % non-Gaussianity in p shifts κ ~6e-4 absolute; exact ½ requires p=2 |
| R6b quartic anharmonicity εr⁴ | dm₁/dε=−18√(2/π), d⟨r²⟩/dε=−60 (dM₂/dε=−10√3), **dκ/dε(0)=−1/2 exactly** | exact ½ requires exactly quadratic energy; TVP-1's free quadratic Hamiltonian supplies it |
| R7 finite-sample estimator | plug-in bias b/N with b=−0.0780434 (relative −7.1903 %/N); MC N=100/1000/10000: −6.89e-4/−5.05e-5/+2.89e-5 vs pred −7.80e-4/−7.80e-5/−7.80e-6 (within 4 se) | bias → 0; the completion is an ensemble/coarse-grained statement; single-draw W1 excluded (0.104975 vs 0.056047 dex) |
| R8 Lean `RobustKappa` | `kappa_alpha`, `kappa_alpha_half_iff`, `kappa_d1_ne_half`; build exit 0, axioms clean, sorryAx 0 | temperature convention and d=1 alternative certified |
| R9 gate | TVP completion κ=1/2 DERIVED unchanged; v3s κ=1/2 FITTED unchanged | no gate word moves; footings never pooled |

MUTATE (`KAPPA8_MUTATE=1`, α=2 and p=4): 9/11, R2 and R6 fail as declared, exit 1.

## 2 · What this changes in the record

- Nothing in the gates changes. K8 is robustness evidence for the adopted TVP completion; the
  frozen v3s action and its FITTED κ are untouched.
- The weakest link is now precisely stated: TVP-1's **free quadratic Hamiltonian** and the 3D
  isotropic thermal state. Every other microphysical detail cancels exactly (R1), and
  departures from the hypotheses are controlled: anisotropy O(ε²), coherent mean O(μ²/σ²)
  small, non-Gaussianity O(ε) with coefficient −1/2 (R4–R6).
- K5 §5's open step ("exact nonlinear one-point law of the full J_x(A) sector") is now bounded
  rather than hand-waved: the exact Gaussian is the free-field law; a quartic J_x deformation
  would shift κ linearly at rate −1/2 per unit ε, so any promotion of TVP to a theorem of a
  covariant action must derive that the relevant canonical acceleration field is free/quadratic
  at the de Sitter scale. If it is not, κ moves at O(1) and the completion's ½ is not exact.

## 3 · Files and commands

- `FROZEN_CRITERIA_K8.md` (`a59dc75878`, alone first)
- `kappa8_robustness.py`, `.out`, `_MUTATE.out`, `kappa8_results.json`,
  `kappa8_results_MUTATE.json` (`aaffa11117`)
- `RobustKappa.lean` (lane and `fable_independent_2026/lean_2026/`, lakefile lib), build/axioms
  (`686b533c21`)

Reproduce:

    python3 kappa8_robustness.py                    # 12/12 PASS, exit 0
    KAPPA8_MUTATE=1 python3 kappa8_robustness.py    # 9/11, exit 1 (declared)
    cd fable_independent_2026/lean_2026
    lake build RobustKappa && lake env lean RobustKappa.lean

## Addendum 2026-12-17: ppm convention in the K8 output

The `kappa8_robustness.py` output and the K8 table quote **absolute** shifts
$(\kappa-\tfrac12)\times10^6$ under the label "ppm": the coherent-mean values are
$-4.36/-154.6/-1807/-5898$ absolute ppm at $\mu=0.2/0.5/1.0/1.5\sigma$. Relative to $1/2$ these
are twice as large: $-8.72/-309.2/-3615/-11797$ ppm ($0.36\%$ at $\mu=\sigma$). The flagship
paper uses the relative values and states the convention explicitly. No number, gate or
substantive reading changes.
