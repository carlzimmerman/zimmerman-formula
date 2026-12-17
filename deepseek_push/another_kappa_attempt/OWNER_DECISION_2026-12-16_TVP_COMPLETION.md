# Owner decision, 2026-12-16: the Thermal-Vector Completion is adopted; kappa = 1/2 is DERIVED there

Recorded at the owner's instruction. After the K6 closure report the owner was asked whether to
adopt the Thermal-Vector Principle (TVP) dictionary as the completion axiom; the owner answered
**"okay do it then"** and, when the result was to be stated as an adoption, **"i want it derived
bro"**. This file records that decision. It adds a **new completion gate**; it does **not**
rewrite the frozen v3s action or any of its gate words. Footings 9.3603e-11 / 1.1312e-10 m/s² are
never pooled.

## What is decided

- **The Thermal-Vector Completion (TVP) is adopted as the completion of the a₀ sector.** Its one
  structural postulate is TVP-1: the vacuum acceleration field **A** is a 3-component canonical
  degree of freedom with quadratic energy in the de Sitter Gibbs state at T_dS = ħH_Λ/(2πk_B).
- **TVP-2 is derived, not postulated.** The one-point law is the maximum-entropy law at fixed
  mean energy: a 3D Gaussian (K5; Lean `ThermalKappa`: `maxent_finset`, `maxent_finset_eq`,
  `thermal_kappa`, `kappa_half`).
- **TVP-3 (the moment dictionary) is derived, not stipulated.** The two scales are fixed by the
  degree of the relation that defines each: the de Sitter temperature is Unruh-linear in
  acceleration magnitude (degree 1) → first moment a_T = M₁ = ⟨|A|⟩; the vacuum relation
  a₀² = Gρ_Λc²/4 (and the a₀-line's left side) is quadratic (degree 2) → second moment
  a₀ = M₂ = rms. Then a₀/a_T = √(3π/8) and κ = (M₂/M₁)κ_PT = **1/2 exactly, zero free numbers**
  (K7; `kappa7_dictionary.py` 11/11, `DictionaryKappa.lean` 3 theorems, build exit 0, axioms
  `[propext, Classical.choice, Quot.sound]`, `sorryAx` 0).
- **TVP COMPLETION: κ = 1/2 DERIVED.** This is the completion's gate word.
- **Frozen v3s: κ = 1/2 FITTED, unchanged.** v3s has no T_dS and no a_T coupling (K6 C3); no v3s
  equation, fit, or gate word is changed. k01 K2, CFG891 N_half=0, KPE1/D4F1/SGL1 stand.

## What the derivation rests on (each lane's output is the record)

| Step | Result | Lane, commit |
|---|---|---|
| TVP-1 + TVP-2 (Gaussian from max entropy at fixed mean energy) | Euler–Lagrange residual 0; entropy strictly concave; Gibbs/KL min; 20/20 PASS, MUTATE 14/20 | K5, `486dec7cea`; Lean `ThermalKappa` `64dde4c676` |
| (d,p) classification: only integer (3,2) gives 1/2 | 36-entry exact table; near misses 0.500476, 0.531923, 0.490070, 0.577350 | K6, `a30cdc96f4`; note `6c2f64a087` |
| Dictionary uniqueness / irreducibility | only (mean,rms) hits 1/2; alternatives 4/(3π), 1/√π, √(2/π) force π=8/3,4,8 | K6; Lean `ClosureKappa` `9df96bf770` |
| TVP-3 dictionary derived from response degree | degrees (1,2) unique among {1,2}²; κ=1/2 residual 0; both footings rel 1.38e-16 / 0; 11/11 PASS, MUTATE 9/11 | K7, `64f50900f3`; Lean `DictionaryKappa` `d4c7bc68e7` |

## Carried limitations, stated with the adoption

- **TVP-1 is a postulate**, not derived from the v3s action. It is the single structural input of
  the completion; no number is postulated.
- **The completion is not a replacement for v3s.** It fixes the a₀ prefactor; it does not claim
  the cluster, growth, CMB, radiation-era or hosted-dwarf failures of v3s are solved.
- **The channel-count/cp route for dust stays closed by its no-go** (K_AUDIT CAPSTONE); K7 uses a
  different, independent leg (moments only, no second metric channel, no cp measurement).
- **K5's single-draw exclusion stands:** a classical single draw per galaxy is excluded
  (0.104975 vs 0.056047 dex); the completion is an ensemble/quantum reading.
- **K6's mechanism audit stands:** monodromy n=S_dS/16≈2.1e121, the Euler identity
  a₀²V₄/G=κ²S_dS and the six-conversion π-parity do not supply 1/2.

## What follows

- The completion's gate is recorded in `K7_DICTIONARY.md` and the lane README; the frozen v3s
  gate words are unchanged.
- No v3s file, fit, or gate table is edited by this decision.
- Further work, if any, is to derive TVP-1 itself from a deeper principle; until then it is the
  one stated postulate of the completion.

## Addendum 2026-12-17 (TVP-T correction after audit)

This decision record is amended, not rewritten. The original text above states that TVP-1 is
the single structural postulate and that TVP-3 (the moment dictionary) is derived; the final
statement is: **two postulates and one physical reading**:

- TVP-1: free 3-component canonical acceleration field with quadratic energy at $T_{\rm dS}$
  (postulate).
- TVP-T: $a_T=ck_BT_{\rm dS}/\hbar=cH_\Lambda/(2\pi)$ (second postulate). Gibbons–Hawking fixes
  $T_{\rm dS}$, not the acceleration normalisation; Unruh matching gives α=2π and κ=π, certified
  in Lean `TVPTKappa.lean` (`tvpt_alpha_one_landing`, `unruh_matching_kappa_pi`,
  `unruh_pi_ne_half`).
- TVP-2: the one-point law is the maximum-entropy Gaussian at fixed mean energy (derived, K5).
- TVP-3: the response-degree assignment $a_T=M_1$, $a_0=M_2$ (K7) is a physical reading, not a
  theorem of the distribution.

Hence the completion's gate word is **TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and
TVP-3**, with no fitted number on the algebra side; frozen v3s is **κ = 1/2 FITTED (unchanged)**;
no v3s gate word moves; footings are never pooled. The K5 note's original TVP numbering
(TVP-2=dictionary, TVP-3=standard GR) is historical; see its addendum for the mapping. The
a₀-line statement is restricted to the deep-MOND limit $g^2=a_0g_N$ of law S (or the B-law in
its own right), not asserted as law S's left side.
