# FROZEN_CRITERIA_K18 — the two exact routes to κ = 1/2 coincide

Lane `deepseek_push/another_kappa_attempt`. Committed **alone**, before any K18 script, Lean file,
run or number. Information only; adopts nothing; changes no gate word; **frozen v3s κ = 1/2
FITTED unchanged; footings never pooled**.

## Question

Two independent conditional routes have been put on the record:

1. **TVP route:** \(a_T=cH_\Lambda/(2\pi)\), the 3D Gaussian ratio \(M_2/M_1=\sqrt{3\pi/8}\),
   so \(a_0=a_T\sqrt{3\pi/8}=(1/2)c\sqrt{G\rho_\Lambda}\).
2. **Critical-sphere route (LEAN2 / KappaPath):** a uniform sphere of critical density has
   surface gravity \((4\pi/3)G\rho_{\rm crit}R_H=cH_\Lambda/2\) at \(R_H=c/H_\Lambda\); with the
   \(Z=2\sqrt{8\pi/3}\) footing this gives \(a_0=cH_\Lambda/Z=(1/2)c\sqrt{G\rho_\Lambda}\).

K18 asks whether these are two different numbers or **exactly the same algebraic coefficient**,
and which premise, if any, is still doing the work. No new physics is assumed; no number changes.

## Frozen checks (R0–R6)

- **R0 exact identities.** With \(Z=\sqrt{8\pi/3}\) (so \(Z_{\rm foot}=2Z\)) and
  \(M_2/M_1=\sqrt{3\pi/8}\):
  \[
  \frac{1}{2\pi}\sqrt{\frac{3\pi}{8}}
  =\frac{1}{2\sqrt{8\pi/3}},\qquad
  \sqrt{\frac{3\pi}{8}}=\frac{\pi}{\sqrt{8\pi/3}},\qquad
  \frac{\sqrt{8\pi/3}}{2\pi}\sqrt{\frac{3\pi}{8}}=\frac12,
  \qquad \frac{4\pi}{3}\frac{3}{8\pi}=\frac12 .
  \]
  All exact; no floating point in the accepted path.
- **R1 Lean library.** New 14th library `TwoRoutesKappa` proves five theorems:
  `tvp_moment_to_sphere` (first identity),
  `gaussian_ratio_eq_pi_over_Z` (second),
  `tvp_kappa_half` (third),
  `sphere_kappa_half` (fourth),
  `two_routes_kappa_equal` (the TVP coefficient equals the sphere coefficient).
- **R2 build/axioms.** `lake build TwoRoutesKappa` exit 0; `lake env lean TwoRoutesKappa.lean`
  exit 0; every `#print axioms` line is `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0.
- **R3 capture/totals.** `TwoRoutesKappa_axioms.out` records the five names with clean axioms;
  total becomes **87 captured theorems / 14 libraries** (82 + 5).
- **R4 no number moved.** κ=1/2, K9's 0.5147325, K12/K13/K15/K17 values, all existing theorem
  statements unchanged.
- **R5 what is and is not derived.** K18 proves the two routes are algebraically the *same*
  coefficient: the TVP factor \(\sqrt{3\pi/8}\) is exactly \(\pi/Z\), so the thermal \(2\pi\)
  and Gaussian \(\sqrt\pi\) combine into the critical-sphere \(1/2\). It does **not** remove the
  one remaining physical choice (TVP-T's \(a_T=ck_BT_{\rm dS}/\hbar\) vs Unruh matching, or
  equivalently the sphere path's \(Z\) footing); that choice is named, not hidden. No claim that
  TVP-1 is derived from frozen v3s.
- **R6 mutation, natural.** `KAPPA18_MUTATE=1` changes the thermal normalisation from
  \(1/(2\pi)\) to \(1/(4\pi)\) in the Python checks; no check is conditionally negated or
  overridden. Declared result: normal **6/6 PASS exit 0**; MUTATE **2/6**, exit 1 (S2 sphere
  identity and S5 Lean capture survive; S1, S3, S4, S6 fail because the thermal factor differs).

## Wording

**TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and the TVP-3 reading; frozen v3s:
κ = 1/2 FITTED (unchanged); no v3s gate word moves; footings never pooled.** K18 adds:
**TWO-ROUTES-SAME-COEFFICIENT**; the shared 1/2 is the critical-sphere geometry
\((4\pi/3)(3/(8\pi))\), and TVP's Gaussian moment ratio is exactly \(\pi/Z\).

Deliverables: this charter; `TwoRoutesKappa.lean`, captures; `kappa18_two_routes.py/.out/_MUTATE.out`,
result JSONs; `K18_TWO_ROUTES.md`; README/build wiring; installed Lean copy and 14th
`[[lean_lib]]` entry. Verdict `TWO-ROUTES-SAME-COEFFICIENT`.
