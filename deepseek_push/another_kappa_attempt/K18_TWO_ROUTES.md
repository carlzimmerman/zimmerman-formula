# K18 — the TVP route and the critical-sphere route to κ = 1/2 are the same coefficient

Lane `deepseek_push/another_kappa_attempt`. Charter `FROZEN_CRITERIA_K18.md` (committed alone
`ff8af1def4`) before this note, script, Lean file or number. Information only; adopts nothing;
changes no gate word. **TVP COMPLETION: κ = 1/2 DERIVED given TVP-1, TVP-T and the TVP-3
reading; frozen v3s: κ = 1/2 FITTED unchanged; footings never pooled.**

## Result

**Verdict: `TWO-ROUTES-SAME-COEFFICIENT`.** The two conditional routes already in the record are
not two coincidences; they are the same algebraic factor:

\[
\underbrace{\frac{1}{2\pi}}_{\text{thermal}}\underbrace{\sqrt{\frac{3\pi}{8}}}_{\text{3D Gaussian }M_2/M_1}
=\frac{1}{2\sqrt{8\pi/3}}=\frac{1}{2}\cdot\frac{1}{Z},
\qquad
\sqrt{\frac{3\pi}{8}}=\frac{\pi}{Z},\qquad Z=\sqrt{\frac{8\pi}{3}}.
\]

The TVP product is
\[
\kappa_{\rm TVP}
=\frac{\sqrt{8\pi/3}}{2\pi}\sqrt{\frac{3\pi}{8}}=\frac12,
\]
and the critical-sphere product (LEAN2 `KappaPath`: uniform critical-density sphere at
\(R_H=c/H\), surface gravity \(cH/2\)) is
\[
\kappa_{\rm sph}
=\frac{4\pi}{3}\cdot\frac{3}{8\pi}=\frac12.
\]
So the shared \(1/2\) is the critical-sphere geometry \((4\pi/3)(3/(8\pi))\). The TVP Gaussian
moment ratio is exactly \(\pi/Z\); its two transcendental factors (\(2\pi\) and \(\sqrt\pi\))
cancel into the same \(1/(2Z)\) coefficient. The coefficient-free GHY reading is still
\(\sqrt{8\pi/3}/(2\pi)=0.460658865962\ne1/2\).

## Lean certificate: new 14th library `TwoRoutesKappa`

| theorem | statement |
|---|---|
| `tvp_moment_to_sphere` | \((1/(2\pi))\sqrt{3\pi/8}=1/(2\sqrt{8\pi/3})\) |
| `gaussian_ratio_eq_pi_over_Z` | \(\sqrt{3\pi/8}=\pi/\sqrt{8\pi/3}\) |
| `tvp_kappa_half` | \(\frac{\sqrt{8\pi/3}}{2\pi}\sqrt{3\pi/8}=1/2\) |
| `sphere_kappa_half` | \((4\pi/3)(3/(8\pi))=1/2\) |
| `two_routes_kappa_equal` | TVP coefficient = critical-sphere coefficient |

`lake build TwoRoutesKappa` exit 0 (3033 jobs); `lake env lean TwoRoutesKappa.lean` exit 0;
every `#print axioms` line is `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0.
Totals **87 captured theorems / 14 libraries**.

## Python checks (`kappa18_two_routes.py`)

Normal **6/6 PASS** exit 0. MUTATE (`KAPPA18_MUTATE=1`, thermal denominator \(2\pi\to4\pi\))
**2/6** exit 1: S1, S3, S4, S6 fail naturally; S2 (sphere identity) and S5 (Lean capture)
survive. No check is flipped by hand.

## What this settles and what it does not

- **Settled exactly:** the numerical agreement of the two routes is an algebraic identity, not
  a fit. The \(1/2\) is the geometry \((4\pi/3)(3/(8\pi))\), equivalently the Gaussian ratio
  \(\pi/Z\). The thermal \(2\pi\) and the Gaussian \(\sqrt\pi\) cancel.
- **Still a choice, named:** TVP-T (\(a_T=c k_B T_{\rm dS}/\hbar\)) versus Unruh matching
  (which gives \(\alpha=2\pi\), \(\kappa=\pi\)); equivalently the sphere route's \(Z\) footing.
  K18 does not remove this choice and does not derive TVP-1 from frozen v3s.
- **Reading (added 2026-12-18 with flagship v1.11):** the agreement is an algebraic consistency
  check, not independent support for 1/2. Each route reaches 1/2 through its own normalisation
  choice (TVP-T with the TVP-3 reading; the sphere route's footing \(a_0:=g(R_H)/\sqrt{8\pi/3}\)),
  and two expressions that each equal 1/2 are necessarily equal. The sphere's \(cH/2\) is the
  surface gravity of a uniform critical-density sphere at the Hubble radius, not the de Sitter
  horizon's own surface gravity (\(cH\)).
- No K9/K10/K11/K12/K13/K15/K17 number or gate word moves.
- Files: `FROZEN_CRITERIA_K18.md`, `TwoRoutesKappa.lean`, `TwoRoutesKappa_build.out`,
  `TwoRoutesKappa_axioms.out`, `kappa18_two_routes.py`, `.out`, `_MUTATE.out`,
  `kappa18_results.json`, `kappa18_results_MUTATE.json`; installed copy and 14th `[[lean_lib]]`
  in `fable_independent_2026/lean_2026/lakefile.toml`; `README.md`, `build.sh` extended.

## Addendum 2026-12-18 (KR21 red team)

The phrase "the shared \(1/2\) is the critical-sphere geometry" in the Result is withdrawn.
The algebra of the two routes is correct as a consistency check, but the uniform critical
sphere's own coefficient is \(\kappa_{\rm sph}=Z/2=1.447202509\) unless one adds the footing
\(a_0:=g(R_H)/\sqrt{8\pi/3}\); TVP's \(1/2\) is \(\alpha/2\) at \(\alpha=1\) (TVP-T),
while Unruh matching gives \(\alpha=2\pi,\ \kappa=\pi\). The two routes share one number in
different normalisations, not an independent derivation. Full red-team closure and corrected
closest-rival/data values: `closure_2026_12_18/KR21_kappa_redteam_closure/KR21_REDTEAM_CLOSURE.md`.
