# What joint cold and baryon infall can supply

Gravitational collapse can raise both enclosed masses by a large factor while largely preserving the cosmic ratio between them. In the eight standard cosmologically conditioned wave-seed runs, the cold-to-baryon ratio at the moving third fold today is only 0.76–1.04% above its cosmological value. In the exactly co-seeded control, this ratio is preserved to a relative error of 2.3 × 10⁻¹⁶ through crossings. The wave seed supplies initial densities and velocities. The subsequent evolution treats the two species as collisionless sheets. [Moving fold histories](../cosmic_fold/class_results.json) · [Identical-sheet control](../cosmic_fold/transient.json)

## Two consequences for a real galaxy

Let B(r) and C(r) be the ordinary and cold mass inside physical radius r. If the two species have identical material trajectories and proportional mass per label, C(r) = f B(r) for every aperture, even when several streams cross its boundary. For paired trajectories whose radii differ by at most ε, the baryonic label sets for the apertures r−ε and r+ε bound the cold label set at r by inclusion. Integration gives f B(r−ε) ≤ C(r) ≤ f B(r+ε). This bound can be weak near caustics. It does not require a monotonic map from initial label to radius.

Write A = a₀r²/G. The simple acceleration law applied to *all* ordinary matter requires C(C+B) = A B. Substituting C = fB for nonzero B gives A = f(f+1)B. Thus simultaneous agreement at two radii requires B(r₂)/B(r₁) = (r₂/r₁)². With f = 5.40921, the required ordinary acceleration is 0.02884 a₀. This is a condition on the baryon profile if proportional transport persists, and gas cooling, heating or selective transport can break that proportionality. The formal proofs establish the aperture inclusions, identical membership, algebraic criterion, two-radius relation and a differential mass budget. [Lean source](../../ColdComposition.lean) · [Compiler and mutation checks](../../composition-lean-verification.txt)

For the canonical reference galaxy at 74.55 kpc, the archive prescribes a compact baryonic mass of 2.818 × 10¹⁰ solar masses and a cold stock of 3.106 × 10¹¹ solar masses. A flow with cosmic composition brings 5.741 × 10¹⁰ solar masses of baryons with that stock, 2.923 × 10¹⁰ above the compact component. Independently, agreement with the force law evaluated on *the baryons actually enclosed*, while preserving the same composition, requires 1.077 × 10¹¹ solar masses in baryons at this radius. These are different tests on an assembly model. A large diffuse baryon inventory can satisfy the first and change the force comparison in the second. [Both calibrations and units](results.json)

## Existing model layouts

Holding the archived ordinary mass, including diffuse gas, at each archived redshift-zero edge, compare the hypothetical co-moving stock fB to the two required stocks. The last column counts model cells. The 10% tolerance describes proximity and has no observational significance.

| Calibration and required stock | Range of supplied / required | Supply short | Within 10% |
|---|---:|---:|---:|
| Canonical, law of compact component | 0.424–2.009 | 107 / 191 | 24 / 191 |
| Alternate, law of compact component | 0.385–1.898 | 119 / 196 | 25 / 196 |
| Canonical, law of all ordinary matter | 0.219–1.229 | 169 / 191 | 21 / 191 |
| Alternate, law of all ordinary matter | 0.199–1.163 | 180 / 196 | 21 / 196 |

These are deterministically spaced layouts of the existing model. They give no frequency for an observed galaxy population. Run `python3 -B check.py` in this directory to reconstruct the table, every epoch in the native grid, and the final composition in the two apertures of each baseline simulation. The script checks the stored compact-law target against its independent quadratic root. [Computation](check.py) · [Archived baryon inventory](../../../../closure_2026_11_29/TFD1_third_caustic_dynamics/evolution/check.py)
