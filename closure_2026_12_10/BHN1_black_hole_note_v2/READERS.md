# BHN1 version 2: two independent sentence-against-Lean readings

Before the kit was finished, two readers (separate agents, read-only, working alone) read every sentence of the version-2
TeX that states a Lean result against the Lean sources, expanding each hypothesis structure. Reader A read front to
back; reader B read from the end backwards. Neither found a sentence weaker than the Lean, a hidden premise in
`HIL1.total_action_stationary`, `FEQ1.hole_total_stationary` or `BHW1.wide_total_stationary`, or a missing hypothesis
on s, K, W or F. Both found the correction block faithful. The gaps they found, and what the kit changed:

| Gap (reader) | Change in version 2 |
|---|---|
| Every stationarity statement is on `D6`, i.e. sin θ > 0; the note defined the chart domain with sin θ ≠ 0 (A, B) | Chart domain now r > 0, 0 < f < 1, sin θ > 0 (`BHS1.A6.D6`, cited); A5's pointwise geometry also on sin θ ≠ 0; abstract and limits say sin θ > 0 |
| "Each class has non-zero members": `HIL1.varOKs_nontrivial` assumes the chart domain is not empty (A, B) | "whenever its chart domain is not empty"; `BHS1.A11.chart_point` (domain not empty at M = 1, Λ = 0) and `FEQ1.mvar_nontrivial` added to the cited list |
| Off-solution non-zero value is only at s = 1, M = 1, Λ = 0, μ_K ≠ 0, K ≠ 0, one bump (A, B) | Box and wide-chart section state those values |
| "Action differences" for every statement: the matter part in HIL1/A7 is the matter action itself, equal to its difference because the background density is 0 (A, B) | Sentence added saying so; FEQ1 and BHW1 use differences for both parts |
| "HilbertVariation is now a consequence"; uniqueness only among continuous symmetric densities; no compiled theorem gives `BHS1.A6.HilbertVariation` (A, B) | Reworded: supports the pointwise statement without making it a theorem; uniqueness among continuous symmetric densities; integrated results do not use it |
| Bifurcation-sphere sentence cited no Lean name (A) | `BHS1H.A10.bifurcation_path`, `no_limit_Tp`, `no_limit_Tm` cited, with scope Λ = 0, M > 0 |
| Restated copies `BHS1R`/`BHS1RH` keep version 1's premise, met by the zero functional, at s = 1, M = 1, Λ = 0, W = F = 0 (A, B) | Said in the correction block and the wide-chart section; the premise-free statement is HIL1's |
| K = 0 is degenerate in Lean (x/0 = 0) (B) | Said beside "no hypothesis on K" |

After these changes the Lean rebuild was repeated from zero at the pin with the extended cited list (94 names, all on the
standard axioms), and the audit was run again.

Carl's decision (2026-12-11). kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing;
changes no gate word.
