# PAY1 Lean note

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`PAY1.lean` certifies the algebra and calculus the ledger rests on. It certifies no physics, no integral as such
(the quadratures are the scripts'), and no number, label or root of the lane except the bound T12 states and the
sign change T17 states. Lean 4 with Mathlib, compiled with `lake env lean` from
`fable_independent_2026/lean_2026` (the record's build).

| theorem | what it says | what it is for |
|---|---|---|
| T1, T2 | the support law set equal to the total field is gh^2 = s (a0 - gh), and then (s + gh)^2 = s (a0 + s + gh) | check C1: held balance is the law with everything not held as its source |
| T3 | - gh + gh / (1 - gh / a0) = gh^2 / (a0 - gh) | held charge's net self term is outward, second order |
| T4 | d/dg [ W(g) - g^2 / (2 K) ] = g^2 / (K (a0 - g)) | the energy density whose force is T3 |
| T5 | w^2 / 2 < - w - log(1 - w) on (0, 1) | U_rep > 0 for any held charge |
| T6 (two) | X^2 + X = x^2; X^2 / x^2 = 1 - 2 / (1 + sqrt(1 + 4 x^2)) | the halo function |
| T7, T8, T9 | antiderivatives behind E_bh = - arsinh(2 x_t) and E_hhN = - (x_t - arsinh(2 x_t) / 2) | KA1's closed forms |
| T10 | d/dx Xs [ (log(x - a) - log(x + a)) / (2 a) + 1 / x ] = Xs^2 / (x^2 (x^2 - Xs)) | KA3: the last unit's energy |
| T11 | E_H - E_F = E_W + (E_bh + E_hhN) / 2, at least (E_bh - E_hhN) / 2 when U_rep >= 0 | the ledger's algebra |
| T12 | at Xs = 59.5 the difference exceeds 25.8 | a bound that needs no quadrature (the scripts give 27.2731) |
| T13 | the dark energy inside x r_M is (16 pi / 3) x^3 G Mb^2 / r_M at kappa = 1/2; W / (rho_DE c^2) = wt / (16 pi) | f_vac |
| T14 | d/dX of the support's closed form is sqrt X arsinh(1 / sqrt X) | the blind twin's closed form of E_W |
| T15 | arsinh(2 sqrt(X (1 + X))) = 2 arsinh(sqrt X) | the frozen closed forms in the twin's variables |
| T16 | Dvir X = (T14's closed form) + (E_bh + E_hhN) / 2 | the closed form of the primary difference |
| T17 | Dvir 2 < 0 < Dvir 3 | the sign change, by interval arithmetic on sqrt 2, sqrt 3 and e |

What is not certified: that E_W equals the integral of T14's derivative from 0 (the value at 0 is the scripts'
quadrature, agreement 8.05e-23), the root X_0 = 2.3668 itself, the history bound, the payers, and the derivation
of the energy from the action in RESULT.md section 1.

Outputs: `compile.txt` (exit 0, nothing printed), `compile_MUTATE.txt` (exit 1; 19 mutants, one per theorem and
one for the helper, each the statement with one factor, sign, relation or constant changed and the same proof;
every error lies inside a mutant and every mutant fails), `compile_AXIOMS.txt` (propext, Classical.choice,
Quot.sound only). `pay1_lean_audit.py`: 11 of 11. Rebuild the twin with `python3 -I pay1_lean_build.py`.
