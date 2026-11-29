# SCR1 Lean note

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

`SCR1.lean` certifies the algebra and calculus that BHL1, BHL2 and CBK1 use: the law's root (A1-A3), the energy
ratio's threshold and monotonicity (B1, B2), CBK1's bookkeeping derivative, the non-increase of the dark sector's
effective density and w_eff >= -1 when the converted charge is non-negative (C1-C4), and the CPL form the script fits
(D1-D4). It certifies no number, word or label of the lane: no black-hole mass, no energy ratio's value, no DESI
distance, no CPL fit. Lean 4 with Mathlib, compiled with `lake env lean` from `fable_independent_2026/lean_2026`.

DWF1 has no certificate: it is statistics only (partial Spearman correlations, slopes after removing the log M_b
trend, bootstrap intervals, shuffles). Its only closed form is the law's root, which A1-A3 here already cover.

Outputs: `compile.txt` (exit 0; `#print axioms` for the 13 theorems, the helper entering through A3: propext, Classical.choice, Quot.sound only),
`compile_MUTATE.txt` (exit 1; 14 mutants, one per theorem and one for the helper, each the statement with one factor,
sign or relation changed and the same proof; 14 errors, each inside a mutant, every mutant fails).
