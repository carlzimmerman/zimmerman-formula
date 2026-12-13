# QW6_EARLY_UNIVERSE — FROZEN_CRITERIA AMENDMENT 1

Lane QW6_EARLY_UNIVERSE, qwen_4_push wave 2026-12-12. This file amends exactly one clause of
`FROZEN_CRITERIA.md` (e79c94cc61), under that file's own rule ("changes after this commit go in a new
dated file, never by editing this one"). It is written **before the amended run** and is committed with
the results. It changes no threshold that carries a word, adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## A1. C8 was mis-scoped: it contradicts the criteria's own section 2

Frozen C8 read: "bracketing: `min(mu_L, mu_M) <= mu_F <= max(mu_L, mu_M)` at every grid z on every arm
(the mapping's own algebra)".

That clause is **algebraically false wherever R_arm(z) > 1**, and the join's own background has such a
region: R(0.5) = 1.029293 (canonical), 1.055878 (CMB), 1.043960 (box); R(1) = 1.015645 / 1.054851 /
1.055107. There `x_F = x_M / R < x_M`, and `nu` is strictly decreasing, so `nu_F > nu_M`: the framework's
coupling sits **above** constant-a0 MOND, outside the frozen bracket. FROZEN_CRITERIA section 2 already
states the correct scope -- "`1 <= mu_F <= mu_M` wherever `R <= 1`" -- so C8's "every grid z" is a
mis-scope of section 2, not a physics claim, and the frozen text is internally inconsistent.

Discovered by the first run of `qw6_eu_growth.py` (C8 FAIL with a 4.2e-3 excursion, exactly the size of
the a0 bump), before any word was issued. No number in the D(z) table, the separations, the verdict or
the f sigma8 rows depends on C8; it tests the mapping's algebra only. The amendment is therefore a
correction of a defective control, not a move of a threshold.

## A2. The amended clause

**C8 (amended).** At every grid z on every arm and footing with `R_arm(z) <= 1`:
`min(1, mu_M) - 1e-15 <= mu_F <= max(1, mu_M) + 1e-15`.
The join's bump region `R > 1` is excluded from the exact bracket, as section 2 always said.

**C8b (new).** At every grid z on every arm and footing, `|mu_F(z) - mu_M(z)| <= 0.01`, and the measured
maximum is printed. This bound is derived, not fitted: with `u = sqrt(x)`,
`dnu/dlnx = (1/2) e^{-u}/(1+e^{-u})^2 <= 1/8`, and `|Delta ln x| = |ln R| <= ln(1.0559) = 0.0544`
(maximum R over the three arms and z <= 3), so `|Delta nu| <= 0.0068 < 0.01` on the bump branch. On the
`R <= 1` branch C8's exact bracket is stronger.

Everything else in `FROZEN_CRITERIA.md` stands unchanged: the growth equation, the three cases, the three
arms, sigma_bar = 1 % on f sigma8, the COSMETIC/LIVE rule, the three content twins, controls C1-C7 and
C9-C10, the failure rules and the words.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
