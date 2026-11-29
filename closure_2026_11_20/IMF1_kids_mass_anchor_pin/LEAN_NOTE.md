# IMF1 Lean certificate

`IMF1.lean` (7 theorems, T1-T7) certifies the algebra of the IMF1 pin note: the log-scale bookkeeping of the anchor (T1),
monotonicity of the census quantity Q = f Y / R (T2), that a smaller amount is allowed whenever a larger one is (T3),
that a non-positive offset cannot raise the galaxy fraction (T4), the pinned upper galaxy fraction (T5, given the factor
10^-0.076 <= 0.84 as a hypothesis), LCDM allowed at that fraction (T6), and that AMW1's double-counted factor (>= 1.41)
puts LCDM's Q above the line (T7). Algebra only: not physics, not any number's source, not any label.
`IMF1_MUTATE.lean` changes one sign, factor or inequality in each; every twin theorem fails (compile_MUTATE.txt, exit 1,
one error inside each theorem's own line range). Compiled with `lake env lean` from `fable_independent_2026/lean_2026`.
kappa = 1/2 FITTED; not theory closed.
