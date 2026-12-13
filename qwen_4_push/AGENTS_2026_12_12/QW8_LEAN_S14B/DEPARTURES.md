# QW8_LEAN_S14B · DEPARTURES

Every item is a departure from the letter of `FROZEN_CRITERIA.md` (commit `ea66d74316`), stated with
the reason and, where relevant, the number affected. No gate word moves; no adoption; footings never
pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.

**D1 · The module index includes the sibling folder `qwen_4_push/AGENTS_2026_12_12/QW5_S14B_TRACE`
(read-only).**
The lane's objects (`W`, `GradImage`, `gradFun`, `SmoothShell`, `shellMeasure`, `shell_gap`,
`shell_integral_polar`, `denseRange_toW`, `Jinc`, `core_ibp_inner_term`) are defined in that folder's
seven `S14bT_*` modules, so `build_qw8.py` adds that folder to its flat-module index and compiles the
seven modules **from source**. They are read-only: all 28 record sources in the import closure are
hashed before and after the run and are unchanged (`qw8_s14b_anchors.out`, 28/28); no file in that
folder is edited. This changes no claim; it only states where the imported objects live.

**D2 · F7's constant identity is checked at four rational witnesses, not only `(a,b) = (1,2)`.**
`FROZEN_CRITERIA.md` §2 F7 names the rational witness `a = 1, b = 2`. `QW8_LEAN_S14B_results.json`
checks the identity `2/(a²(b−a))·(b(b−a)/a)² + 2(b−a)/a² = 2(b−a)(a²+b²)/a⁴` exactly (as rational
arithmetic) at `(1,2)`, `(1,3)`, `(3/2,5/2)`, `(2,7)`; all four agree (`10`, `40`, `272/81`,
`265/8`). This is a strengthening of the frozen check, not a weakening; no physics number is
involved.

**D3 · F1 is a mirrored proof of `SPINE3.trace_eval_bound`, not a substitution instance of it.**
The frozen statement is exactly the record's 1-D bound read at the endpoint `a`. The proof of record
mirrors the record's argument (FTC on `[a,x]`, monotonicity of the integral, 1-D Cauchy–Schwarz)
rather than transporting it along `t ↦ a+b−t`. The statement is unchanged; the only consequence is
that `trace_eval_bound_left` is a separate theorem with its own proof, so the outer-face C7 result is
never assumed.

**D4 · Observed, no change: three style-linter warnings in the build logs.**
`haveI` is flagged by the `linter.style.haveILetI` linter in three places (`QW8Tr_Trace`,
`QW8Tr_TraceW`, `QW8Tr_Nonzero`); the `haveI` is deliberate — the finite-measure instance must be
available for `MemLp.of_bound`. These are warnings, not errors: the captured rows report
`errors 0 sorry-warnings 0` for all three lane modules, the axiom audit is standard, and the run line
is `QW8_LEAN_S14B BUILD OK`. No claim is affected.

**D5 · Observed, no change: the twins fail by type/arithmetic mismatch at the mutated statement.**
T1 and T2 fail because the deleted inequality hypothesis cannot be manufactured (`positivity`,
`linarith`); T3 and T4 fail because the mutated constant/inequality is not derivable from the proved
bound; T5 fails by type mismatch because `‖Jinc x‖` is the wrong norm. In every case the error is
inside the twin file (not an import error) and the control — the same file with the mutation undone —
compiles. This is the same content-failure pattern as `QW5_S14B_TRACE`'s twins; it is recorded here
only because a reader of the capture should not mistake a type mismatch for an import problem.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
