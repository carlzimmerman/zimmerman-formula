# QW4_S2B_WEAK — DEPARTURES (D1…D8)

Lane QW4_S2B_WEAK (row S2b, qwen_4_push wave 2026-12-11). `FROZEN_CRITERIA.md` was committed
alone first as `4b64143650` and was NOT edited. The departures below are the points where the
literal frozen text and the provable mathematics diverge, or where the lane had to choose a
formalization; each is carried in the REPORT and, where possible, in Lean.

- **D1 — T6 needs nonnegativity of the mass sequence.** The frozen hypothesis list (two
  inequalities plus `En → i`) does not imply `Mnm → 0`: `En = Mid = 0`, `Mnm = -1`, `C = 1`,
  `i = 0` satisfies all frozen hypotheses and violates the conclusion. Proved in Lean as
  `frozen_T6_counterexample` (standard axioms). `mass_cauchy` adds
  `∀ n m, 0 ≤ Mnm n m`; the frozen statement as literally written is **STATEMENT FALSE**.
- **D2 — T7's admissibility direction is reversed.** The frozen text has
  `Emid ≤ (E1+E2)/2`, but the midpoint-route uniqueness argument needs the minimality direction
  `(E1+E2)/2 ≤ Emid` (when both endpoints are minimizers, the midpoint energy is at least the
  minimum). With the frozen direction, `q1 = 1`, `q2 = 0`, `C = 1`, `E1 = E2 = 0`, `Emid = -1`
  on the Dirac measure satisfies every frozen hypothesis and violates the conclusion; proved in
  Lean as `frozen_T7_counterexample`. `minimizer_unique_ae` uses the minimality direction; the
  frozen statement as literally written is **STATEMENT FALSE**. Twin W3 removes the minimality
  input from the corrected theorem (the nearest analogue of the frozen "admissibility removed"
  twin); its control keeps it.
- **D3 — O1 wording sharpened by the current Mathlib.** The frozen O1 says "only the compactly
  supported Gagliardo–Nirenberg–Sobolev inequality exists". At Mathlib `85e3a25e…` that is
  outdated: `Mathlib/Analysis/Distribution/Sobolev.lean` defines Bessel-potential Sobolev spaces
  on finite-dimensional `ℝ^d` (`TemperedDistribution.MemSobolev`). What is still missing — and
  what the record's `IsH1` predicate requires — is `H¹(Ω)` on domains, density of smooth
  functions, traces, mollifier/weak-derivative transfer, and the cube Poincare–Wirtinger
  inequality. O1 is therefore kept, with this narrowing of its justification.
- **D4 — witness measure.** `QW4S2B_Witness.lean` uses the Dirac measure on `Unit` to exhibit
  hypothesis satisfiability (every constant is integrable, so `K = (1,1)`, constant `p, q, r`
  satisfy T3–T7 hypotheses). `qw4s2b_math.py` uses volume on `Icc 0 1` for the numeric
  witnesses. Neither transfers a numerical claim to the other; both are witnesses only.
- **D5 — twin W5 is a statement-level upgrade twin.** The frozen W5 description ("mass-Cauchy
  conclusion upgraded to asserted convergence of the sequence with no completeness input") is
  formalized as: a Cauchy-in-`M` sequence in an arbitrary normed space is asserted to converge.
  It fails because `NormedAddCommGroup E` alone carries no completeness; the control stays at
  the mass-level conclusion of T6. The failure is a type mismatch inside the twin file, not an
  import error.
- **D6 — stretch S1/S2 reported OPEN.** The frozen criteria permit either a proof or an OPEN
  entry with the blocker named. Neither the `eLpNorm`/Hölder packing for S1 nor the
  coordinate-box `C¹` Fubini assembly for S2 was attempted beyond budget; both are OPEN in the
  REPORT with their exact blockers.
- **D7 — the record's PoincareWirtinger Prop is not discharged.** T1 is a 1-D `C¹` theorem.
  `SOB1.GL.PoincareWirtinger` quantifies over `IsH1 (Om k) u G` on cubes; deriving it needs the
  `H¹`/mollifier/domain API of O1, which Mathlib lacks. Existence with "no named Prop" therefore
  remains OPEN; this lane does not claim otherwise.
- **D8 — untracked record sources.** `S2b/FormB.lean` and the SPINE4/SOB1 A5/A7/A9 result files
  were untracked worktree files at read time (no commit pin; SHA-256 recorded in SOURCES.md and,
  for `FormB.lean`, anchored before/after the build). They were read only; nothing outside this
  lane was modified. If a sibling session commits them later, the anchors remain tied to the
  bytes actually compiled.

- **D9 — prior scratch algebra file replaced.** `_scratch/QW4S2B_Alg.lean` (prior session,
  scratch, not committed) does not compile: `by_concontra` typo, unknown
  `Real.sqrt_eq_iff_sq_eq`, implicit `{c a}` applied as explicit arguments, and a wrong
  quarter-bound identity (`t^3(3t+4a)/(64((a+t/4)(a+t)))`; the exact difference is
  `3t^4/(256((a+t/4)(a+t)))`). The committed `QW4S2B_Alg.lean` is a rewrite; the quarter bound
  is derived by applying `growth_half_eighth` twice.
- **D10 — stale prior capture.** The previous `_scratch_math.out` printed the W1 mutant RHS as
  `24` where `qw4s2b_math.py` computes `24 * 24 = 576`; it was deleted and the script rerun.
  `qw4_s2b_math.out` is the rerun (every exact claim is guarded by `assert`), and no number in
  the REPORT is taken from the stale file.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
