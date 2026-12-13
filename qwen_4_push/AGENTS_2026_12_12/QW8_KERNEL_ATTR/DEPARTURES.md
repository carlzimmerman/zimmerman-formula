# QW8_KERNEL_ATTR — DEPARTURES

Lane `QW8_KERNEL_ATTR`, qwen_4_push wave 2026-12-12. Every departure from `FROZEN_CRITERIA.md`, with its
effect (or non-effect) on the numbers. **Adopts nothing; changes no gate word.**

---

**D1 — a criteria parenthetical was numerically wrong (text only; no bar, no number moved).**
`FROZEN_CRITERIA.md` §8 T1 says "the functions differ by up to `~0.5`". The true maximum is
`max |nu_L - nu_R| = 0.051169` over `y in [1e-6,1e6]`; the `~0.4996` figure belongs to
`max |nu_Q - nu_L|`, a different pair. The twin's bar (`1e-12`) and its logic are unaffected: T1 bites by
twelve orders (`0.051169` vs `1e-12`). No number in this lane changed. The correct value is printed in
`qw8ka.out` (K1/K2/T1 lines) and in the report.

**D2 — the criteria called the record's display block an "equivalence"; it is an adjacency (text only).**
`FROZEN_CRITERIA.md` §7 K2 says "the record's printed equivalence `g_obs^2-g_bar^2 = a0 g_bar <=> nu =
1/(1-e^{-sqrt y})` (`README.md`) is FALSE". `README.md` L239-243 actually prints the a0-line, its two
algebraic forms with a `<=>` between *those*, and then `nu = 1/(1-e^{-sqrt y})` after a separate `\qquad`,
described as "the exact algebraic law ... and the operative interpolation kernel" — an adjacency, not a
literal equivalence claim. What K2b tests — that the a0-line's kernel and the Route A kernel are different
functions — is unaffected and proved: gap at `y = 1` is `-0.167763`, `max |nu_Q - nu_R| = 0.499583`. The
bar and the control id are unchanged; only the report's wording is corrected (REPORT §8 step 5).

**D3 — footings: the wave's precise `a0`, not the pipeline's rounded constants (stated, small effect).**
The lane uses `QW8_EFE_ASYMPTOTE`'s precise footings `9.360324825027975e-11` / `1.1312035414413022e-10`
m/s², so `x_e = 1.9` exactly canonical and `1.572185421634484` alt. The pipeline banks the rounded
`9.36e-11` / `1.13e-10` and Amendment 8(c) quotes `x_ext = 1.89929`. Where the lane reproduces the record's
Amendment 8(c) table it evaluates at the record's own `1.89929` (max `|d| = 2.54e-6`, K5b). The two
footings are never pooled or averaged.

**D4 — the DR4 analysis mixes three kernels; reported, not repaired.**
Executed evidence (K4, read-only):
`wide_binary_pipeline.py`'s closure inversion `y_newt_from_obs` is the **a0-line's** `x^2 = y^2+y` and gives
`y_extN = 1.464688270` canonical (`1.151321638` alt); the filed full solve's PART A uses the **Route A**
inversion `y = x(1-e^{-sqrt y}) = 1.289692546`; the record's own law (form B) would use **law S's**
`y = x^2/(1+x) = 1.244827586`. Three kernels inside one machinery, with `|d| = 0.219861` between the
pipeline's and law S's. The band's committed constants are not recomputed here (that is a pipeline rerun);
the defect is named in REPORT §3 and §8 step 3.

**D5 — the record's kernel statements conflict by date; the word MIXED is that fact, not a preference.**
`STANDING.md` §0 / Amendment 8 (2026-08-02/03) say "THE FRAMEWORK HAS CHANGED ITS KERNEL" to Route A;
`A25_kernel_conflict` (2026-10-21, 14/14, CLOSED-DERIVED) says the framework's kernel is the Langmuir/simple
one and Route A is "the one kernel the theory does not use"; form B (2026-11-09, Revision 13 of 11-29)
legislates `g^2/(a0+g) = g_Newton`; the DR4 addendum (11-15) and PRX1 keep the Route-A band as the
"law-first anchor". The criteria's frozen rule (§5) resolves the *attribution* into two answers; the lane
does not claim the record has one kernel, and does not pick a winner between the dated statements.

**D6 — K-Q is printed but is never a word candidate.**
The a0-line's kernel `nu = sqrt(1+1/y)` is a third kernel of the record (`README.md` §1 calls it the `Q`
kernel and excludes it at `Delta chi^2 = 158.0 / 75.3`). It is computed (`1.097505438` canonical /
`1.119985154` alt, outside both bands by 3.2-4.2 widths) so no reader has to guess whether the answer is a
kernel the record has already rejected, but it is excluded from the word by `FROZEN_CRITERIA.md` §3.

**D7 — the cross-kernel "IN BAND" has no like-for-like standing, and is labelled so.**
The band `[1.1614, 1.1814] / [1.1917, 1.2267]` is an Amendment-10 object computed in K-ROUTEA. The K-AQUAL
composite (`1.177377 / 1.212800`) is inside it, but that comparison holds the band fixed while changing the
kernel. The like-for-like comparison is the K-ROUTEA row (`1.153674 / 1.191018`, both below the floors). Both
are printed; neither is called "the" answer. Computing a K-AQUAL band would require the PART D/E full solve
in `mu = x/(1+x)`, which is outside this lane's scope and is named as the missing provenance.

**D8 — exploratory arithmetic outside the lane before the freeze was disclosed.**
`FROZEN_CRITERIA.md` §9.7 states it: the three kernels' entries and composites at `x_e = 1.9` were computed
in a scratch directory outside the lane before the criteria file was written, and `QW8_EFE_ASYMPTOTE` had
already printed the two candidate numbers. No claim of blindness is made; the frozen derivation procedure
(§4) and attribution rule (§5) are what fix the answer, and every number is recomputed in `qw8ka_derive.py`.

**D9 — commit mechanism: private index, pathspec only, no shared-index write, no lock deleted.**
`FROZEN_CRITERIA.md` was committed alone as `9f02e293a2` with `GIT_INDEX_FILE` set to a private index in a
scratch directory: `git read-tree HEAD`, `git add -- <the one pathspec>`, `git write-tree`,
`git commit-tree -p HEAD`, `git update-ref refs/heads/main <new> <old>` (bounded retry if a sibling moved the
ref). The shared `.git/index` was never written and no `index.lock` in the repo was created or deleted. The
result commit uses the same mechanism. `git show --stat` confirms the criteria commit contains exactly one
file. The checkout's shared index is stale from earlier sweeps (it records many record files as deleted), so
`git status --short <lane>/` prints the lane's committed `FROZEN_CRITERIA.md` as `D`; the worktree file and
`HEAD:<path>` both hold it, and nothing was restored or staged through the shared index.

**D10 — the record's own code was executed read-only; the full-solve file was not imported.**
`closure_2026_11_06/QX4_udg/aqual.py` and `prep_2026/gaia_dr4_prep/wide_binary_pipeline.py` were imported and
their functions called (`mu_fn`, `y_extN`, `y_newt_from_obs`); both are import-safe (no top-level side
effects). `aqual_efe_full_solve_2026.py` is **not** import-safe (it runs a full solve at import), so its
`def nu` was AST-extracted and executed in isolation; the extracted source is printed in `qw8ka.out`. No
record file was written.

**D11 — the DR4 pipeline, CQ2 and the full nonlinear solve were not rerun.**
The lane reads their kernel definitions and their committed constants; the band numbers are the record's,
unchanged. The Monte Carlo is this lane's own control, not a record number. No band centre, no CQ2 number
and no full-solve output is recomputed or reinterpreted here.

**D12 — environment and cost.**
`/usr/bin/python3` 3.13.9 (Anaconda), numpy 1.26.4, sympy 1.13.1, scipy 1.14.1 (scipy is used only inside
the record's own QX4 import). One process; wall 1.9 s; the `.out` is 289 lines. Peak resident memory was not
measured (not a Lean lane).

**D13 — precision and rounding.**
The `.out` prints kernel quantities at `1e-9`, the report tables at `1e-6`. Band membership is decided on
the printed `1e-6` number (frozen §6). No reported membership would change under the finer print: the
closest edge is the alt K-ROUTEA floor, `-0.000682`, two orders larger than the rounding.

**D14 — A25 is quoted as the record's own determination, and its conclusion is verified independently.**
`A25_kernel_conflict` is a `deepseek_push` campaign lane (14/14, exit 0, status CLOSED-DERIVED), not this
lane. Its mathematical content — the action's `W_full` gives `g^2 = g_N(g+a0)`, hence the Langmuir kernel —
is re-derived symbolically here with residual 0 (K1c). The lane reports A25's status as the record's, and
adopts nothing.

**D15 — "the entries the V3 tensor validates are K-AQUAL entries" is a scope statement.**
`QW7D_EFE_BINARY`'s V3 measured `b_par = nu_e` and `b_perp = nu_e/sqrt(1+L0)` from a full nonlinear solve of
`mu = x/(1+x)`; the entries reproduced here are that solver's analytic counterparts. This is a statement
about the kernel that produced the entries, not a re-grade of V3 (whose `0.62/0.46 %` and `0.80/0.49 %`
figures are quoted as committed).

**D16 — no absolute paths in committed outputs.**
The `.out`, results JSON and this file use repo-relative paths and commit pins/sha256 only. A grep for
absolute home and temporary-directory prefixes over `qw8ka.out` and the results JSON returns nothing.

**D17 — the frozen criteria's §4(B) says "(B) yields K-ROUTEA iff the pipeline's boost kernel is Route A and
the full solve's mu solves `1-mu = exp(-sqrt(x mu))`".** Both are verified; the additional fact that the
pipeline's *closure inversion* is a third kernel is beyond the frozen (B) test and is reported under D4
rather than used to change (B)'s result. (B) is K-ROUTEA on the boost kernel, which is the object the band
integrates.

**D18 — two sub-controls were added to K5 during implementation (bars printed; no target moved).**
`FROZEN_CRITERIA.md` §7 froze K5 as the reproduction of the record's own numbers. Implementation split it
into K5 (QW7D entries and Amendment 10 tensor), **K5b** (Amendment 8(c)'s four-kernel table at `x = 1.89929`)
and **K5c** (the composite built from the record's own nonlinear-PDE solver values rather than the analytic
tensor). Both additions are reproductions of record numbers with printed bars (`1e-3` and `1e-2`); neither
changes the word, the frozen inputs, or any threshold that decides a number. They are listed in REPORT §5 so
a verifier can rerun them by id.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
