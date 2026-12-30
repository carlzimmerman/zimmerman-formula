# ERGO1 — FROZEN before any result is written

Baseline: commit `e73f8b897f8f2521d1d01e242e537a81e0e18fc7` ("ERGO1: conditional first-principles
gravity certificate in Lean"), authored 2026-12-30 14:47:42 -0500.
Scope: read-only audit; all artifacts written only under `ergo_1_push/redteam_repro/`.
No commit, no edits outside this directory. No other wave-1 lane's results were read.

## What is frozen (what this lane will test, stated before findings)

1. **Committed state.** `git show --name-only e73f8b897f` touches only paths under `ergo_1_push/`.
   The commit tree is the baseline; working-tree files not in the commit (e.g. untracked lanes,
   `EMPIRICAL_CHARTER.md`, `lean/CeilingGeneral.lean`, `redteam_lean/`) are not audited as
   part of ERGO1.
2. **Reproduction.** `python3 -B ergo_1_push/run_all.py` from the repository root must exit 0
   and print `ERGO1 RUN ALL: PASS`; every file it regenerates into `ergo_1_push/run/` is copied
   to `redteam_repro/rerun/` and diffed against the committed copies saved in
   `redteam_repro/orig_run/`. Only the ephemeral temp-dir path is allowed to differ.
3. **Lean certificate.** 33 captured theorems in `run/lean_main.out`; each must depend only on
   `{propext, Classical.choice, Quot.sound}`; no `sorry`/`admit`/`axiom`/`native_decide`/`unsafe`
   in comment-stripped source; main exit 0. Mutation file must exit non-zero with ≥8 `error:`
   lines. Exact same captures recomputed independently from the fresh build output.
4. **verify.py.** 15 checks pass on main; with `--mutate` (b=1.2) exactly 14/15 pass, the failing
   check being a b=1 law check.
5. **Premise audit.** `premises.json` DAG acyclic, all 22 nodes (12 derived, 2 nonvacuity),
   every derived/nonvacuity `lean` field present in the captured theorem set, no physical
   premise cites a theorem, source sha256 matches.
6. **Independent numeric recomputation.** With a method written from scratch (no reuse of
   verify.py's functions):
   - BTFR table `1+g/a0` vs `1+g_N/a0` at y = 0.01, 0.1, 1, 10 (FALSIFIERS.md) via rational
     algebra and high-precision decimal arithmetic;
   - `M_shell/M_b = (1-D0)/D0` at `D0=0.0741`;
   - `r_e = sqrt(G M_b/a0 * (1-D0)/D0^2)` at `1e10`, `1e11` Msun for `a0=9.3603e-11`
     (canonical) and `1.1312e-10` (alt), with the constants named in FIRST_PRINCIPLES.md §6;
   - `kappa = a0/(c sqrt(G rho_Lambda)) = 1/2` from P4, `a0 = c^2/(2 r_s)`, `1/r_s^2 = G rho/c^2`;
   - `Z = 2 sqrt(8 pi/3)` and `a0 = cH/Z` from flat Friedmann;
   - Kottler lapse at `r_s` sign for M >= 0.
7. **Documentation audit.** README.md, FIRST_PRINCIPLES.md, FALSIFIERS.md checked for: counts
   that disagree with artifacts (33 theorems, 8 twins, 15 checks, 22 premise nodes, four
   premises P1–P4), numbers quoted vs recomputed, paths/links that do not resolve inside the
   commit, and claims stronger than the evidence (e.g. "proves" vs "conditional on P1–P4").
8. **Verdict rule.** A discrepancy is recorded only if a number, path, count, or claim fails a
   literal comparison against the committed artifacts or against the independent recomputation.
   Wording that is merely imprecise is recorded separately as a documentation note.

Signed: redteam_repro lane, 2026-12-30.
