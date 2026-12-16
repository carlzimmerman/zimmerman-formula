# MONKEY LAB v4 — SUGGESTIONS FROM DEEPSEEK (2026-12-15)

For Claude to correct. Suggestions only: not a lane, no criteria, adopts nothing, changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Every number below is from the
on-disk run state (`QW_MONKEY_LAB/action_runs/`, local, not committed) or a committed RESULT/lane.

## 0. What the present runs say, so v4 aims at the right failure

- **x4 is the live run** (X-COP radial-profile rows, D9/D10, `--rows xcop --phi --pvar comp`,
  target XCOP-P = SPARC + XCOP-P, sealing by cluster; seed 20261214, pop 60; gen 6,120,
  734,501 evals at 10:33 EST). Best search 2.656 / null 3.943.
  Best sealed **1.748 canonical / 1.567 alt** vs law **10.455 / 8.994**; family bar 1.445 / 1.189;
  null_sealed 2.091 / 2.996. **click = False** on three conditions:
  1. canonical sealed 1.748 > family bar 1.445 (the family-mean bar);
  2. canonical 1.748 > 0.8 × null_sealed = 1.6725;
  3. alt SPARC family z = −3.15 (needs |z| ≤ 2 on every family, both footings).
- x1 (gen 13,529) and x3 (gen 3,926): no click; x2's one click is retired (X2_CLICK_TEST: DOES
  NOT SURVIVE — it sat on the SPARC comp placeholder p = 3; D10).
- a1/a4 (MMR1 rows): NEGATIVE (search-level); one click (G11a `m = exp(e^-q)`) FRAGILE 37.0% of
  200 reseals; alt footing never reached.
- **The Qwen channel is blind and low-yield:** 124 calls → 101 parsed, 23 errors (12 `disallowed
  token`, 11 timed out); of the 101: 49 W1 ghost, 14 W5 composite constant, 6 SympifyError,
  6 W3 Newton, 5 W2 elliptic → **21 clean (21%)**; best clean Qwen score 6.40 vs the population's
  2.656. The prompt uses 3 random idea cards and never sees the hall of fame, the walls, the
  family bar or the family z.

**So the binding constraints now are the family-level conditions, not the total chi2.** x4's
champion beats the law ~6x on the sealed third and still fails because one family's mean residual
is 3.15 sigma off at the alt footing, and the family-mean bar is 0.30 lower on canonical. The
search's fitness (broken by the worse footing) does not contain either term.

## 1. Suggestions

### S1 — make the fitness the click deficit, not chi2 alone (highest value)

The fitness is the worse-footing sealed chi2; the click rule is a set of inequalities. In x4 the
two disagree. Suggest a fitness that carries every graded term:

- `D = max_f ( sealed_f / bar_f )` plus a term for the family z's:
  e.g. `F = max_f [ sealed_f / bar_f ] + w * max_{f,g} (|z_{f,g}| − 1.5)_+^2`,
  then break ties by sealed chi2 and n_ops.
- Or more simply: `F = max over (family, footing) of (|z| )` as primary, chi2 secondary.
- Why: right now a genome that is 0.3 over the bar outscores one that is 2σ off on one family;
  the search cannot see the term that fails the click.
- Check: on x4's hall of fame top-20, re-rank by D; the ordering should change; then run a new
  seed and require D to fall over generations (the current "search" score does not force it).

### S2 — parsimony as a hard cap, not +0.01/op

The x4 champion is 105 sympy ops (and Qwen's genome 6.4 is shorter). The record's own criteria
say a law, not a patch. Suggest a new wall: `n_ops ≤ 25–30` (drop the current 400), keep the
105-op incumbent only as a diagnostic. Check: the x4 hall top entries cluster near 100 ops —
compare a run with the cap against the present best to see whether the click moves.

### S3 — the Qwen feedback loop (see also MONKEY_LAB_STATUS_AND_QWEN_UPGRADE_2026_12_15.md)

Prompt = the current best F (and its sealed/fam/z numbers), the family bar, the failing family z,
and the exact wall list; ask for ONE small edit that fixes the named failure. Plus:

- **self-check line** in the prompt: "state why dF/dz > 0 and dF/dz + 2 z d²F/dz² > 0" (49/101
  die W1 ghost);
- **parser**: normalise `·→*`, `−→-`, `×→*`; strip a leading `a0`; take the first expression only
  (12/23 x4 and 15/28 x1 parse errors are token/format only);
- **n=4 per call, JSON**; **repair loop** on wall text; then the existing `niche` injection.
- Measured target: clean rate 21% → >50%; best clean Qwen score 6.40 → closer to the frontier.

### S4 — Qwen as the mutation operator, not only an immigrant

With the best genome and the failing diagnostic in the prompt, Qwen's edit *is* a mutation
(targeted); tree mutation stays the fallback. One Qwen edit per generation on the incumbent vs a
random child.

### S5 — give the diagnostic a seat

Reserve 1–2 `niche` slots for variants that fix the worst family z (e.g. the alt SPARC term).

### S6 — islands with migration

x1–x4 are four copies of the same config on the same seed (islands without migration). Wire
migration (best of run k → seeds of others every N gens) or use distinct seeds; else they
re-trace the same search.

### S7 — Qwen for the invariants, not only for F

Ask for q/p definitions (QW12_Q_IS_A_FIELD) and for the second-argument forms (QW19–QW26:
satellite quiescent fraction as the environment-carried s) — where the record's own next
structural door sits (B2: one mu(u, s)). This is a different class: F's functional class is
fixed (z, q, p), the invariants are not.

### S8 — reseal before the click

When a genome beats the law on both footings (x4's 1.748/1.567 does), run the QW12_CA0_LITE
200-reseal protocol directly instead of waiting for the full click. The reseal rate is the
meaningful signal; x4's best is already worth that test.

### S9 — queue policy

One Ollama model: x4's qwen worker saturates it (11/124 timeouts; a 600 s feedback probe I ran
also timed out). Either run a probe with `--no-qwen`, or single-process Qwen calls.

### S10 — freeze discipline

Any of the above is a new D-number in `action/CRITERIA.md` and new run names; never an edit to
the live x4 (its state.pkl holds the code's split/shuffle).

## 2. What NOT to change

- the click word (sealed < family bar, < law, < 0.8 × null_sealed, every family |z| ≤ 2, per
  footing, never pooled);
- the wall discipline (W1–W7, D1–D10), the zero-fitted-numbers rule;
- the footing rule.

## 3. Order I would run it

S3 parser + wall prompt (free, same run code) → S1 fitness (rebuilds the run) → S2 cap → S4/S5 →
S8 reseal on the x4 incumbent → S6/S7 later.

---
Suggestions only; nothing adopted; no gate word moves.
