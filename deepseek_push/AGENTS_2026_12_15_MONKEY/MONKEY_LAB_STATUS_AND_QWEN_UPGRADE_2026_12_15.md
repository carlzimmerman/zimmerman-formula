# MONKEY LAB — STATUS AND A QWEN UPGRADE (2026-12-15)

Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings
never pooled. Run state (`action_runs/`, `click_runs*/`) is local and not committed: every number
below is a line from those run dirs or from the committed RESULT/lane files.

## 1. Where the monkey labs stand (checked 2026-12-15, 10:30 EST)

- **Formula monkeys (click): no click.** v1/v2 ended NEGATIVE (`RESULT_2026_12_14_MONKEY_LAB_NEGATIVE.md`:
  about 1.3B formulas). v3 is stopped: last progress gen 7,680, 3.07M evals, ALL|alt best 0.9764
  vs null best 0.9836 (no click). No click engine is running.
- **Action monkeys, MMR1 rows (a1, a4): NEGATIVE (search-level).** a1 about 450k, a4 about 694k
  derived Lagrangians, zero fitted numbers. One click in a1 (G11a, `m = exp(e^-q)`) is FRAGILE:
  it wins both footings in 37.0% of 200 reseals (`action/lanes/QW12_CA0_LITE`); a4 stopped
  improving after gen 4,656; the alt footing is never reached on any target.
- **The x-run series (X-COP radial-profile rows, D9/D10: `--rows xcop --phi --pvar comp`),
  target XCOP-P = SPARC + XCOP-P, sealing by whole cluster:**
  | run | state | last gen | best sealed (can / alt) | law (can / alt) | click |
  |---|---|---|---|---|---|
  | x1 | stopped 07:01 | 13,529 | 2.605 / 2.256 | 10.455 / 8.994 | no |
  | x2 | retired (D10) | 312 | 1.183 / 1.035 | 10.455 / 8.994 | 1 (gen 197) — `X2_CLICK_TEST`: DOES NOT SURVIVE |
  | x3 | stopped | 3,926 | 4.673 / 4.576 | 10.455 / 8.994 | no |
  | **x4** | **RUNNING** (12-14 20:52) | **6,120** (734,501 evals) | **1.748 / 1.567** | 10.455 / 8.994 | no |
  - x4 details: seed 20261214, pop 60; best search 2.656 vs null_search 3.943; family bar
    1.445 / 1.189; null_sealed 2.091 / 2.996. **Fails the click on three conditions**:
    canonical 1.748 > family bar 1.445; canonical 1.748 > 0.8 x null_sealed 1.6725; alt SPARC
    family z = −3.15 (must be |z| ≤ 2). The best genome is a modB with a complicated
    m(z, q, p), 105 sympy ops.
  - x2's click (F = modB(m), m = p^3 exp(−4 p^(−1/4))) died because it was tuned to the SPARC
    `comp` placeholder p = 3 (D9); D10 gave SPARC its real log10(1.33 M_HI / 0.5 L[3.6]).
- **Lanes that price the deficit:** REDTEAM_MASS1 — SLACS Salpeter PARTLY, X-COP stars x2 and
  bias 0.1/0.2 SURVIVE (+0.18..+0.31 dex remain); HIST_ENV1 — no history/environment signal
  inside X-COP (K0, cool core) or SLACS (environment). X2_CLICK_TEST — does not survive.

So: the search is still running and still producing improving incumbents (x4's best sealed 1.748
vs the law's 10.455 is a 6x chi2 win on the sealed third), but nothing satisfies the frozen click
rule; the closest failure is now the *family mean* bar on canonical and SPARC's alt family z.

## 2. How Qwen is wired in today (action engine)

- A background thread calls local Ollama `qwen4:latest` once per generation with **3 random idea
  cards** from a fixed deck of 8 (AQUAL, BORN-INFELD, DE-SITTER, HORIZON-ENTROPY, DISFORMAL,
  TWO-SCALE, UNRUH, MMR1-WALL) → "write ONE F(z,q[,p])…" at temperature 1.0 → parse the `F:` line
  (`qwen_tree`) → sympy derive → if wall-free, scored on both footings → put into `niche` (best 6
  Qwen candidates by worst-footing score) → the last population slots are overwritten with
  `niche` before the evolutionary step.
- It is **blind**: the prompt never sees the hall of fame, the current best, the failing family z,
  or the wall definitions (only "dF/dz -> 1; no ghost; elliptic; F must depend on q").
- **Measured on x4 (124 calls):** 101 parsed, 23 errors (12 disallowed token, 11 timed out).
  Of the 101: 49 die W1 ghost, 14 W5 composite constant, 6 SympifyError, 6 W3 Newton, 5 W2
  elliptic → **21 clean (21%)**. Best clean Qwen score 6.40 vs the population's best 2.656.
  So Qwen today is a low-yield random-immigrant source, not an iteration partner.

## 3. Cheap upgrades (what would improve results)

1. **Feedback-conditioned mutation.** Put the current best F, its sealed score per footing, the
   family bar and the failing family z in the prompt; ask for ONE small edit of F_best that fixes
   the named failure ("alt SPARC z = −3.15: prediction too high on SPARC at alt a0") without
   breaking the walls. This is the difference between random generation and iteration.
   (`qwen_feedback_probe.py` = the first test of this prompt: ONE call to local Ollama with the
   best x4 genome, its sealed scores and the alt SPARC z −3.15. **It timed out at 600 s** while
   x4's own qwen worker held the single Ollama model — the same queue that gives x4 11/124
   timeouts. Test it when the queue is idle, or pause x4's qwen worker (`--no-qwen` restart).)
2. **Put the walls in the prompt with a self-check line.** Today only W4 and Newton are hinted.
   49/101 die W1 ghost; 14 die W5 composite constants — both are stated rules the model can
   respect if told them. Require the answer to say why it is ghost-free / elliptic.
3. **Fix the parser** (free). 12/23 errors in x4 and 15/28 in x1 are `disallowed token`, mostly
   unicode (`·`, `−`), an `a0` factor, or prose after the expression: normalise `·→*`, `−→-`,
   `×→*`; strip a leading `a0`/`a0^2`; take the first expression only.
4. **Ask for n candidates per call, JSON output** (e.g. n=4, format json) — amortises the 900 s
   timeouts and the single-worker Ollama queue.
5. **Repair loop.** When derive() returns a wall, feed the wall text back and ask for the fix
   (one retry); the model's first draft is close often enough to be worth a retry.
6. **Let Qwen propose the invariants, not only F.** Ask for candidate second-argument forms
   (QW19–QW26: satellite quiescent fraction as the environment-carried s; or a density variable),
   or a q definition from a local invariant (QW12_Q_IS_A_FIELD). This is where the record's own
   next structural door sits (B2: one mu(u, s), s environment-carried).
7. **An immigrant library.** Batch-generate a few hundred diverse F offline (wall-aware prompt),
   and draw immigrants from it each generation instead of one live proposal per call.
8. Keep the frozen rule: any such change is a new D-number in `action/CRITERIA.md` and a new run
   name — never an edit to a live run.
