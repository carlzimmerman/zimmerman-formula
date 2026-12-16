# MONKEY LAB — v4 and x12 clones (2026-12-16 10:45 EST)

Information only. Criteria unchanged (D11/D12 in `qwen_4_push/QW_MONKEY_LAB/action/CRITERIA.md`;
click rule unchanged, `QW11_MONKEY_REPIN/FROZEN_CRITERIA.md`); kappa = 1/2, 5.41 and L* FITTED;
footings never pooled; adopts nothing; changes no gate word.

Carl's decision (date in this note). Two clones, both --no-qwen (Ollama still serves x7/x8/x9 only).

- **click v4** = copy of `click_runs_v3/v3/state.pkl` at gen 577,133 / 230,853,200 evals, `rng`
  re-seeded random.Random(20261218): a second click trajectory from the same basin (populations,
  niche and hof carried; hof 162 entries, 0 clicks). Command: `python3 -u
  qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/click_engine_v3.py --run v4 --no-qwen`.
  Session proc_9ab0d69c5eb6 (pid 92803 → child 92887); first save gen 577,180 at once (fast engine).
- **x12** = copy of `action_runs/x11/state.pkl` at gen 9,297 / 1,115,763 evals (incumbent search
  2.18, sealed 1.959 / 1.820), `rng` re-seeded random.Random(20261219). Command: `python3 -u
  action/action_engine.py --run x12 --rows xcop --phi --pvar comp --fit click --max-ops 200
  --no-qwen`. Session proc_db6eb95dabf8 (pid 92820 → child 92886).
- Status 10:40–10:45 EST: x7 gen 3,862 hall 43 (110.2); x8 2,164 hall 42 (14.46); x9 9,322 hall 2
  (2.28); x10 9,323 hall 1 (2.18); x11 9,297 hall 0 new (2.18 carried); click v3 577,133 gen /
  230.9M evals, hall 162, **0 clicks** (progress: ALL|alt 0.854 vs null 0.880; closest entry
  G11a|canonical gen 67 score 1.069 — 6.9% over the line, blocked by sealed/null 0.856 vs <0.8).
- Load average 15.6 on 16 cores (12 P + 4 E) before the clones; each engine thread is ~34% of a
  core; eight engines after (x7, x8, x9, x10, x11, x12, click v3, click v4).
