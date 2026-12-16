# MONKEY LAB — x10 clone of x9 (2026-12-15 22:50 EST)

Information only. Criteria unchanged (D11/D12 in `qwen_4_push/QW_MONKEY_LAB/action/CRITERIA.md`);
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

- Carl's decision (date in this note).
- **x10** = copy of `action_runs/x9/state.pkl` at gen 7,827 (population and incumbent carried:
  search 2.28, sealed 1.959 / 1.820, alt SPARC family z -2.55), with `rng` re-seeded
  (random.Random(20261216).getstate()) so the trajectory diverges from x9 from the same basin.
- Command: `python3 -u action/action_engine.py --run x10 --rows xcop --phi --pvar comp
  --fit click --max-ops 200 --no-qwen` — **--no-qwen: no qwen_worker thread, zero Ollama
  traffic** (Ollama serves x7/x8/x9 as before).
- pid 29728; log: `resuming x10 at generation 7827`.
- x5, x6: stopped by Carl at gen 16,048 / 14,922 (states saved).
