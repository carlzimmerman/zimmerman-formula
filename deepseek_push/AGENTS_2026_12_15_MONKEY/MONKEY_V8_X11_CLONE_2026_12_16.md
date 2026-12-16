# MONKEY LAB — x11 clone of x10 (2026-12-16 07:05 EST)

Information only. Criteria unchanged (D11/D12 in `qwen_4_push/QW_MONKEY_LAB/action/CRITERIA.md`);
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

- Carl's decision (date in this note).
- **x11** = copy of `action_runs/x10/state.pkl` at gen 8,958 (population and incumbent carried:
  search 2.18, sealed 1.959 / 1.820), with `rng` re-seeded (random.Random(20261217)) so the
  trajectory diverges from x10 from the same basin.
- Command: `python3 -u action/action_engine.py --run x11 --rows xcop --phi --pvar comp
  --fit click --max-ops 200 --no-qwen` — **--no-qwen: no qwen_worker thread, zero Ollama
  traffic** (Ollama serves x7/x8/x9 as before).
- Started 07:04 EST (session proc_3ad6b7020865; pid 72021); log: `resuming x11 at generation
  8958`; first save gen 8,959 at 07:05 (one gen ≈ 1–2 min under the present 6-engine load).
- Status at 07:03–07:05 EST: x7 gen 3,184 hall 43 (search 110.2, last hall gen 930); x8 gen
  1,792 hall 42 (search 14.46, last hall gen 1,755 — new since gen 501); x9 gen 8,988 hall 2
  (search 2.28); x10 gen 8,935 hall 1 (search 2.18); x11 gen 8,959; click v3 435,240 gen /
  174,120,400 evals, hall 140, **0 clicks** (last: ALL|alt best 0.8588 vs null 0.8803; G2|canonical
  0.634 vs null 0.744; G11a|canonical 0.728). x5, x6 stopped earlier (states saved).
- Load average 13.7 before the clone; 6 engines after (x7, x8, x9, x10, x11, click v3).
