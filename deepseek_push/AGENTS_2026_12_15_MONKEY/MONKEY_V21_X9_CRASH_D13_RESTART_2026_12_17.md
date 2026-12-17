# Action lanes: x9 died on the pre-D13 SlowGenome bug; x8/x10/x11/x12 restarted on the fixed engine (2026-12-17 07:30 EST)

Information only. Criteria unchanged (D11/D12/D13); kappa = 1/2, 5.41 and L* FITTED; adopts
nothing; changes no gate word.

## What happened

- x9 (action, XCOP-P, comp, fit click) exited at gen 10,260 (evals 1,231,460; qwen 259/344):
  `SlowGenome` escaped `derive()`'s finally. Traceback line numbers are the PRE-D13 file
  (line 118 = bare `signal.alarm(0); signal.signal(...)` in the finally, no try/except) -> x9
  was running the in-memory old code: it was launched before the D13 patch (`ead1f1e69c`,
  11:00:43).
- Found the same for x8 (Dec 15 15:21), x10 (Dec 15 22:50), x11 (Dec 16 07:04), x12 (Dec 16
  10:40): all started before D13. x7 (restarted 10:57 with the patch) and x13 (11:57) are on
  the fixed code.

## What was done

- SIGTERM -> `on_signal` -> graceful save+exit for x8/x10/x11/x12 (saved states 07:28); x10
  gen 10,340. x9's state was already saved at 07:24 (gen 10,302).
- Relaunched all five from their saved states with the current (D13-fixed) engine, same flags
  as before (x9 and x8 also use Qwen via Ollama, as before): x8 pvar depth (no --no-qwen),
  x9 comp (no --no-qwen), x10/x11/x12 comp --no-qwen.
- Resumed at: x8 3,025 | x9 10,302 | x10 10,340 | x11 10,260 | x12 10,248; x7 5,738 (restarted
  on the fixed code at 10:57 Dec 16), x13 10,231. 24 engines live (17 click islands v3-v19 +
  7 action lanes x7-x13); 0 clicks.
