# MONKEY LAB — x7 crash and restart; D13 (2026-12-16 10:57 EST)

Information only. kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word. Criteria: new **D13** appended to `qwen_4_push/QW_MONKEY_LAB/action/CRITERIA.md`
(derive() trailing-alarm race fix; no rule change).

- **Crash.** Run x7 (pid 80300, 19 h 18 min, gen 3,948) exited code 1 at ~10:55 EST with an
  uncaught `SlowGenome` raised in `derive()`'s `finally` (`signal.alarm(0);
  signal.signal(SIGALRM, old)`): the 10 s wall's SIGALRM was delivered at the boundary just after
  the result existed. Traceback in `action_runs/x7.log` (lines: `gen 3900 ... best 110.226 null
  5.227` then the traceback). No wall/criteria issue; state saved at gen 3,948.
- **Fix (D13).** `finally:` now wraps the disarm/restore in `try/except SlowGenome` and retries
  the line once.
  - Checks: derive(('z',)) n_ops 1 / derive(add) n_ops 5 unchanged; a `_derive` patched to sleep
    10.4 s returns `W7 derivation over 10 s`; a fake `signal` raising `SlowGenome` on the second
    `signal()` call (the finally one) returns the result after 3 calls.
  - Running processes (x8, x9, x10, x11, x12, click v3, click v4) keep the old code in memory
    until they restart; a restart picks up D13. No state, split, fitness or click-rule change.
- **Restart.** x7 relaunched 10:57 EST: `python3 -u action/action_engine.py --run x7 --rows xcop
  --phi --pvar comp --fit click --max-ops 200` (stdout appended to `action_runs/x7.log`), pid
  95324; log `resuming x7 at generation 3948`.
- Everything else as at 10:45: 7 other engines alive (x8 2,213; x9 9,373; x10 9,375; x11 9,309;
  x12 9,303; click v3 ~578k gen; click v4 ~578k gen); 0 clicks anywhere.
