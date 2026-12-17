# MONKEY LAB — run_config.json backfill for seeded runs + v15 alt-only clone (2026-12-16 21:58 EST)

Information only. Criteria unchanged (D11/D12); kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## Bookkeeping: the seeded islands had no run_config.json

The pinned `click_engine_v3.py` writes `run_config.json` only when it creates a FRESH state
(`new_state`); runs started from an existing `state.pkl` (v4..v14, all islands/clones) never got
one, so `click_report_v3.py` printed `footings: {} targets: {} click rule: None` for v8.
Fixed with new `write_run_config.py` (reconstructs the config from the state's own `targets`,
`footings`, `gates`, `split` plus the v3 template; adds `island = {source, rng_seed}`; writes
only if absent). Written for v4, v5, v6, v7, v8, v9, v10, v11, v12, v13, v14, v15. Verified:
`click_report_v3.py --run v8` now prints the footings, the targets and the click rule, 35
entries, 0 mismatches.

## v15

- v15 = clone of v12 state (alt-only G11a, gen 775,195) with rng reseeded `random.Random(20261231)`
  so it is not an identical stream; launched 21:56 EST (session proc_c87d52517f45, pid 19139).
  Verified advancing: gen 775,260 (key G11a|alt, best 0.6647, null 0.8283).
- No new hall entries on v8/v10/v11/v12/v13/v14 at 21:50 (all carried: v8 canon 50 / alt 26;
  v12 alt 31; v13/v14 seeded at 774,093/774,120).

## Lab 21:58 — 20 engines, 0 clicks

click islands: v3,v4 (12-key), v5,v6 (ALL-only), v7 (G11a), v8,v10,v11 (G11a 2-key), v12,v15
(G11a alt-only from the canonical-pass formula), v13 (G11a both keys seeded from the formula),
v14 (G11a alt-only from the alt hall best); action lanes x7..x13.
