# MONKEY LAB — seeded islands v8 (G11a) and v9 (ALL): climb from the best hall genomes (2026-12-16 13:52 EST)

Information only. Criteria unchanged (D11/D12); kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## The read: the search has stalled on every island

- v3/v4 (12 keys): hall 168 entries, unchanged; the last admission on the closest key is
  G11a|canonical gen 18,559 (search 0.728) and G11a|alt gen 40,422 (search 0.6775) — nothing since
  (~590k further gens on v4).
- v5/v6 (ALL-only): hall 75 entries, unchanged since the prune (the last ALL entries are gen 97
  canonical / 458,616 alt from v3) — ~20k gens of v5/v6 added nothing.
- v7 (G11a-only): hall 41 entries, unchanged (gen 632,501 -> 632,737).
- The closures: G11a|canonical 1.069 (sealed 0.810; fam-mean 0.799 -> 1.01; 0.8*null 0.758 -> 1.07;
  zmax 0.85); G11a|alt 1.516; ALL 2.13 / 2.22. 0 clicks.

## New build

- **`make_seeded_island.py`** (pinned dir): for each key of a source state, replaces the population
  with 200 mutants (1-4 `mutate` steps each) of that key's **best-score** hall formula (click
  closeness, not search chi2); nulls, hall, split/shuffle and gen counter carried over. Parses the
  engine's `show()` text back to a tree (round-trip asserted).
- **v8 = G11a seeded island** (`CLICK_TARGETS=G11a`, seed 20261224): seeded from gen-67
  `min(mul(fg, lz1), neg(lrta))` (score 1.069) and gen-15,486 `tanh(div(div(-0.294, fg),
  sub(0.144, lrta)))` (score 1.516). Launched 13:50 (proc_8aa82f96505b, pid 43867); gen 632,839;
  alt best 0.6796, null 0.8283.
- **v9 = ALL seeded island** (ALL-only runner, seed 20261225): seeded from gen-97
  `add(lVb, mul(sq(fg), lrta))` (score 2.129) and gen-458,616
  `add(max(sub(lVb, log(tanh(lrta))), 2.134), neg(sqrt(sub(fg, exp(lrta)))))` (score 2.224).
  Launched 13:52 (proc_d7c9f730c59a, pid 44026); gen 625,841.

## Lab (13:52): 14 engines

click v3, v4 (12-key), v5, v6 (ALL-only), v7 (G11a-only), v8 (G11a seeded), v9 (ALL seeded);
action x7-x13. All alive; 0 clicks.
