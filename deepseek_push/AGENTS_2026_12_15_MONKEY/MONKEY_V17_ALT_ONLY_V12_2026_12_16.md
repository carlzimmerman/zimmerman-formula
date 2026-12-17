# MONKEY LAB — v12: G11a|alt-only island seeded from the canonical-passing formula (2026-12-16 20:38 EST)

Information only. Criteria unchanged (D11/D12); kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## Why

After v8's first one-footing pass (G11a|canonical gen 745,125, score 0.853; note
MONKEY_V16_FIRST_ONEFOOTING_PASS_2026_12_16.md), the whole remaining gap is the **alt** footing
of the same formula: alt sealed 0.679-0.690 vs 0.8*null 0.603 (C ratio 1.13-1.14) and
SPARC z -3.06. On the two-key islands (v8, v10, v11) the alt key gets half the generations.

## What

- **v12 = G11a|alt-only island**, state pruned from v8 (gen 757,741): only the `G11a|alt`
  population / nulls / hall (26 entries) kept; its **population replaced by 200 mutants (1-4
  mutate steps) of the gen-745,125 formula** `min(div(div(lz1, log(log(lz1))), lrta), lMb)`
  (the pass-this-footing genome itself, not the alt hall's own best 1.516); rng re-seeded
  random.Random(20261228). Same pinned engine + generic runner, `CLICK_TARGETS=G11a` (its only
  key is G11a|alt, so every generation is alt).
- Launched 20:37 EST (session proc_e230e808e449, pid 4453). Verified: gen 757,814; first
  progress line key `G11a|alt`, best 0.7286, null_best 0.8283.

## Lab (20:38): 17 engines, 0 clicks

v3 759,819 · v4 759,358 · v5 718,507 · v6 718,797 · v7 752,343 · v8 757,704 (pass1 5) ·
v9 718,797 · v10 757,398 · v11 757,552 (pass1 5, carried) · **v12 757,814 (alt-only)** ·
x7-x13 4,913 / ... / 9,902 / ... / 9,760.
