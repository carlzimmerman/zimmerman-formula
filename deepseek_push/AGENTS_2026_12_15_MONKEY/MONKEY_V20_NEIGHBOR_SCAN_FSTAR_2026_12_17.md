# MONKEY LAB — neighbourhood scan around the canonical-pass genome; new ALT record 1.392 (2026-12-17 07:15 EST)

Information only. Criteria unchanged (D11/D12); kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## Overnight (Dec 16 22:00 -> Dec 17 07:05)

- v8: canonical pass_this_footing entries 5 -> **9** (new gens 802,753 / 802,787 / 802,861 /
  802,899: `min(div(div(0.017, log(log(lz1))), lrta), 1.45)` .. constant cap 1.45-1.54 instead
  of lMb; canonical score 0.867-0.868). v13: pass1 5 -> **7** (gens 800,267 / 800,425,
  `min(div(div(0.014..0.015, log(log(lz1))), lrta), lVb)`), alt hall 26 -> 30.
- v12 alt hall 31, v14 alt hall 29 (26->29), v15 alt hall 31. v10 canonical 60 entries, no
  pass1. All the new canonical passes sit at alt ~1.53 (no closer).

## Neighbour scans (`neighbor_scan.py`, new; pinned modules, read-only; 1,150 candidates/s)

Each scan = deterministic one-node replacements + 100,000 random 1-mutation + 100,000 random
2-mutation neighbours, scored on the ALT search half with the engine's own score; top-40 graded
with the frozen rule on BOTH footings.

| centre | unique cands | alt pass | both pass | best alt click-score | best formula |
|---|---|---|---|---|---|
| gen-745,125 formula | 120,820 | 0 | 0 | 1.530 -> **1.4857** | F* |
| F* | 126,376 | 0 | 0 | **1.3922** | F** |
| F** | 123,998 | 0 | 0 | 1.3922 (plateau) | (family of constants 0.57-0.580) |

- **F*** = `min(div(div(add(0.088, lz1), log(max(log(lz1), lSig))), lrta), lMb)`:
  canonical pass_all **true** (sealed 0.6475, law 0.9219, fam 0.7986, null 1.3339, z +0.74/
  +0.22/+0.91); alt sealed **0.6279**, null 0.7535 -> C ratio 1.042, z SPARC -2.97 -> 1.486.
- **F**** = `min(div(div(0.564, log(max(log(lz1), lSig))), lrta), lMb)`:
  canonical pass_all **true** (sealed 0.6646, z +0.62/+0.21/+0.90, a=0.00538 b=0.00162);
  alt sealed **0.6171**, null 0.7535 -> **C ratio 1.024**, z SPARC **-2.78**, G11a -0.26,
  ISO +0.61 -> 1.392. (a=-0.01345, b=0.00222).
- So the neighbour scan moved the alt side 1.53 -> 1.49 -> 1.39 in two steps (C now 2.4% over
  the bar; D |z| 2.78 vs 2.0 is the binding test). No 1-/2-mutation neighbour passes alt; F**
  is a local plateau under 1-2 mutations.

## New islands from the scan leaders (seed_from_formula.py, pinned engine unmodified)

- **v16** = G11a both keys from v8 state; both pops = 200 mutants of F*, rng 20261233.
- **v17** = G11a|alt-only from v8 state; pop = 200 mutants of F*, rng 20261234.
- **v18** = G11a both keys from v8 state; both pops = 200 mutants of F**, rng 20261235.
- **v19** = G11a|alt-only from v8 state; pop = 200 mutants of F**, rng 20261236.
- Launched 07:06-07:10 EST; v16 897,429 / v17 897,430 / v18 898,738 / v19 898,738 at 07:12,
  run_config.json written for each. **24 engines live, 0 clicks.**
