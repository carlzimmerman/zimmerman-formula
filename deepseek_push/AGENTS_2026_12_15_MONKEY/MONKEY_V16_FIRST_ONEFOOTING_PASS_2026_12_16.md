# MONKEY LAB — first one-footing PASS in the lab: v8 G11a|canonical gen 745,125 (2026-12-16 20:20 EST)

Information only. Criteria unchanged (D11/D12); kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## The event

**v8 (the seeded G11a island) produced the first entries with `pass_this_footing = True` in the
whole lab** (v3, v4, v5, v6, v7, v8, v9, v10 halls scanned: 5 entries, all v8 G11a|canonical,
gens 745,125 -> 745,485).

- gen **745,125**, formula `min(div(div(lz1, log(log(lz1))), lrta), lMb)` (a = -0.00349,
  b = +0.00965), target G11a (families SPARC, KiDS-G11a, KiDS-ISO), canonical footing:
  sealed **0.681**, family-mean 0.799 (0.853), law 0.922 (0.738), null_sealed 1.456 -> bar 1.165
  (0.585); family z: SPARC 1.01, KiDS-G11a -0.06, KiDS-ISO 1.25 -> **A, B, C, D all true**;
  datum none; `pass_this_footing = True` (also gate G11a true on the gate card).
  Click score 0.853 (was 1.069 since gen 67 on G11a|canonical).
- The other four (gens 745,377 / 745,463 / 745,469 / 745,485) are the same form with the lz1
  numerator replaced by a constant 0.147 / 0.11 / 0.116 / 0.118: same picture (canonical
  sealed 0.695-0.699).
- **Alt footing fails all five** (recomputed here with the same rule and the alt null
  population): sealed 0.679-0.690, family-mean 0.808, null 0.754 -> bar 0.603, C ratio
  **1.13-1.14**; family z SPARC **-3.06** (KiDS-G11a -0.56, KiDS-ISO 0.07) -> D false.
  `pass_all` false. **So no click** (the click rule requires both footings).
- Barrier on alt: SPARC z -3.06 and the 0.8*null bar 1.13x. On canonical the formula is a
  single one-variable-ish correction: ~ log10 R = 0.00965 * min(log10(1+z)/log10(log10(1+z))
  / log10(r/rta), log10 Mb).

## Lab status 20:18 (15 engines, 0 clicks)

| run | gen | hall | best score |
|---|---|---|---|
| v3 / v4 (12-key) | 755,229 / 754,805 | 170 / 170 | 1.069 G11a\|canonical gen 67 |
| v5 / v6 (ALL-only) | 715,134 / 715,412 | 76 / 75 | 2.129 ALL\|canonical gen 97 |
| v7 (G11a-only) | 747,906 | 88 | 1.069 |
| **v8 (G11a seeded)** | 753,107 | 76 | **0.853 G11a\|canonical gen 745,125 (1-footing pass)** |
| v9 (ALL seeded) | 715,405 | 81 | 2.129 |
| v10 (clone of v8) | 752,879 | 79 | 1.069 |
| x7..x13 | 4,883 / 2,606 / 9,887 / 9,868 / 9,838 / 9,777 / 9,745 | — | — |

v7 and v5/v9 also added hall entries (17 / 1 / 6) since 14:51; none passes a footing.

## Action taken: v11 = seeded from the new 0.853 candidate

`make_seeded_island.py v8 v11 20261227` (source v8 gen 753,433): G11a|canonical pop = 200
mutants of the gen-745,125 formula (score 0.853), G11a|alt pop = 200 mutants of its best
(gen 15,486, score 1.516); hof 50 / 26 carried. Launched 20:22 EST with `CLICK_TARGETS=G11a`
(session proc_adfb1fb02c9a, pid 231); verified gen 753,474. **16 engines, 0 clicks.**
