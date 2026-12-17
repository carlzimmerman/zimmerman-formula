# MONKEY LAB — why no click yet, and v13/v14 seeded islands (2026-12-16 21:50 EST)

Information only. Criteria unchanged (D11/D12); kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.

## Why no click: the alt footing's C bar is the binding constraint

The frozen click rule grades ONE formula on BOTH footings: A sealed<law, B sealed<family_mean,
C sealed<0.8*null_sealed, D all |z|<=2 (plus any datum tests). A click is a formula that
`pass_all` on both. After v8's canonical pass (formula `min(div(div(lz1, log(log(lz1))), lrta),
lMb)`, a=-0.00349 b=+0.00965), the same formula's alt footing (own refit a=-0.0198 b=+0.00655):

| component | canonical | alt |
|---|---|---|
| sealed S (full-mask mean fam chi2) | 0.6809 | 0.6787 |
| law | 0.9219 | 0.9773 |
| family-mean bar | 0.7986 | 0.8077 |
| null_sealed | 1.4556 | 0.7539 |
| **C bar = 0.8*null** | 1.1645 | **0.6031** |
| A / B / C / D | T T T T | T T **F** **F** |
| family z (SPARC / G11a / ISO) | +1.01 / -0.06 / +1.25 | **-3.06** / -0.56 / +0.07 |

- The alt null population is strong (`null_sealed` 0.754 vs canonical 1.456, whose best null
  genome is weak on the canonical split), so the alt C bar (0.603) sits BELOW the family-mean
  bar (0.808) and below the law (0.977): C is the binding test there; D fails on SPARC too.
- S decomposition on alt (chi2 over the full family mask): SPARC 1.446 (n=153), KiDS-G11a 0.211
  (n=8), KiDS-ISO 0.379 (n=12) -> 0.6787. To clear C: sum <= 1.809 -> SPARC chi2 must drop
  from 1.446 to <= 1.22 (-16%) and SPARC z from -3.06 to |z|<=2. The whole click is that one
  family-plus-bar on the alt split.
- `click_report_v3.py --run v8` run at 21:46: "frozen rule passes 5" entries (all
  G11a|canonical), "CLICK-CANDIDATES: 0 of 0 both-footings candidates" - a click also needs
  the same formula hall-admitted on BOTH keys; the canonical-pass formula is not on alt's
  hall yet. Component tally over all v8 entries: A 35/35, B 35/35, C 5/35, D 35/35.
- Why it took so long: the engine grades one key per generation and hill-climbs a discrete
  grammar; all keys sat at score >= 1.069 for ~740k generations before the seeded island v8
  broke the canonical wall at gen 745,125.

## New islands (both seeded with `seed_from_formula.py`, pinned engine unmodified)

- **v13** = G11a both-keys island from v8 state; BOTH keys' population replaced by 200 mutants
  (1-4 steps) of the gen-745,125 formula, rng 20261229. Launched 21:46 EST (pid 17856).
- **v14** = G11a|alt-only island from v8 state; alt population = 200 mutants of the alt hall's
  best formula (gen 15,486 `tanh(div(div(-0.294, fg), sub(0.144, lrta)))`, score 1.516), rng
  20261230. Launched 21:46 EST (pid 17863).
- Also added `seed_from_formula.py` (generic formula-seeded island builder; SOURCE NEW SEED
  KEY=FORMULA ... [--only=KEY,...]).

## Lab 21:47 — 19 engines, 0 clicks

v3 760k+ · v4 760k+ · v5 718k+ · v6 718k+ · v7 752k+ · v8 774k (pass1 5 canonical) ·
v9 718k · v10 773,608 (canonical hof 53, pass1 0) · v11 773,459 · **v12 774,965 (alt-only,
hall 31, best search 0.6647, 5 new entries since launch)** · **v13 774,093** · **v14 774,120**
· x7-x13 4,913+ / ... / 9,902+ / ... / 9,760+.
