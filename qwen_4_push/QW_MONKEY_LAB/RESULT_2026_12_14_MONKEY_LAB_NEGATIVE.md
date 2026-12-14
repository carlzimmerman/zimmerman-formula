# Monkey lab result (2026-12-14): no simple law closes the missing mass

**Word: NEGATIVE (search-level, not a theorem).** No formula and no parameter-free Lagrangian in the searched classes passes the frozen click rule on both footings for the mass-deficit gates. The one click did not survive reseals.

## What was searched

| run | engine | searched | size | free numbers per candidate |
|---|---|---|---|---|
| click v1 | `click/click_engine.py` | formulas for log10 R in lMb, lSig, lyN, lVb, lrta, lz1 | about 225k gens, about 90M formulas | 2 (linear a, b) plus tuned constants |
| click v2 | `click/click_engine_v2.py` | v1 plus gas fraction fg | 2.62M gens, 1.05B formulas | same |
| action a1 | `action/action_engine.py` | Lagrangians F(z, q), z = \|grad Phi\|^2/a0^2, q = (r_ta/r)^3 | 3,753 gens, about 450k derived | **0** (constants are single atoms from {1/2, 1, 2, 3, 4, 1/3, pi, 2pi, 4pi}) |
| action a4 | same, `--phi` | F(z, q, p), p = log10(c^2/\|Phi_b\|) | 5,780 gens, about 694k derived | **0** |

The action monkeys derive mu = dF/dz with sympy. Each Lagrangian must pass:
- no ghost;
- ellipticity;
- the Newton limit to q = 1e20;
- the MMR1 single-curve wall;
- the composite-constant and stacked-power walls;
- size and time limits.

The walls are listed in `action/CRITERIA.md`, D1-D8. Grading:
- one Lagrangian is graded on both footings, never pooled;
- one third of every family is sealed;
- click rule, on each footing: sealed below the law and the family-mean bar, below 0.8 x the null population, and every family within 2 sigma.

Data: MMR1 rows (f97f4708a3) plus the HUD and wide-binary rows in `click/data_g2_g10c.json`.

## What was found

1. **Formulas (v1, v2): no click.**
   - Near-wins came from redshift-as-family-label artifacts (`log log lz1`, `min(lz1, c)`) or from cancelling coefficients.
   - G13a beat the family bar but never the null.
   - v2's own report rule was weaker than frozen: no sealed < law test, and a search-half null only. It claimed no click, so nothing changes.
2. **Lagrangians (a1, a4): one click, FRAGILE.**
   - a1 generation 1731, G11a: F = F_B(z m)/m with m = exp(e^-q).
   - Reseal test `action/lanes/QW12_CA0_LITE` (criteria b8c5c1e83b): it wins on both footings in 37.0% of 200 reseals.
   - Siblings: 1 + e^-q wins 35.5%, exp(e^-q/2) wins 27.5%.
   - Controls: the flip wins 5.0%, the law 2.5%.
   - Word: FRAGILE.
   - **Surviving direction (full data).** A weaker boost near and beyond turnaround helps KiDS-G11a: chi2/n 0.509 vs 0.693 for the law (canonical) and 0.462 vs 0.922 (alt). The sign flip worsens it to 1.40/1.91.
3. **Best a4 Lagrangians at the end (sealed, canonical/alt, bar in brackets):**

| target | canonical / alt (bar) | beats the bar on |
|---|---|---|
| ALL | 1.437 / 1.966 (1.653 / 0.905) | canonical only |
| G13a | 1.592 / 1.771 (2.913 / 0.981) | canonical only |
| CENTRES | 1.870 / 2.051 (0.889 / 0.754) | neither |
| G2 | 2.179 / 2.277 (0.889 / 0.754) | neither |

   No improvement after generation 4,656. **The alt footing is never reached on any target.**

## What it means (and does not)

- **The missing mass in massive centres (SLACS, X-COP, cluster cores) is not a shared simple function** of baryon mass, surface density, acceleration, velocity, radius over turnaround, redshift or gas fraction. It is also not given by a parameter-free AQUAL-type Lagrangian keyed to curvature over Lambda or to well depth. This supports MMR1 by search, and it agrees with:
  - the record's failed fluid cures (Action B, hydrostatic, polytrope, STV1, RCM1, CCC1);
  - Astra's cluster repair (7abbaeec18), which needed 72 fitted values on seen data.
- **This is not a theorem.** A search can miss. Larger classes stay open: nonlocal terms, a q that the action varies, other invariants.
- **Data limits.** The G13a rows here were 3 old in-model points and WB-G2 was 1 row. QW11_MONKEY_REPIN's re-pinned data is the stronger test of the same classes. Lens rows were graded as a local nu ratio, not the projected lens ratio.

## Where things are

- Engines and walls: `click/`, `action/`.
- Reseal test: `action/lanes/QW12_CA0_LITE/`.
- Findings and lanes for Qwen: `instructions_from_claude/08` and `09`.
- Run state (hall_of_fame.jsonl, state.pkl) is local and not committed.

Termination line: kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
